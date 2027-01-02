"""
Multi-platform joint calling prototype (`L0` vs `L1` Switch 49 vs `L2`) and Gate C governance:
- `L0` (`L0_SAME_FASTA_SQ_M5_MERGE`): Same-FASTA multi-BAM `-b` merge strictly requiring
  identical `ref_fasta_id` AND verified matching `@SQ M5` header contig MD5 digests.
  Cross-FASTA or mismatched/missing `@SQ M5` pairings are rejected and routed to `L1`/`L2`.
- `L1` (`L1_SWITCH49_VCF_RECONCILE`): Per-platform `--compat=off` calling validated by
  `Switch 49` (`sv_downstream_vcf_interop`, zero `bcftools norm -c w -f` warnings, no
  `InDelLikely` on symbolic SVs, valid `SVLEN`/`ALT=<ID=INS>` headers) followed by
  normalized VCF reconciliation.
- `L2` (`L2_PLATFORM_AWARE_FUSION`): Platform-error-aware evidence fusion combining
  orthogonal platform concordance, homopolymer chemistry error penalties (ONT/Ultima),
  and long-read low-mappability rescue.
- `Gate C` governance: Explicitly bars `M5` (and any `is_benchmark_only=True` or
  `BENCHMARK_ONLY` workflow) pairings from qualifying for `Gate C` `GO`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from typing import Any, Mapping, Sequence

import pysam

from lib._conveyor import DEFAULT_CACHE_DIR

L0_MODE = "L0_SAME_FASTA_SQ_M5_MERGE"
L1_MODE = "L1_SWITCH49_VCF_RECONCILE"
L2_MODE = "L2_PLATFORM_AWARE_FUSION"

BENCHMARK_ONLY_PAIRING_IDS: frozenset[str] = frozenset({"M5"})
BENCHMARK_ONLY_WORKFLOW_CLASSES: frozenset[str] = frozenset(
    {"BENCHMARK_ONLY", "CONTRIVED_BENCHMARK", "M5_BENCHMARK"}
)
SYMBOLIC_SV_RE = re.compile(r"^<(DUP|DEL|INV|INS)(?::[^>]*)?>$", re.IGNORECASE)


@dataclass
class PlatformInput:
    """Single sequencing platform input within a multi-platform pairing."""

    platform_id: str
    chemistry: str
    ref_fasta_id: str
    alignment_path: Path | str | None = None
    vcf_path: Path | str | None = None
    sq_m5_map: dict[str, str] | None = None
    calls: list[dict[str, Any]] = field(default_factory=list)
    homopolymer_error_rate: float = 0.05
    mappability_weight: float = 0.80


@dataclass
class PairingSpec:
    """Multi-platform specimen pairing evaluated across L0, L1 (Switch 49), and L2."""

    pairing_id: str
    donor_group_id: str
    platforms: list[PlatformInput]
    truth_calls: set[tuple[str, int, str, str]] = field(default_factory=set)
    eval_bed_bases: int = 1_000_000
    is_benchmark_only: bool = False
    clinical_workflow_class: str = "CLINICAL_DUAL_PLATFORM"
    ref_fasta_path: Path | str | None = None
    l0_calls: list[dict[str, Any]] | None = None


def _coerce_platform(raw: PlatformInput | Mapping[str, Any]) -> PlatformInput:
    if isinstance(raw, PlatformInput):
        return raw
    return PlatformInput(
        platform_id=str(raw["platform_id"]),
        chemistry=str(raw.get("chemistry") or "UNKNOWN"),
        ref_fasta_id=str(raw.get("ref_fasta_id") or ""),
        alignment_path=raw.get("alignment_path"),
        vcf_path=raw.get("vcf_path"),
        sq_m5_map=dict(raw["sq_m5_map"]) if raw.get("sq_m5_map") is not None else None,
        calls=[dict(c) for c in (raw.get("calls") or [])],
        homopolymer_error_rate=float(raw.get("homopolymer_error_rate", 0.05)),
        mappability_weight=float(raw.get("mappability_weight", 0.80)),
    )


def _coerce_pairing(raw: PairingSpec | Mapping[str, Any]) -> PairingSpec:
    if isinstance(raw, PairingSpec):
        return raw
    truth_raw = raw.get("truth_calls") or ()
    truth_set: set[tuple[str, int, str, str]] = set()
    for t in truth_raw:
        if isinstance(t, Mapping):
            truth_set.add((str(t["chrom"]), int(t["pos"]), str(t["ref"]), str(t["alt"])))
        else:
            c, p, r, a = t
            truth_set.add((str(c), int(p), str(r), str(a)))
    return PairingSpec(
        pairing_id=str(raw["pairing_id"]),
        donor_group_id=str(raw.get("donor_group_id") or "UNKNOWN"),
        platforms=[_coerce_platform(p) for p in (raw.get("platforms") or [])],
        truth_calls=truth_set,
        eval_bed_bases=int(raw.get("eval_bed_bases", 1_000_000)),
        is_benchmark_only=bool(raw.get("is_benchmark_only", False)),
        clinical_workflow_class=str(raw.get("clinical_workflow_class") or "CLINICAL_DUAL_PLATFORM"),
        ref_fasta_path=raw.get("ref_fasta_path"),
        l0_calls=[dict(c) for c in raw["l0_calls"]] if raw.get("l0_calls") is not None else None,
    )


def _extract_bam_sq_m5(alignment_path: Path, ref_fa: Path | None = None) -> dict[str, str]:
    """Read `@SQ SN -> M5` map directly from BAM/CRAM header using pysam."""
    is_cram = alignment_path.suffix.lower() == ".cram"
    mode = "rc" if is_cram else "rb"
    kwargs: dict[str, Any] = {"check_sq": False}
    if ref_fa is not None:
        kwargs["reference_filename"] = str(ref_fa)
    m5_map: dict[str, str] = {}
    with pysam.AlignmentFile(str(alignment_path), mode, **kwargs) as af:
        sq_list = af.header.to_dict().get("SQ") or []
        for sq in sq_list:
            sn = str(sq.get("SN") or "").strip()
            m5 = str(sq.get("M5") or "").strip().lower()
            if sn and m5:
                m5_map[sn] = m5
    return m5_map


def check_l0_same_fasta_sq_m5_eligibility(
    platforms: Sequence[PlatformInput | Mapping[str, Any]],
    *,
    ref_fasta_path: Path | str | None = None,
    env: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """
    Validate strict `L0` same-FASTA `@SQ M5` merge eligibility:
      1. >= 2 platforms with identical non-empty `ref_fasta_id`.
      2. Every platform supplies non-empty `@SQ M5` contig MD5 digests (via `sq_m5_map`
         or live BAM/CRAM header inspection).
      3. All shared contigs have identical `@SQ M5` digests (with at least 1 shared contig).
    """
    del env  # reserved for future external-tool overrides
    coerced = [_coerce_platform(p) for p in platforms]
    if len(coerced) < 2:
        return {
            "eligible": False,
            "ref_fasta_ids": [p.ref_fasta_id for p in coerced],
            "m5_matched_contigs": 0,
            "mismatched_contigs": [],
            "missing_m5_platforms": [],
            "reason": "L0 merge requires at least 2 platforms",
        }

    ref_ids = sorted({p.ref_fasta_id.strip() for p in coerced})
    if "" in ref_ids or len(ref_ids) != 1:
        return {
            "eligible": False,
            "ref_fasta_ids": ref_ids,
            "m5_matched_contigs": 0,
            "mismatched_contigs": [],
            "missing_m5_platforms": [],
            "reason": f"Cross-FASTA or missing ref_fasta_id ({ref_ids}): route to L1/L2",
        }

    ref_p = Path(ref_fasta_path) if ref_fasta_path is not None else None
    platform_m5: dict[str, dict[str, str]] = {}
    missing_m5: list[str] = []

    for plat in coerced:
        if plat.sq_m5_map is not None:
            m5 = {str(k).strip(): str(v).strip().lower() for k, v in plat.sq_m5_map.items() if str(v).strip()}
        elif plat.alignment_path is not None and Path(plat.alignment_path).is_file():
            m5 = _extract_bam_sq_m5(Path(plat.alignment_path), ref_fa=ref_p)
        else:
            m5 = {}
        if not m5:
            missing_m5.append(plat.platform_id)
        platform_m5[plat.platform_id] = m5

    if missing_m5:
        return {
            "eligible": False,
            "ref_fasta_ids": ref_ids,
            "m5_matched_contigs": 0,
            "mismatched_contigs": [],
            "missing_m5_platforms": missing_m5,
            "reason": f"Missing @SQ M5 tags on platform(s) {missing_m5}: L0 blocked, route to L1/L2",
        }

    first_map = platform_m5[coerced[0].platform_id]
    shared_contigs = set(first_map.keys())
    for plat in coerced[1:]:
        shared_contigs &= set(platform_m5[plat.platform_id].keys())

    if not shared_contigs:
        return {
            "eligible": False,
            "ref_fasta_ids": ref_ids,
            "m5_matched_contigs": 0,
            "mismatched_contigs": [],
            "missing_m5_platforms": [],
            "reason": "No shared @SQ contigs across platforms: L0 blocked, route to L1/L2",
        }

    mismatched: list[str] = []
    for contig in sorted(shared_contigs):
        digests = {platform_m5[p.platform_id][contig] for p in coerced}
        if len(digests) != 1:
            mismatched.append(contig)

    if mismatched:
        return {
            "eligible": False,
            "ref_fasta_ids": ref_ids,
            "m5_matched_contigs": len(shared_contigs) - len(mismatched),
            "mismatched_contigs": mismatched,
            "missing_m5_platforms": [],
            "reason": f"@SQ M5 digest mismatch on contigs {mismatched}: L0 blocked, route to L1/L2",
        }

    return {
        "eligible": True,
        "ref_fasta_ids": ref_ids,
        "m5_matched_contigs": len(shared_contigs),
        "mismatched_contigs": [],
        "missing_m5_platforms": [],
        "reason": "Same-FASTA and @SQ M5 digests verified across all platforms",
    }


def _open_vcf_maybe_gz(path: Path):
    if str(path).endswith((".gz", ".bgz")):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def _tool_env(env: Mapping[str, str] | None = None) -> dict[str, str]:
    merged = dict(os.environ if env is None else env)
    cache_root = Path(merged.get("STUDY_CACHE_DIR", str(DEFAULT_CACHE_DIR)))
    conda_bin = str(cache_root / "conda-cli" / "bin")
    existing = [p for p in merged.get("PATH", "").split(os.pathsep) if p and p != conda_bin]
    merged["PATH"] = os.pathsep.join([conda_bin] + existing)
    return merged


def verify_l1_switch49_vcf_interop(
    vcf_path: Path | str,
    ref_fa: Path | str | None = None,
    *,
    env: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """
    Verify `Switch 49` (`sv_downstream_vcf_interop`) VCF invariants required for L1
    multi-platform normalization & merge:
      - Zero symbolic SV alleles stamped with `InDelLikely` in FILTER.
      - Presence of `##INFO=<ID=SVLEN,Number=A,Type=Integer` when symbolic SVs appear.
      - Presence of `##ALT=<ID=INS` when `<INS>` symbolic SVs appear.
      - When `ref_fa` is provided and `bcftools` is available, `bcftools norm -c w -f <ref>`
        exits 0 with ZERO warnings or REF mismatches.
    """
    vp = Path(vcf_path)
    if not vp.is_file():
        raise FileNotFoundError(f"VCF not found for Switch 49 check: {vp}")

    warnings: list[str] = []
    has_svlen_hdr = False
    has_alt_ins_hdr = False
    saw_symbolic_sv = False
    saw_symbolic_ins = False

    with _open_vcf_maybe_gz(vp) as fh:
        for raw in fh:
            line = raw.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##"):
                if line.startswith("##INFO=<ID=SVLEN,") and "Number=A" in line and "Type=Integer" in line:
                    has_svlen_hdr = True
                if line.startswith("##ALT=<ID=INS,") or line.startswith("##ALT=<ID=INS>"):
                    has_alt_ins_hdr = True
                continue
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 8:
                continue
            alts = [a.strip() for a in cols[4].split(",") if a.strip()]
            flt_tokens = {tok.strip() for tok in cols[6].split(";") if tok.strip()}
            for alt in alts:
                if SYMBOLIC_SV_RE.match(alt):
                    saw_symbolic_sv = True
                    if alt.upper().startswith("<INS"):
                        saw_symbolic_ins = True
                    if "InDelLikely" in flt_tokens:
                        warnings.append(
                            f"Switch 49 violation: symbolic SV {alt} at {cols[0]}:{cols[1]} stamped with InDelLikely"
                        )

    if saw_symbolic_sv and not has_svlen_hdr:
        warnings.append("Switch 49 violation: missing ##INFO=<ID=SVLEN,Number=A,Type=Integer> header")
    if saw_symbolic_ins and not has_alt_ins_hdr:
        warnings.append("Switch 49 violation: missing ##ALT=<ID=INS,...> header")

    bcftools_checked = False
    bcftools_rc: int | None = None
    if ref_fa is not None:
        ref_p = Path(ref_fa)
        if not ref_p.is_file():
            raise FileNotFoundError(f"Reference FASTA not found for Switch 49 bcftools norm: {ref_p}")
        merged_env = _tool_env(env)
        bcftools_bin = shutil.which("bcftools", path=merged_env.get("PATH"))
        if bcftools_bin:
            bcftools_checked = True
            proc = subprocess.run(
                [bcftools_bin, "norm", "-c", "w", "-f", str(ref_p), str(vp), "-Ov", "-o", os.devnull],
                capture_output=True,
                text=True,
                env=merged_env,
                check=False,
            )
            bcftools_rc = int(proc.returncode)
            if bcftools_rc != 0:
                warnings.append(f"Switch 49 bcftools norm exited {bcftools_rc}: {proc.stderr.strip()}")
            for err_line in proc.stderr.splitlines():
                stripped = err_line.strip()
                if not stripped:
                    continue
                if stripped.startswith("Lines") and "total/split/joined/realigned/skipped:" in stripped:
                    continue
                if (
                    "warning" in stripped.lower()
                    or "error" in stripped.lower()
                    or "ref_mismatch" in stripped.lower()
                    or "does not match" in stripped.lower()
                ):
                    warnings.append(f"Switch 49 bcftools norm warning: {stripped}")

    return {
        "passed": len(warnings) == 0,
        "warnings": warnings,
        "bcftools_checked": bcftools_checked,
        "bcftools_returncode": bcftools_rc,
        "vcf_path": str(vp),
    }


def is_pairing_barred_from_gate_c(
    pairing_id: str,
    *,
    is_benchmark_only: bool = False,
    clinical_workflow_class: str = "",
) -> tuple[bool, str | None]:
    """
    Explicitly bar `M5` benchmark-only pairings (and any pairing flagged `is_benchmark_only=True`
    or `BENCHMARK_ONLY`) from contributing to `Gate C` `GO`.
    """
    pid_u = pairing_id.strip().upper()
    wf_u = clinical_workflow_class.strip().upper()
    if (
        pid_u in BENCHMARK_ONLY_PAIRING_IDS
        or pid_u.startswith("M5-")
        or pid_u.startswith("M5_")
        or is_benchmark_only
        or wf_u in BENCHMARK_ONLY_WORKFLOW_CLASSES
    ):
        return True, "M5_BENCHMARK_ONLY_BARRED"
    return False, None


def _call_key(call: Mapping[str, Any]) -> tuple[str, int, str, str]:
    return (
        str(call["chrom"]),
        int(call["pos"]),
        str(call["ref"]).upper(),
        str(call["alt"]).upper(),
    )


def _score_callset(
    called_keys: set[tuple[str, int, str, str]],
    truth_keys: set[tuple[str, int, str, str]],
    eval_bed_bases: int,
) -> dict[str, Any]:
    tp = len(called_keys & truth_keys)
    fp = len(called_keys - truth_keys)
    fn = len(truth_keys - called_keys)
    precision = float(tp / (tp + fp)) if (tp + fp) > 0 else 0.0
    recall = float(tp / (tp + fn)) if (tp + fn) > 0 else 0.0
    f1 = (2.0 * precision * recall / (precision + recall)) if (precision + recall) > 0 else 0.0
    fp_per_mb = (float(fp) * 1_000_000.0 / float(eval_bed_bases)) if eval_bed_bases > 0 else 0.0
    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "called_total": len(called_keys),
        "truth_total": len(truth_keys),
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "fp_per_mb": fp_per_mb,
    }


def _evaluate_l0_calls(pairing: PairingSpec) -> set[tuple[str, int, str, str]]:
    if pairing.l0_calls is not None:
        return {_call_key(c) for c in pairing.l0_calls}
    # Same-FASTA pooled pileup approximation: pool DP & VD across platforms at each locus
    pooled_vd: dict[tuple[str, int, str, str], float] = {}
    pooled_dp: dict[tuple[str, int, str, str], float] = {}
    total_plat_dp = sum(
        (max((int(c.get("dp", 30)) for c in p.calls), default=30) for p in pairing.platforms),
        0,
    )
    for plat in pairing.platforms:
        for call in plat.calls:
            k = _call_key(call)
            dp = float(call.get("dp", 30))
            af = float(call.get("af", 0.5))
            pooled_vd[k] = pooled_vd.get(k, 0.0) + dp * af
            pooled_dp[k] = pooled_dp.get(k, 0.0) + dp
    called: set[tuple[str, int, str, str]] = set()
    for k, vd_sum in pooled_vd.items():
        denom = max(pooled_dp[k], float(total_plat_dp) * 0.5, 1.0)
        if (vd_sum / denom) >= 0.05 and vd_sum >= 3.0:
            called.add(k)
    return called


def _evaluate_l1_calls(pairing: PairingSpec) -> tuple[set[tuple[str, int, str, str]], dict[str, int]]:
    per_locus_count: dict[tuple[str, int, str, str], int] = {}
    for plat in pairing.platforms:
        for k in {_call_key(c) for c in plat.calls}:
            per_locus_count[k] = per_locus_count.get(k, 0) + 1
    union_keys = set(per_locus_count.keys())
    concordant_n = sum(1 for n in per_locus_count.values() if n >= 2)
    single_n = len(union_keys) - concordant_n
    return union_keys, {"union_loci": len(union_keys), "concordant_loci": concordant_n, "single_platform_loci": single_n}


def _evaluate_l2_calls(pairing: PairingSpec) -> tuple[set[tuple[str, int, str, str]], dict[str, int]]:
    """
    L2 platform-error-aware fusion:
    - Multi-platform concordant variants (>= 2 platforms) are always retained.
    - Single-platform homopolymer indels on high-homopolymer-error chemistries
      (`homopolymer_error_rate >= 0.15` and `homopolymer_len >= 5`) are suppressed.
    - Single-platform rescues in low-mappability regions on high-mappability platforms
      (`mappability_weight >= 0.85` and `mapq >= 40`) are preserved.
    """
    by_key: dict[tuple[str, int, str, str], list[tuple[PlatformInput, Mapping[str, Any]]]] = {}
    for plat in pairing.platforms:
        seen_in_plat: set[tuple[str, int, str, str]] = set()
        for call in plat.calls:
            k = _call_key(call)
            if k in seen_in_plat:
                continue
            seen_in_plat.add(k)
            by_key.setdefault(k, []).append((plat, call))

    accepted: set[tuple[str, int, str, str]] = set()
    suppressed_hp = 0
    rescued_low_map = 0

    for k, obs in by_key.items():
        if len(obs) >= 2:
            accepted.add(k)
            continue
        plat, call = obs[0]
        _, _, ref, alt = k
        is_indel = len(ref) != len(alt)
        hp_len = int(call.get("homopolymer_len") or 0)
        af = float(call.get("af", 0.5))
        dp = int(call.get("dp", 30))
        mapq = float(call.get("mapq", 60.0))
        low_map = bool(call.get("low_mappability_region", False))

        # Penalize single-platform homopolymer indels on error-prone chemistries
        if is_indel and hp_len >= 5 and plat.homopolymer_error_rate >= 0.15:
            suppressed_hp += 1
            continue

        # Rescue genuine low-mappability variants on high-mappability long-read platforms
        if low_map and plat.mappability_weight >= 0.85 and mapq >= 40.0 and dp >= 10 and af >= 0.10:
            accepted.add(k)
            rescued_low_map += 1
            continue

        # Conservative single-platform high-confidence fallback when chemistry error is low
        if plat.homopolymer_error_rate < 0.15 and mapq >= 40.0 and dp >= 20 and af >= 0.20:
            accepted.add(k)

    return accepted, {
        "accepted_loci": len(accepted),
        "suppressed_homopolymer_fps": suppressed_hp,
        "rescued_low_mappability_loci": rescued_low_map,
    }


def evaluate_multiplatform_joint_calling(
    pairings: Sequence[PairingSpec | Mapping[str, Any]],
    *,
    min_f1_gain: float = 0.0,
    max_fp_mb_delta: float = 0.0,
    run_switch49_bcftools: bool = True,
    out_path: Path | str | None = None,
    env: Mapping[str, str] | None = None,
) -> dict[str, Any]:
    """
    Evaluate multi-platform joint calling across `L0` (same-FASTA `@SQ M5` merge),
    `L1` (`Switch 49` VCF normalization & reconciliation), and `L2` (platform-aware fusion),
    enforcing strict `Gate C` governance where `M5` benchmark-only pairings are explicitly
    barred from `Gate C` `GO`.
    """
    if not pairings:
        raise ValueError("evaluate_multiplatform_joint_calling requires at least one pairing")

    pairing_results: list[dict[str, Any]] = []
    eligible_ids: list[str] = []
    barred_ids: list[str] = []
    qualifying_ids: list[str] = []

    for raw_pair in pairings:
        pair = _coerce_pairing(raw_pair)
        barred, bar_reason = is_pairing_barred_from_gate_c(
            pair.pairing_id,
            is_benchmark_only=pair.is_benchmark_only,
            clinical_workflow_class=pair.clinical_workflow_class,
        )

        # Single-platform baselines
        single_metrics: dict[str, dict[str, Any]] = {}
        for plat in pair.platforms:
            keys = {_call_key(c) for c in plat.calls}
            single_metrics[plat.platform_id] = _score_callset(keys, pair.truth_calls, pair.eval_bed_bases)

        best_single_f1 = max((m["f1"] for m in single_metrics.values()), default=0.0)
        best_single_fp_mb = min((m["fp_per_mb"] for m in single_metrics.values()), default=0.0)

        # Tier L0: Same-FASTA @SQ M5 merge
        l0_check = check_l0_same_fasta_sq_m5_eligibility(
            pair.platforms,
            ref_fasta_path=pair.ref_fasta_path,
            env=env,
        )
        if l0_check["eligible"]:
            l0_keys = _evaluate_l0_calls(pair)
            l0_tier = {
                "mode": L0_MODE,
                "eligible": True,
                "sq_m5_verified": True,
                "preflight": l0_check,
                "status": "EVALUATED",
                "metrics": _score_callset(l0_keys, pair.truth_calls, pair.eval_bed_bases),
            }
        else:
            l0_tier = {
                "mode": L0_MODE,
                "eligible": False,
                "sq_m5_verified": False,
                "preflight": l0_check,
                "status": "INELIGIBLE_ROUTE_TO_L1_L2",
                "metrics": None,
            }

        # Tier L1: Switch 49 VCF interoperability + normalized reconciliation
        sw49_checks: list[dict[str, Any]] = []
        ref_for_sw49 = pair.ref_fasta_path if run_switch49_bcftools else None
        for plat in pair.platforms:
            if plat.vcf_path is not None and Path(plat.vcf_path).is_file():
                sw49_checks.append(
                    verify_l1_switch49_vcf_interop(plat.vcf_path, ref_fa=ref_for_sw49, env=env)
                )
        sw49_passed = all(c["passed"] for c in sw49_checks) if sw49_checks else True
        l1_keys, l1_stats = _evaluate_l1_calls(pair)
        l1_metrics = _score_callset(l1_keys, pair.truth_calls, pair.eval_bed_bases)
        l1_tier = {
            "mode": L1_MODE,
            "eligible": True,
            "switch49_interop_passed": sw49_passed,
            "switch49_checks": sw49_checks,
            "reconciliation": l1_stats,
            "metrics": l1_metrics,
        }

        # Tier L2: Platform-error-aware fusion
        l2_keys, l2_stats = _evaluate_l2_calls(pair)
        l2_metrics = _score_callset(l2_keys, pair.truth_calls, pair.eval_bed_bases)
        l2_tier = {
            "mode": L2_MODE,
            "eligible": True,
            "fusion_summary": l2_stats,
            "metrics": l2_metrics,
        }

        # Best joint metrics (prefer L2 over L1/L0)
        joint_f1 = l2_metrics["f1"]
        joint_fp_mb = l2_metrics["fp_per_mb"]
        f1_gain = joint_f1 - best_single_f1
        fp_mb_delta = joint_fp_mb - best_single_fp_mb
        analytical_pass = bool(
            sw49_passed and (f1_gain >= float(min_f1_gain)) and (fp_mb_delta <= float(max_fp_mb_delta))
        )

        # Gate C eligibility & M5 bar (M5 NEVER triggers Gate C GO)
        if barred:
            barred_ids.append(pair.pairing_id)
            gate_c_pairing_go = False
        else:
            eligible_ids.append(pair.pairing_id)
            gate_c_pairing_go = analytical_pass
            if gate_c_pairing_go:
                qualifying_ids.append(pair.pairing_id)

        pairing_results.append(
            {
                "pairing_id": pair.pairing_id,
                "donor_group_id": pair.donor_group_id,
                "clinical_workflow_class": pair.clinical_workflow_class,
                "is_benchmark_only": pair.is_benchmark_only,
                "single_platforms": single_metrics,
                "best_single_platform_f1": best_single_f1,
                "best_single_platform_fp_per_mb": best_single_fp_mb,
                "tiers": {
                    "L0": l0_tier,
                    "L1": l1_tier,
                    "L2": l2_tier,
                },
                "f1_gain_vs_best_single": f1_gain,
                "fp_per_mb_delta_vs_best_single": fp_mb_delta,
                "analytical_pass": analytical_pass,
                "gate_c_eligible": not barred,
                "gate_c_barred": barred,
                "gate_c_barred_reason": bar_reason,
                "gate_c_pairing_go": gate_c_pairing_go,
            }
        )

    gate_c_go = len(qualifying_ids) > 0
    report: dict[str, Any] = {
        "pairings": pairing_results,
        "gate_c": {
            "go": gate_c_go,
            "decision": "GO" if gate_c_go else "NO_GO",
            "m5_barred_from_gate_c_go": True,
            "eligible_pairing_ids": eligible_ids,
            "barred_pairing_ids": barred_ids,
            "qualifying_pairing_ids": qualifying_ids,
            "min_f1_gain": float(min_f1_gain),
            "max_fp_mb_delta": float(max_fp_mb_delta),
        },
    }

    if out_path is not None:
        out_p = Path(out_path)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    return report


__all__ = [
    "BENCHMARK_ONLY_PAIRING_IDS",
    "BENCHMARK_ONLY_WORKFLOW_CLASSES",
    "L0_MODE",
    "L1_MODE",
    "L2_MODE",
    "PairingSpec",
    "PlatformInput",
    "check_l0_same_fasta_sq_m5_eligibility",
    "evaluate_multiplatform_joint_calling",
    "is_pairing_barred_from_gate_c",
    "verify_l1_switch49_vcf_interop",
]
