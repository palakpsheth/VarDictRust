"""
Tier D1 fragmentomics geometry engine for VarDictRust clinical-v2-study:
- TierD1Geometry(ufec, fmed_alt_x2, fmed_ref_x2, alt_n, ref_n):
  * Mirrors the 16-byte packed Rust summary struct (`<IIIHH`: u32 ufec, u32 alt_n,
    u32 ref_n, u16 fmed_alt_x2, u16 fmed_ref_x2).
  * Strictly zero Tier D2 fields (no end-motif, nucleosome WPS, periodicity, or DELFI ratios).
  * Properties `fmed_alt` and `fmed_ref` decode `x2 / 2.0` or `None` when count == 0.
- compute_locus_fragmentomics(bam_path, chrom, pos1, ref, alt, single_primer=False):
  * Indexed BAM/CRAM fetch around `pos1`.
  * Deduplicates overlapping R1+R2 mate pairs into fragment observations.
  * Computes UFEC keying `(start_5p, end_3p, consensus_mol_id[MI/UG])`.
  * When `single_primer=True` (SPE libraries such as QIAseq), scores the unprimed
    3' shear/ligation end only so primed 5'-end trimming jitter never inflates UFEC.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import struct
from typing import Any, ClassVar, Sequence

import pysam

DEFAULT_MAX_FRAG_LEN = 30_000
_U16_MAX = 0xFFFF
_U32_MAX = 0xFFFFFFFF


@dataclass(frozen=True, slots=True)
class TierD1Geometry:
    """
    Compact Tier D1 fragmentomics locus summary mirroring the 16-byte Rust struct.

    Strictly contains ONLY the 5 Tier D1 integer fields:
      - ufec: Unique Fragment Endpoint Count among ALT-supporting fragments
      - fmed_alt_x2: 2 * exact median fragment length (bp) for ALT fragments (0 when alt_n == 0)
      - fmed_ref_x2: 2 * exact median fragment length (bp) for REF fragments (0 when ref_n == 0)
      - alt_n: Count of ALT-supporting fragments
      - ref_n: Count of REF-supporting fragments
    """

    ufec: int
    fmed_alt_x2: int
    fmed_ref_x2: int
    alt_n: int
    ref_n: int

    STRUCT_FORMAT: ClassVar[str] = "<IIIHH"
    STRUCT_SIZE_BYTES: ClassVar[int] = 16

    def __post_init__(self) -> None:
        for name in ("ufec", "fmed_alt_x2", "fmed_ref_x2", "alt_n", "ref_n"):
            val = getattr(self, name)
            if not isinstance(val, int) or isinstance(val, bool) or val < 0:
                raise ValueError(f"TierD1Geometry.{name} must be a non-negative int, got {val!r}")

    @property
    def fmed_alt(self) -> float | None:
        """Exact median fragment length (bp) of ALT-supporting fragments, or None if alt_n == 0."""
        if self.alt_n == 0 or self.fmed_alt_x2 <= 0:
            return None
        return self.fmed_alt_x2 / 2.0

    @property
    def fmed_ref(self) -> float | None:
        """Exact median fragment length (bp) of REF-supporting fragments, or None if ref_n == 0."""
        if self.ref_n == 0 or self.fmed_ref_x2 <= 0:
            return None
        return self.fmed_ref_x2 / 2.0

    def pack_16b(self) -> bytes:
        """Serialize into the exact 16-byte little-endian Rust Tier D1 wire representation."""
        return struct.pack(
            self.STRUCT_FORMAT,
            min(self.ufec, _U32_MAX),
            min(self.alt_n, _U32_MAX),
            min(self.ref_n, _U32_MAX),
            min(self.fmed_alt_x2, _U16_MAX),
            min(self.fmed_ref_x2, _U16_MAX),
        )

    @classmethod
    def unpack_16b(cls, raw: bytes | bytearray | memoryview) -> TierD1Geometry:
        """Deserialize from the 16-byte little-endian Rust Tier D1 wire representation."""
        if len(raw) != cls.STRUCT_SIZE_BYTES:
            raise ValueError(
                f"Expected exactly {cls.STRUCT_SIZE_BYTES} bytes for TierD1Geometry, got {len(raw)}"
            )
        ufec, alt_n, ref_n, fmed_alt_x2, fmed_ref_x2 = struct.unpack(cls.STRUCT_FORMAT, raw)
        return cls(
            ufec=ufec,
            fmed_alt_x2=fmed_alt_x2,
            fmed_ref_x2=fmed_ref_x2,
            alt_n=alt_n,
            ref_n=ref_n,
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "ufec": self.ufec,
            "fmed_alt_x2": self.fmed_alt_x2,
            "fmed_ref_x2": self.fmed_ref_x2,
            "alt_n": self.alt_n,
            "ref_n": self.ref_n,
            "fmed_alt": self.fmed_alt,
            "fmed_ref": self.fmed_ref,
        }


def resolve_bam_contig(af: pysam.AlignmentFile, chrom: str) -> str | None:
    """Resolve `chrom` against BAM/CRAM header references, tolerating chr-prefix toggling."""
    refs = af.references
    if chrom in refs:
        return chrom
    if chrom.startswith("chr"):
        alt = chrom[3:]
        if alt in refs:
            return alt
        if chrom == "chrM" and "MT" in refs:
            return "MT"
    else:
        alt = f"chr{chrom}"
        if alt in refs:
            return alt
        if chrom == "MT" and "chrM" in refs:
            return "chrM"
    return None


def extract_consensus_mol_id(read: pysam.AlignedSegment) -> str | None:
    """
    Extract consensus molecule identifier from fgumi/fgbio `MI:Z` or UMI-tools `UG:i`.
    Returns normalized tag-prefixed string or None if neither consensus tag is present.
    """
    if read.has_tag("MI"):
        raw = str(read.get_tag("MI")).strip()
        if raw:
            return f"MI:{raw}"
    if read.has_tag("UG"):
        raw_ug = read.get_tag("UG")
        if raw_ug is not None:
            return f"UG:{raw_ug}"
    return None


def _median_x2(values: Sequence[int]) -> int:
    """Return exact integer `2 * median(values)` (0 when empty)."""
    n = len(values)
    if n == 0:
        return 0
    ordered = sorted(values)
    mid = n // 2
    if n % 2 == 1:
        return 2 * ordered[mid]
    return ordered[mid - 1] + ordered[mid]


def _is_repeat_shift_compatible(
    seq: str,
    start_q: int,
    target_shift: int,
    unit: str,
) -> bool:
    """Check if an indel shifted by `target_shift` bases lies within a tandem repeat of `unit`."""
    if target_shift == 0:
        return True
    u_len = len(unit)
    if u_len == 0:
        return False
    if target_shift > 0:
        span = seq[start_q : start_q + target_shift]
    else:
        lo = start_q + target_shift
        if lo < 0:
            return False
        span = seq[lo:start_q]
    if not span:
        return False
    # Every base in the traversed shift span must match the cyclic repeat unit
    return all(ch == unit[idx % u_len] for idx, ch in enumerate(span))


def classify_read_allele(
    read: pysam.AlignedSegment,
    pos0: int,
    ref: str,
    alt: str,
) -> tuple[str, int]:
    """
    Classify a single aligned read at 0-based `pos0` against VCF `ref` / `alt`.

    Returns `(label, base_qual)` where `label` is one of:
      - `"ALT"`: read supports `alt`
      - `"REF"`: read spans the locus without conflicting indels and matches `ref`
      - `"OTHER"`: read covers the locus with a different allele/indel/skip
      - `"UNCOVERED"`: read does not cover `pos0`
    """
    if (
        read.is_unmapped
        or read.reference_start is None
        or read.reference_end is None
        or read.query_sequence is None
        or not read.cigartuples
    ):
        return ("UNCOVERED", 0)

    ref_u = ref.upper()
    alt_u = alt.upper()
    ref_len = len(ref_u)
    alt_len = len(alt_u)

    if read.reference_start > pos0 or read.reference_end <= pos0:
        return ("UNCOVERED", 0)

    seq = read.query_sequence.upper()
    quals = read.query_qualities
    cig = read.cigartuples

    # 1. SNV (1 bp -> 1 bp)
    if ref_len == 1 and alt_len == 1:
        rpos = read.reference_start
        qpos = 0
        for idx, (op, length) in enumerate(cig):
            if op in (0, 7, 8):  # M, =, X
                if rpos <= pos0 < rpos + length:
                    off = pos0 - rpos
                    q_idx = qpos + off
                    if q_idx >= len(seq):
                        return ("UNCOVERED", 0)
                    base = seq[q_idx]
                    bq = int(quals[q_idx]) if quals is not None and q_idx < len(quals) else 30
                    # If immediately followed by an indel anchored at pos0, do not call SNV/REF
                    if off == length - 1 and idx + 1 < len(cig) and cig[idx + 1][0] in (1, 2):
                        return ("OTHER", bq)
                    if base == alt_u:
                        return ("ALT", bq)
                    if base == ref_u:
                        return ("REF", bq)
                    return ("OTHER", bq)
                rpos += length
                qpos += length
            elif op in (1, 4):  # I, S
                qpos += length
            elif op in (2, 3):  # D, N
                if rpos <= pos0 < rpos + length:
                    return ("OTHER", 0)
                rpos += length
        return ("UNCOVERED", 0)

    # 2. Pure Deletion (VCF-anchored: ref starts with alt, len(ref) > len(alt))
    if ref_len > alt_len and ref_u.startswith(alt_u):
        del_start0 = pos0 + alt_len
        del_len = ref_len - alt_len
        del_seq = ref_u[alt_len:]
        rpos = read.reference_start
        qpos = 0
        saw_ref_anchor = False
        anchor_bq = 30
        ref_window_bases: list[str] = []
        has_indel_near = False
        repeat_slack = max(12, del_len * 4)

        for op, length in cig:
            if op in (0, 7, 8):
                if rpos <= pos0 < rpos + length:
                    aq = qpos + (pos0 - rpos)
                    saw_ref_anchor = True
                    if quals is not None and aq < len(quals):
                        anchor_bq = int(quals[aq])
                # Collect bases overlapping [pos0, pos0 + ref_len)
                ov_lo = max(rpos, pos0)
                ov_hi = min(rpos + length, pos0 + ref_len)
                if ov_hi > ov_lo:
                    q_lo = qpos + (ov_lo - rpos)
                    q_hi = qpos + (ov_hi - rpos)
                    ref_window_bases.append(seq[q_lo:q_hi])
                rpos += length
                qpos += length
            elif op == 1:  # I
                if pos0 < rpos < pos0 + ref_len:
                    has_indel_near = True
                qpos += length
            elif op == 4:  # S
                qpos += length
            elif op == 2:  # D
                if length == del_len and rpos == del_start0:
                    return ("ALT", anchor_bq)
                # Homopolymer / tandem-repeat right/left shift equivalence
                if (
                    length == del_len
                    and abs(rpos - del_start0) <= repeat_slack
                    and _is_repeat_shift_compatible(seq, qpos, rpos - del_start0, del_seq)
                ):
                    return ("ALT", anchor_bq)
                if rpos < pos0 + ref_len and rpos + length > pos0:
                    has_indel_near = True
                rpos += length
            elif op == 3:  # N
                if rpos < pos0 + ref_len and rpos + length > pos0:
                    return ("OTHER", 0)
                rpos += length

        if read.reference_end < pos0 + ref_len:
            return ("UNCOVERED", 0)
        if not has_indel_near and saw_ref_anchor and "".join(ref_window_bases) == ref_u:
            return ("REF", anchor_bq)
        return ("OTHER", anchor_bq)

    # 3. Pure Insertion (VCF-anchored: alt starts with ref, len(alt) > len(ref))
    if alt_len > ref_len and alt_u.startswith(ref_u):
        ins_pos0 = pos0 + ref_len
        ins_seq = alt_u[ref_len:]
        ins_len = len(ins_seq)
        rpos = read.reference_start
        qpos = 0
        anchor_bq = 30
        ref_window_bases = []
        has_indel_near = False
        repeat_slack = max(12, ins_len * 4)

        for op, length in cig:
            if op in (0, 7, 8):
                if rpos <= pos0 < rpos + length:
                    aq = qpos + (pos0 - rpos)
                    if quals is not None and aq < len(quals):
                        anchor_bq = int(quals[aq])
                ov_lo = max(rpos, pos0)
                ov_hi = min(rpos + length, pos0 + ref_len)
                if ov_hi > ov_lo:
                    ref_window_bases.append(seq[qpos + (ov_lo - rpos) : qpos + (ov_hi - rpos)])
                rpos += length
                qpos += length
            elif op == 1:  # I
                ins_obs = seq[qpos : qpos + length]
                ins_bq = (
                    int(sum(quals[qpos : qpos + length]) / length)
                    if quals is not None and length > 0 and qpos + length <= len(quals)
                    else anchor_bq
                )
                if length == ins_len and rpos == ins_pos0 and ins_obs == ins_seq:
                    return ("ALT", ins_bq)
                if (
                    length == ins_len
                    and ins_obs == ins_seq
                    and abs(rpos - ins_pos0) <= repeat_slack
                    and _is_repeat_shift_compatible(seq, qpos, rpos - ins_pos0, ins_seq)
                ):
                    return ("ALT", ins_bq)
                if pos0 <= rpos <= pos0 + ref_len:
                    has_indel_near = True
                qpos += length
            elif op == 4:
                qpos += length
            elif op in (2, 3):
                if rpos < pos0 + ref_len and rpos + length > pos0:
                    has_indel_near = True
                rpos += length

        if read.reference_end < pos0 + ref_len:
            return ("UNCOVERED", 0)
        if not has_indel_near and "".join(ref_window_bases) == ref_u:
            return ("REF", anchor_bq)
        return ("OTHER", anchor_bq)

    # 4. MNV / Complex substitution
    if read.reference_end < pos0 + ref_len:
        return ("UNCOVERED", 0)
    rpos = read.reference_start
    qpos = 0
    collected: list[str] = []
    bqs: list[int] = []
    for op, length in cig:
        if op in (0, 7, 8):
            ov_lo = max(rpos, pos0)
            ov_hi = min(rpos + length, pos0 + ref_len)
            if ov_hi > ov_lo:
                q_lo = qpos + (ov_lo - rpos)
                q_hi = qpos + (ov_hi - rpos)
                collected.append(seq[q_lo:q_hi])
                if quals is not None:
                    bqs.extend(int(quals[k]) for k in range(q_lo, min(q_hi, len(quals))))
            rpos += length
            qpos += length
        elif op == 1:
            if pos0 < rpos < pos0 + ref_len:
                collected.append(seq[qpos : qpos + length])
                if quals is not None:
                    bqs.extend(int(quals[k]) for k in range(qpos, min(qpos + length, len(quals))))
            qpos += length
        elif op == 4:
            qpos += length
        elif op in (2, 3):
            rpos += length

    obs_allele = "".join(collected)
    mean_bq = int(round(sum(bqs) / len(bqs))) if bqs else 30
    if obs_allele == alt_u:
        return ("ALT", mean_bq)
    if obs_allele == ref_u:
        return ("REF", mean_bq)
    return ("OTHER", mean_bq)


def _fragment_span_and_length(mates: Sequence[pysam.AlignedSegment]) -> tuple[int, int, int]:
    """
    Compute `(frag_start, frag_end, frag_len)` in 0-based half-open genomic coordinates
    from one or both observed mates of a fragment.
    """
    if len(mates) >= 2:
        frag_start = min(m.reference_start for m in mates if m.reference_start is not None)
        frag_end = max(m.reference_end for m in mates if m.reference_end is not None)
        frag_len = max(0, frag_end - frag_start)
        if frag_len == 0:
            tlen = abs(mates[0].template_length)
            if tlen > 0:
                frag_len = tlen
        return frag_start, frag_end, frag_len

    m = mates[0]
    r_start = int(m.reference_start)
    r_end = int(m.reference_end)
    if (
        m.is_paired
        and not m.mate_is_unmapped
        and m.reference_id == m.next_reference_id
        and m.template_length != 0
    ):
        tlen = int(m.template_length)
        if tlen > 0:
            return r_start, r_start + tlen, tlen
        return r_end + tlen, r_end, -tlen
    return r_start, r_end, max(0, r_end - r_start)


def _unprimed_3p_coordinate(
    mates: Sequence[pysam.AlignedSegment],
    frag_start: int,
    frag_end: int,
) -> int:
    """
    Compute the unprimed 3' shear/ligation coordinate for Single-Primer Extension (SPE):
    - If the primed strand (R1, or single-end read) aligns forward (`not is_reverse`),
      its 5' end (`frag_start`) is primer-anchored and its 3' end (`frag_end`) is unprimed.
    - If the primed strand aligns reverse (`is_reverse`, as in QIAseq reverse-primed R1),
      its 5' end (`frag_end`) is primer-anchored and its 3' extension end (`frag_start`) is unprimed.
    - When only R2 is observed in a standard FR pair, R1's strand is `not R2.is_reverse`.
    """
    anchor = next((m for m in mates if m.is_read1), mates[0])
    primed_is_reverse = (
        anchor.is_reverse if (not anchor.is_paired or anchor.is_read1) else (not anchor.is_reverse)
    )
    return frag_start if primed_is_reverse else frag_end


def compute_locus_fragmentomics_from_open(
    af: pysam.AlignmentFile,
    chrom: str,
    pos1: int,
    ref: str,
    alt: str,
    *,
    single_primer: bool = False,
    max_frag_len: int = DEFAULT_MAX_FRAG_LEN,
) -> TierD1Geometry:
    """Compute `TierD1Geometry` from an already-open indexed `pysam.AlignmentFile`."""
    if pos1 < 1:
        raise ValueError(f"pos1 must be 1-based (>= 1), got {pos1!r}")
    if not ref or not alt:
        raise ValueError(f"ref and alt must be non-empty, got ref={ref!r}, alt={alt!r}")

    bam_chrom = resolve_bam_contig(af, chrom)
    if bam_chrom is None:
        return TierD1Geometry(ufec=0, fmed_alt_x2=0, fmed_ref_x2=0, alt_n=0, ref_n=0)

    pos0 = pos1 - 1
    fetch_end0 = pos0 + max(1, len(ref))

    # Group covering primary non-duplicate reads by (query_name, consensus_mol_id)
    groups: dict[tuple[str, str | None], list[tuple[pysam.AlignedSegment, str, int]]] = {}
    for read in af.fetch(bam_chrom, pos0, fetch_end0):
        if (
            read.is_unmapped
            or read.is_secondary
            or read.is_supplementary
            or read.is_qcfail
            or read.is_duplicate
        ):
            continue
        label, bq = classify_read_allele(read, pos0, ref, alt)
        if label == "UNCOVERED":
            continue
        mol_id = extract_consensus_mol_id(read)
        qname = read.query_name or ""
        groups.setdefault((qname, mol_id), []).append((read, label, bq))

    alt_lengths: list[int] = []
    ref_lengths: list[int] = []
    alt_ufec_keys: set[tuple[int | None, int, str | None]] = set()

    for (_qname, mol_id), obs in groups.items():
        labels = {lbl for _, lbl, _ in obs}
        if labels == {"ALT"}:
            frag_label = "ALT"
        elif labels == {"REF"}:
            frag_label = "REF"
        elif "ALT" in labels and "REF" in labels:
            max_alt_q = max(bq for _, lbl, bq in obs if lbl == "ALT")
            max_ref_q = max(bq for _, lbl, bq in obs if lbl == "REF")
            if max_alt_q > max_ref_q:
                frag_label = "ALT"
            elif max_ref_q > max_alt_q:
                frag_label = "REF"
            else:
                frag_label = "OTHER"
        else:
            continue

        if frag_label not in ("ALT", "REF"):
            continue

        mates = [r for r, _, _ in obs]
        frag_start, frag_end, frag_len = _fragment_span_and_length(mates)
        if frag_len <= 0 or frag_len > max_frag_len:
            continue

        if frag_label == "ALT":
            alt_lengths.append(frag_len)
            if single_primer:
                unprimed_3p = _unprimed_3p_coordinate(mates, frag_start, frag_end)
                alt_ufec_keys.add((None, unprimed_3p, mol_id))
            else:
                alt_ufec_keys.add((frag_start, frag_end, mol_id))
        else:
            ref_lengths.append(frag_len)

    return TierD1Geometry(
        ufec=len(alt_ufec_keys),
        fmed_alt_x2=_median_x2(alt_lengths),
        fmed_ref_x2=_median_x2(ref_lengths),
        alt_n=len(alt_lengths),
        ref_n=len(ref_lengths),
    )


def compute_locus_fragmentomics(
    bam_path: Path | str,
    chrom: str,
    pos1: int,
    ref: str,
    alt: str,
    single_primer: bool = False,
    *,
    reference_filename: Path | str | None = None,
    max_frag_len: int = DEFAULT_MAX_FRAG_LEN,
) -> TierD1Geometry:
    """
    Compute compact Tier D1 fragmentomics geometry (`TierD1Geometry`) at a single locus
    via indexed BAM/CRAM fetch.
    """
    path = Path(bam_path)
    if not path.is_file():
        raise FileNotFoundError(f"Alignment file not found: {path}")

    is_cram = path.suffix.lower() == ".cram"
    mode = "rc" if is_cram else "rb"
    kwargs: dict[str, Any] = {}
    if reference_filename is not None:
        kwargs["reference_filename"] = str(reference_filename)
    elif is_cram:
        raise ValueError(f"reference_filename is required to open CRAM alignment: {path}")

    with pysam.AlignmentFile(str(path), mode, **kwargs) as af:
        return compute_locus_fragmentomics_from_open(
            af,
            chrom,
            pos1,
            ref,
            alt,
            single_primer=single_primer,
            max_frag_len=max_frag_len,
        )


__all__ = [
    "DEFAULT_MAX_FRAG_LEN",
    "TierD1Geometry",
    "classify_read_allele",
    "compute_locus_fragmentomics",
    "compute_locus_fragmentomics_from_open",
    "extract_consensus_mol_id",
    "resolve_bam_contig",
]
