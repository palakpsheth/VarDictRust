#!/usr/bin/env python3
"""
Task O6 TDD integration suite covering:
1. Pure-stdlib purity (`harness/tests/test_stdlib_purity.py`) & zero top-level `import oci`
   by locating `oci_burst_cli.py` strictly under `lib/` (never `scripts/`).
2. `lib/oci_burst_cli.py`:
   - `build_parser()` & `main(argv=None) -> int` covering all 12 subcommands
     (`status`, `plan`, `bootstrap-a1`, `bootstrap-p0`, `run-phase1`,
     `run-global-plane2a`, `drain-loop`, `cross-arch-verify`, `run-rerun`,
     `audit-always-free`, `teardown-paid`, `smoke-live`).
   - Strict `--confirm-oci-budget-usd <= 240.00` enforcement (rc=2 on violation),
     `--mode={always-free-sentinel,zero-footprint}` defaulting to `always-free-sentinel`,
     JSON stdout receipts, secret redaction, and `gcp_burst == "off"`.
   - Real-data `plan` against `config/plane0_pods_manifest.json` and real-data
     `cross-arch-verify` against `golden/vardict.simple.vcf`.
3. `reproduce_study.sh` OCI allowlist & non-stub worker integration:
   - Valid `bash -n` syntax, executable bit, zero `eval`.
   - Allows `restore-only` in `--drive-archive` (`auto|on|off|restore-only`).
   - Enforces `--oci-burst=<off|phase1|rerun|drain|teardown-paid>` and
     `--confirm-oci-budget-usd` (`1..24000` cents), rejects simultaneous non-off
     `--oci-burst` and `--gcp-burst` (rc=2), requires `--confirm-oci-budget-usd` on
     `phase1`/`rerun`, requires `--engine-tag` on `rerun`, forwards all flags via
     quoted array to `${PYTHON_BIN} -m lib.oci_burst_cli`.
   - Enforces strict lock-bypass predicate on `--oci-burst=drain` (lock-free ONLY when
     `OCI_BURST == "drain"` AND `--stage`, `--bootstrap`, `--verify`, `--pods`/`--pod`
     are all unset).
   - Non-stub wiring of `run_compute_pod`, `run_harvest_goldens`, and `run_aggregate`
     to `lib.oci_colocated_orchestrator`.

# Real-data provenance:
# - benchmarks/clinical-v2-study/config/plane0_pods_manifest.json (schema_version=2)
# - /mnt/media_backups/VarDictRust/golden/vardict.simple.vcf (real VarDictJava/VarDictRust golden VCF)
"""

from __future__ import annotations

import ast
import fcntl
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import stat
import subprocess
import sys
import uuid

import pytest

from lib._conveyor import DEFAULT_CACHE_DIR
from lib.oci_burst_cli import (
    ALL_SUBCOMMANDS,
    DEFAULT_OCI_BUDGET_CAP_USD,
    build_parser,
    main as oci_cli_main,
    redact_payload,
)
from lib.resource_governor import CheckpointLedger

STUDY_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
REPRODUCE_SH = STUDY_DIR / "reproduce_study.sh"
MANIFEST_PATH = STUDY_DIR / "config" / "plane0_pods_manifest.json"
OCI_CLI_PATH = STUDY_DIR / "lib" / "oci_burst_cli.py"
SCRIPTS_FORBIDDEN_PATH = STUDY_DIR / "scripts" / "oci_burst_cli.py"
GOLDEN_SIMPLE_VCF = REPO_ROOT / "golden" / "vardict.simple.vcf"
READONLY_VARDICTRUST_BIN = Path("/mnt/media_backups/VarDictRust/target/release/vardictrust")
ALL_PHASE1_PODS: tuple[str, ...] = (
    "P1",
    "P2",
    "P3",
    "P4a",
    "P4b",
    "P5a",
    "P5b",
    "P6a",
    "P6b",
    "P7",
    "P8a",
    "P8b",
    "P8c",
    "P9",
    "P10a",
    "P10b",
)


@pytest.fixture
def oci_tmp_dir() -> Path:
    """Isolated test workspace strictly under $STUDY_CACHE_DIR/tmp/pytest_oci_*."""
    d = Path(DEFAULT_CACHE_DIR) / "tmp" / f"pytest_oci_{uuid.uuid4().hex[:8]}"
    d.mkdir(parents=True, exist_ok=True)
    yield d
    shutil.rmtree(d, ignore_errors=True)


def _run_reproduce(
    args: list[str],
    *,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    env = dict(os.environ)
    if extra_env:
        env.update(extra_env)
    return subprocess.run(
        ["bash", str(REPRODUCE_SH), *args],
        cwd=str(REPO_ROOT),
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


# ---------------------------------------------------------------------------
# 1. Stdlib Purity & Module Placement (Review Focus #5)
# ---------------------------------------------------------------------------


def test_stdlib_purity_and_reproduce_sh_oci_allowlist() -> None:
    """oci_burst_cli.py lives under lib/ (never scripts/), zero top-level `import oci`, TestStdlibPurity green."""
    assert OCI_CLI_PATH.is_file(), f"Missing {OCI_CLI_PATH}"
    assert not SCRIPTS_FORBIDDEN_PATH.exists(), (
        f"Forbidden placement {SCRIPTS_FORBIDDEN_PATH} would violate TestStdlibPurity"
    )

    tree = ast.parse(OCI_CLI_PATH.read_text(encoding="utf-8"), filename=str(OCI_CLI_PATH))
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                assert alias.name.split(".")[0] != "oci", f"Forbidden import oci at line {node.lineno}"
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                assert node.module.split(".")[0] != "oci", f"Forbidden from oci import at line {node.lineno}"

    purity = subprocess.run(
        ["python3", "-m", "unittest", "harness/tests/test_stdlib_purity.py"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert purity.returncode == 0, f"TestStdlibPurity failed:\nstdout={purity.stdout}\nstderr={purity.stderr}"

    # reproduce_study.sh syntax, executable bit, zero eval
    assert REPRODUCE_SH.is_file()
    assert bool(REPRODUCE_SH.stat().st_mode & stat.S_IXUSR)
    syn = subprocess.run(["bash", "-n", str(REPRODUCE_SH)], capture_output=True, text=True, check=False)
    assert syn.returncode == 0, f"bash -n failed: {syn.stderr}"
    for lineno, line in enumerate(REPRODUCE_SH.read_text(encoding="utf-8").splitlines(), start=1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        assert not re.search(r"\beval\b", stripped), f"Forbidden eval at line {lineno}: {line}"


# ---------------------------------------------------------------------------
# 2. lib/oci_burst_cli.py: 11 subcommands, parser, budget guards, redaction
# ---------------------------------------------------------------------------


def test_oci_burst_cli_parser_covers_all_11_subcommands_and_defaults(oci_tmp_dir: Path) -> None:
    assert len(ALL_SUBCOMMANDS) == 12
    parser = build_parser()
    for subcmd in ALL_SUBCOMMANDS:
        ns = parser.parse_args(
            [
                subcmd,
                "--manifest",
                str(MANIFEST_PATH),
                "--cache-dir",
                str(oci_tmp_dir),
                "--vardictrust-bin",
                "/mnt/media_backups/VarDictRust/target/release/vardictrust",
                "--engine-tag",
                "v2.0.0-rc1",
                "--arms",
                "Arm_B1,Arm_B1_gateG,Arm_B2,Arm_B2_cal",
                "--baseline-tag",
                "v1.3.x-baseline",
                "--baseline-results-dir",
                str(oci_tmp_dir / "baseline_results"),
                "--drive-archive",
                "restore-only",
                "--rclone-remote",
                "vardictrust_gdrive",
                "--confirm-oci-budget-usd",
                "40.00",
                "--dry-run",
            ]
        )
        assert ns.command == subcmd
        assert ns.mode == "always-free-sentinel"
        assert ns.drive_archive == "restore-only"
        assert ns.dry_run is True

    ns_zf = parser.parse_args(["teardown-paid", "--mode", "zero-footprint", "--dry-run"])
    assert ns_zf.mode == "zero-footprint"


@pytest.mark.parametrize(
    "bad_budget",
    ["240.01", "241", "300.00", "0", "0.00", "-1", "40.000", "40;id", "NaN", "inf"],
)
def test_oci_burst_cli_rejects_budget_violations_rc2(
    oci_tmp_dir: Path,
    bad_budget: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    rc = oci_cli_main(
        [
            "plan",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
            "--confirm-oci-budget-usd",
            bad_budget,
            "--dry-run",
        ]
    )
    assert rc == 2
    captured = capsys.readouterr()
    assert "confirm-oci-budget-usd" in captured.err.lower() or "budget" in captured.err.lower()


def test_oci_burst_cli_validation_guards_rc2(oci_tmp_dir: Path) -> None:
    # Outside /mnt/media_backups/ rejected via live validate_media_backups_path
    assert oci_cli_main(["plan", "--cache-dir", "/tmp/outside_media_backups", "--dry-run"]) == 2
    # run-rerun requires --engine-tag
    assert oci_cli_main(
        [
            "run-rerun",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
            "--confirm-oci-budget-usd",
            "40.00",
            "--dry-run",
        ]
    ) == 2
    # Live run-phase1 requires --confirm-oci-budget-usd
    assert oci_cli_main(
        ["run-phase1", "--manifest", str(MANIFEST_PATH), "--cache-dir", str(oci_tmp_dir)]
    ) == 2
    # Live run-rerun requires --confirm-oci-budget-usd
    assert oci_cli_main(
        [
            "run-rerun",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
            "--engine-tag",
            "v2.0.0-rc1",
        ]
    ) == 2
    # Live smoke-live requires --confirm-oci-budget-usd
    assert oci_cli_main(["smoke-live", "--cache-dir", str(oci_tmp_dir)]) == 2


def test_oci_burst_cli_plan_and_all_11_subcommands_dry_run_json_receipts(
    oci_tmp_dir: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    # Real-data provenance: config/plane0_pods_manifest.json + golden/vardict.simple.vcf
    assert MANIFEST_PATH.is_file()
    assert GOLDEN_SIMPLE_VCF.is_file()

    # 1. plan
    rc_plan = oci_cli_main(
        ["plan", "--manifest", str(MANIFEST_PATH), "--cache-dir", str(oci_tmp_dir), "--dry-run"]
    )
    assert rc_plan == 0
    plan_out = json.loads(capsys.readouterr().out)
    assert plan_out["command"] == "plan"
    assert plan_out["ok"] is True
    assert plan_out["max_budget_usd"] == pytest.approx(DEFAULT_OCI_BUDGET_CAP_USD)
    assert plan_out["gcp_burst"] == "off"
    assert "p0_bootstrap" in plan_out
    assert "phase1_plan" in plan_out

    # 2. status
    assert oci_cli_main(["status", "--cache-dir", str(oci_tmp_dir), "--dry-run"]) == 0
    status_out = json.loads(capsys.readouterr().out)
    assert status_out["command"] == "status"
    assert status_out["max_budget_usd"] == pytest.approx(240.0)
    assert status_out["gcp_burst"] == "off"

    # 3. bootstrap-a1
    assert oci_cli_main(["bootstrap-a1", "--cache-dir", str(oci_tmp_dir), "--dry-run"]) == 0
    a1_out = json.loads(capsys.readouterr().out)
    assert a1_out["command"] == "bootstrap-a1"
    assert a1_out["boot_volume_gb"] == 150
    assert a1_out["boot_volume_vpus"] == 10
    assert len(a1_out["cloud_init_sha256"]) == 64

    # 4. bootstrap-p0
    assert (
        oci_cli_main(
            ["bootstrap-p0", "--manifest", str(MANIFEST_PATH), "--cache-dir", str(oci_tmp_dir), "--dry-run"]
        )
        == 0
    )
    p0_out = json.loads(capsys.readouterr().out)
    assert p0_out["command"] == "bootstrap-p0"
    assert "p0_bootstrap" in p0_out

    # 5. run-phase1
    assert (
        oci_cli_main(
            [
                "run-phase1",
                "--manifest",
                str(MANIFEST_PATH),
                "--cache-dir",
                str(oci_tmp_dir),
                "--confirm-oci-budget-usd",
                "200.00",
                "--dry-run",
            ]
        )
        == 0
    )
    ph1_out = json.loads(capsys.readouterr().out)
    assert ph1_out["command"] == "run-phase1"
    assert ph1_out["max_budget_usd"] == pytest.approx(200.0)
    assert ph1_out["gcp_burst"] == "off"

    # 6. run-global-plane2a (seed P1..P10b COMPLETED in isolated ledger under oci_tmp_dir)
    p2a_ledger_path = oci_tmp_dir / "runs" / "v1.3.x-baseline" / "checkpoint_ledger.jsonl"
    p2a_ledger_path.parent.mkdir(parents=True, exist_ok=True)
    p2a_ledger = CheckpointLedger(p2a_ledger_path)
    from lib.cohort_stager import record_pod_completed

    for pod in ALL_PHASE1_PODS:
        record_pod_completed(p2a_ledger, pod)
    assert (
        oci_cli_main(
            [
                "run-global-plane2a",
                "--cache-dir",
                str(oci_tmp_dir),
                "--engine-tag",
                "v1.3.x-baseline",
                "--dry-run",
            ]
        )
        == 0
    )
    p2a_out = json.loads(capsys.readouterr().out)
    assert p2a_out["command"] == "run-global-plane2a"
    assert p2a_out["ok"] is True

    # 7. drain-loop
    assert (
        oci_cli_main(
            ["drain-loop", "--manifest", str(MANIFEST_PATH), "--cache-dir", str(oci_tmp_dir), "--dry-run"]
        )
        == 0
    )
    drain_out = json.loads(capsys.readouterr().out)
    assert drain_out["command"] == "drain-loop"
    assert drain_out["ok"] is True

    # 8. cross-arch-verify (real verbatim golden/vardict.simple.vcf)
    x86_dir = oci_tmp_dir / "runs" / "v2.0.0-rc1" / "cross_arch" / "x86_64"
    arm_dir = oci_tmp_dir / "runs" / "v2.0.0-rc1" / "cross_arch" / "aarch64"
    x86_dir.mkdir(parents=True, exist_ok=True)
    arm_dir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(GOLDEN_SIMPLE_VCF, x86_dir / "vardict.simple.vcf")
    shutil.copy2(GOLDEN_SIMPLE_VCF, arm_dir / "vardict.simple.vcf")
    assert (
        oci_cli_main(
            [
                "cross-arch-verify",
                "--cache-dir",
                str(oci_tmp_dir),
                "--engine-tag",
                "v2.0.0-rc1",
                "--dry-run",
            ]
        )
        == 0
    )
    xarch_out = json.loads(capsys.readouterr().out)
    assert xarch_out["command"] == "cross-arch-verify"
    assert xarch_out["ok"] is True
    assert xarch_out["eps"] == 0.0
    assert xarch_out["x86_vcf_count"] == 1
    assert xarch_out["aarch64_vcf_count"] == 1

    # 9. run-rerun (using real built x86_64 vardictrust ELF binary for SHA-256 + --allow-detached-bin introspection)
    assert READONLY_VARDICTRUST_BIN.is_file(), f"Missing real vardictrust binary: {READONLY_VARDICTRUST_BIN}"
    assert (
        oci_cli_main(
            [
                "run-rerun",
                "--manifest",
                str(MANIFEST_PATH),
                "--cache-dir",
                str(oci_tmp_dir),
                "--engine-tag",
                "v2.0.0-rc1",
                "--arms",
                "Arm_B1,Arm_B1_gateG,Arm_B2,Arm_B2_cal",
                "--vardictrust-bin",
                str(READONLY_VARDICTRUST_BIN),
                "--drive-archive",
                "restore-only",
                "--confirm-oci-budget-usd",
                "40.00",
                "--dry-run",
            ]
        )
        == 0
    )
    rerun_out = json.loads(capsys.readouterr().out)
    assert rerun_out["command"] == "run-rerun"
    assert rerun_out["drive_archive"] == "restore-only"
    assert rerun_out["gcp_burst"] == "off"
    assert rerun_out["rerun_plan"]["skip_plane0_prep"] is True
    assert rerun_out["rerun_plan"]["drive_archive"] == "restore-only"
    assert rerun_out["rerun_plan"]["projected_usd"] <= 40.0
    assert len(rerun_out["rerun_plan"]["binary_sha256"]) == 64

    # 10. audit-always-free
    assert oci_cli_main(["audit-always-free", "--cache-dir", str(oci_tmp_dir), "--dry-run"]) == 0
    audit_out = json.loads(capsys.readouterr().out)
    assert audit_out["command"] == "audit-always-free"
    assert audit_out["detected_a1_free_cap"] == {"ocpus": 2, "ram_gib": 12}

    # 11. teardown-paid (default always-free-sentinel + zero-footprint)
    assert oci_cli_main(["teardown-paid", "--cache-dir", str(oci_tmp_dir), "--dry-run"]) == 0
    td_default = json.loads(capsys.readouterr().out)
    assert td_default["command"] == "teardown-paid"
    assert td_default["mode"] == "always-free-sentinel"
    assert len(td_default["anti_reclamation_systemd_units"]) >= 2

    assert (
        oci_cli_main(
            ["teardown-paid", "--cache-dir", str(oci_tmp_dir), "--mode", "zero-footprint", "--dry-run"]
        )
        == 0
    )
    td_zf = json.loads(capsys.readouterr().out)
    assert td_zf["mode"] == "zero-footprint"
    assert td_zf["anti_reclamation_systemd_units"] == []

    # 12. smoke-live (--dry-run)
    assert (
        oci_cli_main(
            [
                "smoke-live",
                "--cache-dir",
                str(oci_tmp_dir),
                "--confirm-oci-budget-usd",
                "1.00",
                "--dry-run",
            ]
        )
        == 0
    )
    smoke_out = json.loads(capsys.readouterr().out)
    assert smoke_out["command"] == "smoke-live"
    assert smoke_out["ok"] is True
    assert smoke_out["keep_head"] is True
    assert smoke_out["skip_stage_s2"] is False
    assert smoke_out["gcp_burst"] == "off"
    assert smoke_out["report"]["projected_smoke_usd"] <= 0.25


def test_oci_burst_cli_secret_redaction_preserves_valid_json() -> None:
    dummy_tok = "tok_" + "redaction_unit_check_12345"
    dummy_sec = "sec_" + "redaction_unit_check_67890"
    sample = {
        "command": "status",
        "access_token": dummy_tok,
        "nested": {
            "client_secret": dummy_sec,
            "note": f"access_token={dummy_tok} safe_label",
            "ssh_private_key_path": "/mnt/media_backups/vardictrust-clinical-v2-study-cache/xdg_config/oci/oci_vm_ed25519",
        },
    }
    redacted = redact_payload(sample)
    serialized = json.dumps(redacted)
    assert dummy_tok not in serialized
    assert dummy_sec not in serialized
    assert redacted["access_token"] == "<REDACTED>"
    assert redacted["nested"]["client_secret"] == "<REDACTED>"
    assert redacted["nested"]["ssh_private_key_path"].endswith("oci_vm_ed25519")
    # Valid JSON round-trip
    assert json.loads(serialized)["command"] == "status"


# ---------------------------------------------------------------------------
# 3. reproduce_study.sh: --oci-burst allowlist, budget, mutual exclusion,
#    flag forwarding, strict drain lock bypass, & non-stub worker wiring
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_args",
    [
        # Missing --confirm-oci-budget-usd on phase1 / rerun / smoke-live
        ["--oci-burst=phase1", "--dry-run"],
        ["--oci-burst=rerun", "--engine-tag", "v2.0.0-rc1", "--dry-run"],
        ["--oci-burst=smoke-live", "--dry-run"],
        # Missing --engine-tag on rerun
        ["--oci-burst=rerun", "--confirm-oci-budget-usd", "40.00", "--dry-run"],
        # Budget ceiling & regex violations
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "240.01", "--dry-run"],
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "241", "--dry-run"],
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "0", "--dry-run"],
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "0.00", "--dry-run"],
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "-5", "--dry-run"],
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "40.000", "--dry-run"],
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "40; touch injected_oci_pwn", "--dry-run"],
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "$(id)", "--dry-run"],
        # Injection / invalid --oci-burst mode
        ["--oci-burst=phase1;id", "--confirm-oci-budget-usd", "40.00", "--dry-run"],
        ["--oci-burst=invalid", "--dry-run"],
        # Simultaneous non-off --oci-burst and --gcp-burst
        [
            "--oci-burst=phase1",
            "--confirm-oci-budget-usd",
            "100.00",
            "--gcp-burst=soc",
            "--confirm-gcp-budget-usd",
            "20.00",
            "--dry-run",
        ],
        [
            "--oci-burst=drain",
            "--gcp-burst=pods",
            "--confirm-gcp-budget-usd",
            "20.00",
            "--dry-run",
        ],
    ],
)
def test_reproduce_study_sh_rejects_invalid_oci_burst_and_mutual_exclusion(
    oci_tmp_dir: Path,
    bad_args: list[str],
) -> None:
    res = _run_reproduce([*bad_args, "--cache-dir", str(oci_tmp_dir)])
    assert res.returncode == 2, (
        f"Expected rc=2 for {bad_args}, got rc={res.returncode}\nstdout={res.stdout}\nstderr={res.stderr}"
    )
    assert not (REPO_ROOT / "injected_oci_pwn").exists()


def test_reproduce_study_sh_forwards_all_rerun_flags_and_accepts_restore_only(
    oci_tmp_dir: Path,
) -> None:
    baseline_dir = oci_tmp_dir / "runs" / "v1.3.x-baseline" / "results"
    baseline_dir.mkdir(parents=True, exist_ok=True)
    cand_bin = oci_tmp_dir / "cargo-target" / "release" / "vardictrust"
    cand_bin.parent.mkdir(parents=True, exist_ok=True)
    cand_bin.write_text("#!/usr/bin/env bash\necho 'vardictrust 2.0.0-rc1'\n", encoding="utf-8")
    cand_bin.chmod(0o755)

    res = _run_reproduce(
        [
            "--oci-burst=rerun",
            "--confirm-oci-budget-usd",
            "40.00",
            "--engine-tag",
            "v2.0.0-rc1",
            "--arms",
            "Arm_B1,Arm_B1_gateG,Arm_B2,Arm_B2_cal",
            "--baseline-results-dir",
            str(baseline_dir),
            "--vardictrust-bin",
            str(cand_bin),
            "--drive-archive=restore-only",
            "--rclone-remote",
            "vardictrust_gdrive",
            "--cache-dir",
            str(oci_tmp_dir),
            "--dry-run",
        ]
    )
    assert res.returncode == 0, f"stderr={res.stderr}\nstdout={res.stdout}"
    out = res.stdout
    dry_lines = [ln for ln in out.splitlines() if ln.startswith("[DRY-RUN] ")]
    assert len(dry_lines) == 1, f"Expected single [DRY-RUN] dispatch line in:\n{out}"
    argv = shlex.split(dry_lines[0][len("[DRY-RUN] ") :])
    for pair in (
        ("-m", "lib.oci_burst_cli"),
        ("--manifest", str(MANIFEST_PATH)),
        ("--cache-dir", str(oci_tmp_dir)),
        ("--vardictrust-bin", str(cand_bin)),
        ("--engine-tag", "v2.0.0-rc1"),
        ("--arms", "Arm_B1,Arm_B1_gateG,Arm_B2,Arm_B2_cal"),
        ("--baseline-results-dir", str(baseline_dir)),
        ("--drive-archive", "restore-only"),
        ("--rclone-remote", "vardictrust_gdrive"),
        ("--confirm-oci-budget-usd", "40.00"),
    ):
        idx = argv.index(pair[0])
        assert argv[idx + 1] == pair[1], f"Expected {pair[0]} {pair[1]}, got {argv[idx : idx + 2]}"
    assert "run-rerun" in argv
    assert "--dry-run" in argv
    assert not (oci_tmp_dir / "study_compute.lock").exists()

    # Also verify phase1, drain, teardown-paid, smoke-live dry-run dispatch and restore-only on drive-sync
    for burst_mode, extra, expected_subcmd in (
        ("phase1", ["--confirm-oci-budget-usd", "240.00"], "run-phase1"),
        ("drain", [], "drain-loop"),
        ("teardown-paid", [], "teardown-paid"),
        ("smoke-live", ["--confirm-oci-budget-usd", "1.00"], "smoke-live"),
    ):
        r = _run_reproduce([f"--oci-burst={burst_mode}", *extra, "--cache-dir", str(oci_tmp_dir), "--dry-run"])
        assert r.returncode == 0, f"mode={burst_mode} stderr={r.stderr}\nstdout={r.stdout}"
        assert f"-m lib.oci_burst_cli {expected_subcmd}" in r.stdout

    r_sync_ro = _run_reproduce(
        ["--stage", "drive-sync", "--drive-archive=restore-only", "--cache-dir", str(oci_tmp_dir)]
    )
    assert r_sync_ro.returncode == 0
    assert "skip" in r_sync_ro.stdout.lower()


def test_reproduce_study_sh_oci_drain_strict_lock_bypass_predicate(oci_tmp_dir: Path) -> None:
    lock_file = oci_tmp_dir / "study_compute.lock"
    with open(lock_file, "a+", encoding="utf-8") as lfh:
        fcntl.flock(lfh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            # 1. Standalone --oci-burst=drain (NO --stage/--bootstrap/--verify/--pods) MUST bypass lock!
            drain_ok = _run_reproduce(["--oci-burst=drain", "--cache-dir", str(oci_tmp_dir)])
            assert drain_ok.returncode == 0, (
                f"Standalone --oci-burst=drain must bypass study_compute.lock!\n"
                f"rc={drain_ok.returncode}\nstdout={drain_ok.stdout}\nstderr={drain_ok.stderr}"
            )
            assert '"command": "drain-loop"' in drain_ok.stdout

            # 2. Combining --oci-burst=drain with ANY of --stage, --bootstrap, --verify, --pods, --pod
            #    MUST acquire study_compute.lock and fail fast on contention (rc=3)!
            for blocked_args in (
                ["--oci-burst=drain", "--stage", "pilot-pods"],
                ["--oci-burst=drain", "--bootstrap"],
                ["--oci-burst=drain", "--verify"],
                ["--oci-burst=drain", "--pods", "P1"],
                ["--oci-burst=drain", "--pod", "P1"],
                ["--oci-burst=teardown-paid"],
            ):
                blocked = _run_reproduce([*blocked_args, "--cache-dir", str(oci_tmp_dir)])
                assert blocked.returncode == 3, (
                    f"Expected flock contention rc=3 for {blocked_args}, got rc={blocked.returncode}\n"
                    f"stdout={blocked.stdout}\nstderr={blocked.stderr}"
                )
                assert "study_compute.lock" in blocked.stderr
        finally:
            fcntl.flock(lfh.fileno(), fcntl.LOCK_UN)


def test_reproduce_study_sh_wires_non_stub_oci_colocated_orchestrator(oci_tmp_dir: Path) -> None:
    for args, expected_subcmd in (
        (["--stage", "compute-pod", "--pod", "P1", "--dry-run"], "compute-pod"),
        (["--stage", "harvest-goldens", "--pod", "P1", "--dry-run"], "harvest-goldens"),
        (["--stage", "aggregate", "--dry-run"], "global-plane2a"),
    ):
        res = _run_reproduce([*args, "--cache-dir", str(oci_tmp_dir)])
        assert res.returncode == 0, f"args={args} stderr={res.stderr}\nstdout={res.stdout}"
        assert f"-m lib.oci_colocated_orchestrator {expected_subcmd}" in res.stdout, (
            f"Expected -m lib.oci_colocated_orchestrator {expected_subcmd} for {args}, got:\n{res.stdout}"
        )
        assert "--lock-held" in res.stdout


def test_oci_burst_cli_drain_x86_head_role_and_continuous_drain_dry_run(
    oci_tmp_dir: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    rc_x86 = oci_cli_main(
        ["bootstrap-a1", "--head-role", "drain_x86", "--cache-dir", str(oci_tmp_dir), "--dry-run"]
    )
    assert rc_x86 == 0
    x86_out = json.loads(capsys.readouterr().out)
    assert x86_out["head_role"] == "drain_x86"
    assert x86_out["shape"] == "VM.Standard.E5.Flex"
    assert x86_out["ocpus"] == 1
    assert x86_out["memory_gbs"] == 4
    assert x86_out["hourly_usd"] == pytest.approx(0.038)
    assert x86_out["runtime_max_sec"] == 7 * 86400
    assert x86_out["fallback_used"] is True

    rc_cont = oci_cli_main(
        [
            "drain-loop",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
            "--continuous",
            "--max-cycles",
            "1",
            "--oauth-poll-sec",
            "5",
            "--quota-cooldown-sec",
            "60",
            "--dry-run",
        ]
    )
    assert rc_cont == 0
    cont_out = json.loads(capsys.readouterr().out)
    assert cont_out["command"] == "drain-loop"
    assert cont_out["continuous"] is True
    assert cont_out["ok"] is True
    assert cont_out["daemon_report"]["state"] == "COMPLETED"

