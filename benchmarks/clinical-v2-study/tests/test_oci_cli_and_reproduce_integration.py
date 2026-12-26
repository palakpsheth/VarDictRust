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
   - Strict `--confirm-oci-budget-usd <= 287.00` enforcement (rc=2 on violation),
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
    ["287.01", "288", "300.00", "0", "0.00", "-1", "40.000", "40;id", "NaN", "inf"],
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
    assert status_out["max_budget_usd"] == pytest.approx(287.0)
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
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "287.01", "--dry-run"],
        ["--oci-burst=phase1", "--confirm-oci-budget-usd", "288", "--dry-run"],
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
        ("phase1", ["--confirm-oci-budget-usd", "287.00"], "run-phase1"),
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


# ---------------------------------------------------------------------------
# 4. Task P6: teardown-paid exit 1, audit-always-free exit 1 + a1_uptime_hours,
#    drain-loop --auth instance_principal + real CRAM 3.1 @SQ M5, and live
#    Phase-2 run-rerun 8x 16c/128GB restore-only + rc2 <$185 headroom gate
# ---------------------------------------------------------------------------

COLO829_S3_BAM = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
    / "Colo829-18_S3-sort.bam"
)
HG19_FASTA = REPO_ROOT / "VarDictJava" / "testdata" / "fastas" / "hg19.fa"
SAMTOOLS_BIN = Path(DEFAULT_CACHE_DIR) / "conda-cli" / "bin" / "samtools"


def _write_test_infra_manifest(cache_dir: Path) -> Path:
    oci_dir = cache_dir / "xdg_config" / "oci"
    oci_dir.mkdir(parents=True, exist_ok=True)
    ssh_priv = oci_dir / "oci_vm_ed25519"
    ssh_pub = oci_dir / "oci_vm_ed25519.pub"
    ssh_priv.write_text("DUMMY_KEY_FILE_FOR_PATH_ONLY\n", encoding="utf-8")
    ssh_pub.write_text("ssh-ed25519 AAAAC3NzaC1lZDI1NTE5AAAAIDUMMYTESTKEY p6@test\n", encoding="utf-8")
    ssh_priv.chmod(0o600)
    ssh_pub.chmod(0o644)
    mf_path = oci_dir / "infra_manifest.json"
    mf_path.write_text(
        json.dumps(
            {
                "tenancy_name": "p6testtenancy",
                "tenancy_ocid": "ocid1.tenancy.oc1..p6testtenancy01",
                "user_ocid": "ocid1.user.oc1..p6testuser01",
                "region": "us-phoenix-1",
                "availability_domains": ["JkfB:PHX-AD-1", "JkfB:PHX-AD-2", "JkfB:PHX-AD-3"],
                "compartment_ocid": "ocid1.compartment.oc1..p6testcomp01",
                "vcn_ocid": "ocid1.vcn.oc1.phx.p6testvcn01",
                "public_subnet_ocid": "ocid1.subnet.oc1.phx.p6testsubnet01",
                "budget": {"budget_ocid": "ocid1.budget.oc1.phx.p6testbudget01", "amount_usd": 200.0},
                "ssh_private_key_path": str(ssh_priv),
                "ssh_public_key_path": str(ssh_pub),
            }
        ),
        encoding="utf-8",
    )
    mf_path.chmod(0o600)
    return mf_path


def _build_real_colo829_cram31_slice(out_dir: Path) -> tuple[Path, Path, Path, str]:
    """
    Real-data provenance:
    - VarDictJava/src/test/resources/com/astrazeneca/vardict/integrationtests/Colo829-18_S3-sort.bam
      reheadered onto VarDictJava/testdata/fastas/hg19.fa chr1 -> real CRAM 3.1 + .crai + @SQ M5.
    """
    assert COLO829_S3_BAM.is_file(), f"Missing git-tracked Colo829 BAM: {COLO829_S3_BAM}"
    assert HG19_FASTA.is_file(), f"Missing git-tracked hg19 FASTA: {HG19_FASTA}"
    st_bin = str(SAMTOOLS_BIN if SAMTOOLS_BIN.is_file() else (shutil.which("samtools") or "samtools"))
    out_dir.mkdir(parents=True, exist_ok=True)
    ref_fa = out_dir / "hg19_chr1.fa"
    with open(ref_fa, "wb") as fh:
        subprocess.check_call([st_bin, "faidx", str(HG19_FASTA), "chr1"], stdout=fh)
    subprocess.check_call([st_bin, "faidx", str(ref_fa)])
    dict_txt = subprocess.check_output([st_bin, "dict", str(ref_fa)], text=True)
    ref_fa.with_suffix(".dict").write_text(dict_txt, encoding="utf-8")

    m5_chr1 = ""
    chr1_len = 0
    hdr_lines: list[str] = []
    for line in dict_txt.splitlines():
        if line.startswith("@HD"):
            hdr_lines.append("@HD\tVN:1.6\tSO:coordinate")
        elif line.startswith("@SQ"):
            hdr_lines.append(line)
            kv = dict(tok.split(":", 1) for tok in line.split("\t")[1:] if ":" in tok)
            if kv.get("SN") == "chr1":
                m5_chr1 = kv["M5"].lower()
                chr1_len = int(kv["LN"])
    assert len(m5_chr1) == 32 and chr1_len > 0
    hdr_lines.append("@RG\tID:Colo829-18_S3\tSM:Colo829-18_S3\tPL:ILLUMINA")

    raw_reads = subprocess.check_output([st_bin, "view", str(COLO829_S3_BAM), "chr1"], text=True).splitlines()
    kept: list[str] = []
    for rline in raw_reads:
        cols = rline.split("\t")
        if len(cols) < 10 or cols[2] != "chr1":
            continue
        if int(cols[3]) + len(cols[9]) > chr1_len:
            continue
        rnext, pnext = cols[6], int(cols[7])
        if rnext not in ("=", "*", "chr1"):
            continue
        if rnext in ("=", "chr1") and pnext > chr1_len:
            continue
        kept.append(rline)
    assert len(kept) >= 50

    sam_path = out_dir / "Colo829-18_S3.chr1.sam"
    sam_path.write_text("\n".join(hdr_lines + kept) + "\n", encoding="utf-8")
    cram_path = out_dir / "Colo829-18_S3.chr1.cram"
    crai_path = out_dir / "Colo829-18_S3.chr1.cram.crai"
    subprocess.check_call(
        [
            st_bin,
            "sort",
            "-O",
            "cram,version=3.1",
            "--reference",
            str(ref_fa),
            "--write-index",
            "-o",
            f"{cram_path}##idx##{crai_path}",
            str(sam_path),
        ]
    )
    sam_path.unlink(missing_ok=True)
    return cram_path, crai_path, ref_fa, m5_chr1


def test_teardown_paid_exits_1_on_error_and_passes_cache_dir_scan_tenancy_root(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from lib.oci_lifecycle_guard import TeardownReport

    _write_test_infra_manifest(oci_tmp_dir)
    captured_kwargs: list[dict[str, object]] = []

    def _fake_teardown_fail(runner, **kwargs):
        captured_kwargs.append(dict(kwargs))
        return TeardownReport(
            mode=str(kwargs["mode"]),
            terminated_vm_ocids=("ocid1.instance.oc1.phx.paid01",),
            kept_a1_vm_ocids=(),
            resized_a1_vm_ocids=(),
            deleted_volume_ocids=(),
            deleted_boot_volume_ocids=(),
            deleted_backup_ocids=(),
            deleted_public_ip_ocids=(),
            refused_undrained_volume_ocids=("ocid1.volume.oc1.phx.undrained01",),
            enumerated_ads=tuple(kwargs["availability_domains"]),
            dry_run=bool(kwargs["dry_run"]),
            ok=False,
            warnings=("Refused to delete undrained block volume ocid1.volume.oc1.phx.undrained01",),
        )

    monkeypatch.setattr("lib.oci_lifecycle_guard.run_day27_paid_teardown", _fake_teardown_fail)
    rc_fail = oci_cli_main(["teardown-paid", "--cache-dir", str(oci_tmp_dir)])
    assert rc_fail == 1
    fail_out = json.loads(capsys.readouterr().out)
    assert fail_out["command"] == "teardown-paid"
    assert fail_out["ok"] is False
    assert len(captured_kwargs) == 1
    assert Path(str(captured_kwargs[0]["cache_dir"])) == oci_tmp_dir
    assert captured_kwargs[0]["scan_tenancy_root"] is True
    assert captured_kwargs[0]["tenancy_ocid"] == "ocid1.tenancy.oc1..p6testtenancy01"

    def _fake_teardown_ok(runner, **kwargs):
        return TeardownReport(
            mode=str(kwargs["mode"]),
            terminated_vm_ocids=(),
            kept_a1_vm_ocids=(),
            resized_a1_vm_ocids=(),
            deleted_volume_ocids=(),
            deleted_boot_volume_ocids=(),
            deleted_backup_ocids=(),
            deleted_public_ip_ocids=(),
            refused_undrained_volume_ocids=(),
            enumerated_ads=tuple(kwargs["availability_domains"]),
            dry_run=bool(kwargs["dry_run"]),
            ok=True,
            warnings=(),
        )

    monkeypatch.setattr("lib.oci_lifecycle_guard.run_day27_paid_teardown", _fake_teardown_ok)
    rc_ok = oci_cli_main(["teardown-paid", "--cache-dir", str(oci_tmp_dir)])
    assert rc_ok == 0
    ok_out = json.loads(capsys.readouterr().out)
    assert ok_out["ok"] is True


def test_audit_always_free_exits_1_on_non_compliant_and_passes_a1_uptime_hours(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from datetime import datetime, timedelta, timezone

    _write_test_infra_manifest(oci_tmp_dir)

    # 1. Non-compliant paid VM present -> MUST exit 1
    def _inv_paid_vm(runner, **kwargs):
        return {
            "instances": [
                {
                    "id": "ocid1.instance.oc1.phx.paid_stray",
                    "shape": "VM.Standard.E5.Flex",
                    "lifecycle-state": "RUNNING",
                    "shape-config": {"ocpus": 16, "memory-in-gbs": 128},
                }
            ],
            "volumes": [],
            "boot_volumes": [],
            "backups": [],
            "boot_volume_backups": [],
            "public_ips": [],
            "object_storage_bytes": 0,
        }

    monkeypatch.setattr("lib.oci_lifecycle_guard.collect_live_tenancy_inventory", _inv_paid_vm)
    rc_noncomp = oci_cli_main(["audit-always-free", "--cache-dir", str(oci_tmp_dir)])
    assert rc_noncomp == 1
    noncomp_out = json.loads(capsys.readouterr().out)
    assert noncomp_out["ok"] is False
    assert noncomp_out["compliance"]["compliant"] is False

    # 2. 4/24 A1.Flex running >= 48h -> derives a1_uptime_hours and passes it to detect_live_a1_always_free_cap
    created_60h_ago = (datetime.now(timezone.utc) - timedelta(hours=60)).strftime("%Y-%m-%dT%H:%M:%SZ")

    def _inv_a1_4_24(runner, **kwargs):
        return {
            "instances": [
                {
                    "id": "ocid1.instance.oc1.phx.a1head",
                    "shape": "VM.Standard.A1.Flex",
                    "lifecycle-state": "RUNNING",
                    "time-created": created_60h_ago,
                    "shape-config": {"ocpus": 4, "memory-in-gbs": 24},
                }
            ],
            "volumes": [],
            "boot_volumes": [
                {"id": "ocid1.bv.oc1.phx.a1boot", "lifecycle-state": "AVAILABLE", "size-in-gbs": 150, "vpus-per-gb": 10}
            ],
            "backups": [],
            "boot_volume_backups": [],
            "public_ips": [],
            "object_storage_bytes": 0,
        }

    seen_uptime_hours: list[float] = []

    def _cap_probe_reject(runner, tenancy_ocid, **kwargs):
        assert "a1_uptime_hours" in kwargs
        seen_uptime_hours.append(float(kwargs["a1_uptime_hours"]))
        return (2, 12)

    monkeypatch.setattr("lib.oci_lifecycle_guard.collect_live_tenancy_inventory", _inv_a1_4_24)
    monkeypatch.setattr("lib.oci_lifecycle_guard.detect_live_a1_always_free_cap", _cap_probe_reject)
    rc_resize_needed = oci_cli_main(["audit-always-free", "--cache-dir", str(oci_tmp_dir)])
    assert rc_resize_needed == 1
    resize_out = json.loads(capsys.readouterr().out)
    assert resize_out["ok"] is False
    assert seen_uptime_hours and seen_uptime_hours[-1] >= 59.0

    # 3. Same 4/24 A1.Flex when Usage API certifies (4, 24) -> exits 0
    monkeypatch.setattr(
        "lib.oci_lifecycle_guard.detect_live_a1_always_free_cap",
        lambda runner, tenancy_ocid, **kwargs: (seen_uptime_hours.append(float(kwargs["a1_uptime_hours"])) or (4, 24)),
    )
    rc_certified = oci_cli_main(["audit-always-free", "--cache-dir", str(oci_tmp_dir)])
    assert rc_certified == 0
    cert_out = json.loads(capsys.readouterr().out)
    assert cert_out["ok"] is True
    assert cert_out["detected_a1_free_cap"] == {"ocpus": 4, "ram_gib": 24}

    # 4. Explicit --a1-uptime-hours override forwarded cleanly to detect_live_a1_always_free_cap
    rc_explicit = oci_cli_main(
        ["audit-always-free", "--cache-dir", str(oci_tmp_dir), "--a1-uptime-hours", "12.5"]
    )
    assert rc_explicit == 0
    exp_out = json.loads(capsys.readouterr().out)
    assert exp_out["a1_uptime_hours"] == pytest.approx(12.5)
    assert seen_uptime_hours[-1] == pytest.approx(12.5)


def test_drain_loop_instance_principal_imds_live_and_real_cram31_sq_m5(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from lib.cohort_stager import validate_sq_m5_preflight
    from lib.oci_always_free_drain import DrainCycleReport, build_drain_rclone_args

    # 1. Real CRAM 3.1 @SQ M5 verification (git-tracked Colo829-18_S3-sort.bam -> hg19 chr1 CRAM 3.1)
    cram_p, crai_p, ref_fa, m5_chr1 = _build_real_colo829_cram31_slice(oci_tmp_dir / "real_cram_slice")
    assert cram_p.is_file() and cram_p.stat().st_size > 1000
    assert crai_p.is_file() and crai_p.stat().st_size > 0
    validate_sq_m5_preflight(cram_p, {"chr1": m5_chr1}, env={"REF_PATH": str(ref_fa.parent)})
    with pytest.raises((ValueError, RuntimeError)):
        validate_sq_m5_preflight(cram_p, {"chr1": "0" * 32}, env={"REF_PATH": str(ref_fa.parent)})

    # 2. A1.Flex Head VM has NO infra_manifest.json: drain-loop --auth instance_principal MUST run live via IMDSv2!
    assert not (oci_tmp_dir / "xdg_config" / "oci" / "infra_manifest.json").exists()
    monkeypatch.setattr(
        "lib.oci_always_free_drain.discover_imds_instance_metadata",
        lambda **kw: {
            "instance_ocid": "ocid1.instance.oc1.phx.a1head01",
            "compartment_ocid": "ocid1.compartment.oc1..imdscomp01",
            "availability_domain": "JkfB:PHX-AD-3",
            "region": "us-phoenix-1",
        },
    )
    fake_vol_meta = {
        "ocid1.volume.oc1.phx.staging01": {
            "volume_ocid": "ocid1.volume.oc1.phx.staging01",
            "attachment_ocid": "ocid1.volumeattachment.oc1.phx.att01",
            "device": "/dev/oracleoci/oraclevdb",
            "worker_id": "w03_p5",
            "pods": ["P5a", "P5b"],
            "vpus_per_gb": 0,
            "size_in_gbs": 850,
            "availability_domain": "JkfB:PHX-AD-3",
        }
    }

    def _fake_discover_vols(oci_runner, *, compartment_ocid, instance_ocid, availability_domain=None):
        assert oci_runner.dry_run is False, "drain-loop --auth instance_principal must NOT force dry_run=True!"
        assert oci_runner.auth == "instance_principal"
        cmd = oci_runner.build_command(["bv", "volume", "list"])
        assert "--auth" in cmd and "instance_principal" in cmd
        assert "--config-file" not in cmd
        assert compartment_ocid == "ocid1.compartment.oc1..imdscomp01"
        assert instance_ocid == "ocid1.instance.oc1.phx.a1head01"
        assert availability_domain == "JkfB:PHX-AD-3"
        return (
            {"P5a": "ocid1.volume.oc1.phx.staging01", "P5b": "ocid1.volume.oc1.phx.staging01"},
            fake_vol_meta,
        )

    drain_calls: list[dict[str, object]] = []

    def _fake_drain_cycle(**kwargs):
        drain_calls.append(dict(kwargs))
        return DrainCycleReport(
            purged_partials=(),
            refseq_result={"ok": True},
            pod_results={"P5a": {"tier1": {"ok": True}}, "P5b": {"tier1": {"ok": True}}},
            verified_pods=("P5a", "P5b"),
            unverified_pods={},
            deleted_volume_ocids=("ocid1.volume.oc1.phx.staging01",),
            skipped_protected_volumes=(),
            remaining_oci_daily_bytes=600 * (1024**3),
            root_free_bytes=100 * (1024**3),
            token_age_sec=120.0,
            rclone_transfer_flags=tuple(build_drain_rclone_args()),
            dry_run=False,
            ok=True,
            warnings=(),
        )

    monkeypatch.setattr("lib.oci_always_free_drain.discover_attached_staging_volumes", _fake_discover_vols)
    monkeypatch.setattr("lib.oci_always_free_drain.run_priority_drive_drain_cycle", _fake_drain_cycle)

    rc = oci_cli_main(
        [
            "drain-loop",
            "--auth",
            "instance_principal",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
        ]
    )
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["command"] == "drain-loop"
    assert out["ok"] is True
    assert out["dry_run"] is False
    assert out["auth"] == "instance_principal"
    assert out["compartment_ocid"] == "ocid1.compartment.oc1..imdscomp01"
    assert out["head_instance_ocid"] == "ocid1.instance.oc1.phx.a1head01"
    assert out["drained_volumes"] == ["ocid1.volume.oc1.phx.staging01"]
    assert len(drain_calls) == 1
    assert drain_calls[0]["dry_run"] is False
    assert drain_calls[0]["compartment_ocid"] == "ocid1.compartment.oc1..imdscomp01"
    assert drain_calls[0]["head_instance_ocid"] == "ocid1.instance.oc1.phx.a1head01"
    assert "ocid1.volume.oc1.phx.staging01" in drain_calls[0]["volume_attachments"]

    # 3. IMDSv2 unreachable without infra_manifest.json fails closed (rc=1)
    monkeypatch.setattr(
        "lib.oci_always_free_drain.discover_imds_instance_metadata",
        lambda **kw: (_ for _ in ()).throw(RuntimeError("IMDSv2 unreachable")),
    )
    rc_imds_fail = oci_cli_main(
        [
            "drain-loop",
            "--auth",
            "instance_principal",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
        ]
    )
    assert rc_imds_fail == 1
    assert "imds" in capsys.readouterr().err.lower()

    # 4. reproduce_study.sh --oci-burst=drain forwards --auth instance_principal when VARDICTRUST_CLOUD_BURST=1
    r_cloud = _run_reproduce(
        ["--oci-burst=drain", "--cache-dir", str(oci_tmp_dir), "--dry-run"],
        extra_env={"VARDICTRUST_CLOUD_BURST": "1"},
    )
    assert r_cloud.returncode == 0
    assert "--auth instance_principal" in r_cloud.stdout


def test_live_run_rerun_8x16c_restore_only_rc2_headroom_gate_and_reproduce_sh_compat(
    oci_tmp_dir: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    from lib.oci_control_plane import OciSpendLedger

    assert READONLY_VARDICTRUST_BIN.is_file()
    _write_test_infra_manifest(oci_tmp_dir)

    # Seed frozen baseline Arm_A and Arm_SoC summaries under runs/v1.3.x-baseline/results/
    base_res = oci_tmp_dir / "runs" / "v1.3.x-baseline" / "results" / "C01"
    base_res.mkdir(parents=True, exist_ok=True)
    (base_res / "Arm_A_C01.summary.tsv").write_text("arm\ttp\tfp\tfn\nArm_A\t10\t0\t0\n", encoding="utf-8")
    (base_res / "Arm_SoC_C01.summary.tsv").write_text("arm\ttp\tfp\tfn\nArm_SoC\t9\t1\t1\n", encoding="utf-8")

    # Seed post-Wave-1 spend ledger at $140.00 (< $185.00 headroom gate and < $215.00 spawn cutoff)
    ledger_path = oci_tmp_dir / "logs" / "oci_spend_ledger.jsonl"
    OciSpendLedger(ledger_path, max_budget_usd=240.0).anchor_oci_usage_spend(140.0, note="post-wave1")

    launched_specs: list[object] = []
    launched_kwargs: list[dict[str, object]] = []

    def _fake_launch_worker(spec, **kwargs):
        launched_specs.append(spec)
        launched_kwargs.append(dict(kwargs))
        return {
            "worker_id": spec.worker_id,
            "wave": spec.wave,
            "pods": list(spec.pods),
            "instance_ocid": f"ocid1.instance.oc1.phx.{spec.worker_id}",
            "volume_ocid": f"ocid1.volume.oc1.phx.{spec.worker_id}",
            "availability_domain": spec.preferred_ad,
            "shape": "VM.Standard.E5.Flex",
            "ocpus": spec.target_ocpus,
            "memory_gbs": spec.preferred_ram_gbs,
            "preemptible": True,
            "state": "RUNNING",
        }

    monkeypatch.setattr(
        "lib.oci_phase1_runner.assert_only_head_is_on_demand",
        lambda runner, comp_id: {"ok": True, "checked": 1, "preemptible_workers": 0, "head_on_demand": 0},
    )
    monkeypatch.setattr(
        "lib.oci_phase1_runner.ensure_local_gate_g_and_seed_drive_bootstrap",
        lambda *a, **kw: {"gate_g_ok": True, "bootstrap_archive_remote": "vardictrust_gdrive:clinical-v2-study/_oci_bootstrap/binaries_and_gate_g.tar.zst"},
    )
    monkeypatch.setattr("lib.oci_phase1_runner.launch_preemptible_phase1_worker", _fake_launch_worker)
    monkeypatch.setattr("lib.oci_burst_cli.time.sleep", lambda _s: None)

    # 1. Live v2.0.0-rc1 dispatch without --dry-run (exact reproduce_study.sh --oci-burst=rerun gate)
    rc_rc1 = oci_cli_main(
        [
            "run-rerun",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
            "--engine-tag",
            "v2.0.0-rc1",
            "--vardictrust-bin",
            str(READONLY_VARDICTRUST_BIN),
            "--confirm-oci-budget-usd",
            "240.00",
        ]
    )
    assert rc_rc1 == 0
    rc1_out = json.loads(capsys.readouterr().out)
    assert rc1_out["command"] == "run-rerun"
    assert rc1_out["ok"] is True
    assert rc1_out["dry_run"] is False
    assert rc1_out["drive_archive"] == "restore-only"
    assert rc1_out["rerun_plan"]["skip_plane0_prep"] is True
    assert rc1_out["live_rerun"]["launched_count"] == 8
    assert rc1_out["live_rerun"]["preemptible_only"] is True
    assert len(launched_specs) == 8
    covered_pods: list[str] = []
    for sp, kw in zip(launched_specs, launched_kwargs):
        assert sp.wave == 2
        assert sp.target_ocpus == 16
        assert sp.preferred_ram_gbs == 128
        assert sp.restore_only is True
        assert sp.skip_bulk_cram_drain is True
        assert sp.unseen_soc is False
        assert sp.arms_filter == "Arm_B1,Arm_B1_gateG,Arm_B2,Arm_B2_cal"
        assert kw["preemptible_only"] is True
        assert kw["engine_tag"] == "v2.0.0-rc1"
        covered_pods.extend(sp.pods)
    assert set(covered_pods) == set(ALL_PHASE1_PODS)
    # Frozen Arm_A & Arm_SoC summaries seeded into v2.0.0-rc1 results
    assert (oci_tmp_dir / "runs" / "v2.0.0-rc1" / "results" / "C01" / "Arm_A_C01.summary.tsv").exists()
    assert (oci_tmp_dir / "runs" / "v2.0.0-rc1" / "results" / "C01" / "Arm_SoC_C01.summary.tsv").exists()
    assert (oci_tmp_dir / "logs" / "oci_phase2_rerun_v2.0.0-rc1_state.json").is_file()

    # 2. --execute combined with --dry-run is rejected (rc=2)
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
                "--confirm-oci-budget-usd",
                "240.00",
                "--execute",
                "--dry-run",
            ]
        )
        == 2
    )
    capsys.readouterr()

    # 3. rc2 headroom gate: post-rc1 spend $185.00 (>= $185.00) MUST block v2.0.0-rc2 (0 workers launched, rc=1)
    launched_specs.clear()
    launched_kwargs.clear()
    OciSpendLedger(ledger_path, max_budget_usd=240.0).anchor_oci_usage_spend(185.0, note="post-rc1-at-cap")
    rc_rc2_blocked = oci_cli_main(
        [
            "run-rerun",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
            "--engine-tag",
            "v2.0.0-rc2",
            "--vardictrust-bin",
            str(READONLY_VARDICTRUST_BIN),
            "--confirm-oci-budget-usd",
            "240.00",
            "--execute",
        ]
    )
    assert rc_rc2_blocked == 1
    rc2_blk_out = json.loads(capsys.readouterr().out)
    assert rc2_blk_out["ok"] is False
    assert rc2_blk_out["blocked_reason"] == "rc2_headroom_gate_exceeded"
    assert rc2_blk_out["rc2_headroom_gate"]["applies"] is True
    assert rc2_blk_out["rc2_headroom_gate"]["allowed"] is False
    assert rc2_blk_out["live_rerun"] is None
    assert len(launched_specs) == 0

    # 4. rc2 headroom gate: post-rc1 spend $170.00 (< $185.00) allows v2.0.0-rc2 with --execute alias
    ledger_path.unlink()
    OciSpendLedger(ledger_path, max_budget_usd=240.0).anchor_oci_usage_spend(170.0, note="post-rc1-under-185")
    rc_rc2_ok = oci_cli_main(
        [
            "run-rerun",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
            "--engine-tag",
            "v2.0.0-rc2",
            "--vardictrust-bin",
            str(READONLY_VARDICTRUST_BIN),
            "--confirm-oci-budget-usd",
            "240.00",
            "--execute",
        ]
    )
    assert rc_rc2_ok == 0
    rc2_ok_out = json.loads(capsys.readouterr().out)
    assert rc2_ok_out["ok"] is True
    assert rc2_ok_out["rc2_headroom_gate"]["applies"] is True
    assert rc2_ok_out["rc2_headroom_gate"]["allowed"] is True
    assert rc2_ok_out["live_rerun"]["launched_count"] == 8
    assert len(launched_specs) == 8

    # 5. Emergency halt flag blocks live run-rerun before launching any workers (rc=1)
    launched_specs.clear()
    halt_flag = oci_tmp_dir / "logs" / "oci_emergency_halt.flag"
    halt_flag.write_text('{"halted": true}\n', encoding="utf-8")
    rc_halted = oci_cli_main(
        [
            "run-rerun",
            "--manifest",
            str(MANIFEST_PATH),
            "--cache-dir",
            str(oci_tmp_dir),
            "--engine-tag",
            "v2.0.0-rc2",
            "--vardictrust-bin",
            str(READONLY_VARDICTRUST_BIN),
            "--confirm-oci-budget-usd",
            "240.00",
        ]
    )
    assert rc_halted == 1
    halted_out = json.loads(capsys.readouterr().out)
    assert halted_out["ok"] is False
    assert halted_out["blocked_reason"] == "emergency_halt_flag_active"
    assert len(launched_specs) == 0
    halt_flag.unlink()

    # 6. reproduce_study.sh --oci-burst=rerun without explicit --drive-archive still forwards --drive-archive restore-only
    r_sh = _run_reproduce(
        [
            "--oci-burst=rerun",
            "--engine-tag",
            "v2.0.0-rc1",
            "--confirm-oci-budget-usd",
            "240.00",
            "--cache-dir",
            str(oci_tmp_dir),
            "--dry-run",
        ]
    )
    assert r_sh.returncode == 0, f"stderr={r_sh.stderr}\nstdout={r_sh.stdout}"
    dry_lines = [ln for ln in r_sh.stdout.splitlines() if ln.startswith("[DRY-RUN] ")]
    assert len(dry_lines) == 1
    sh_argv = shlex.split(dry_lines[0][len("[DRY-RUN] ") :])
    da_idx = sh_argv.index("--drive-archive")
    assert sh_argv[da_idx + 1] == "restore-only"
    assert "--execute" not in sh_argv


