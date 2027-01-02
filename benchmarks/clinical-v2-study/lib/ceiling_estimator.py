"""
Bounded DuckDB + strict Leave-One-Subject/Family-Out (LOSO) theoretical ceiling estimator:
- `open_bounded_duckdb(cache_dir, worker_id="main", mem_mb=512, threads=2)`:
  Enforces strict DuckDB resource pragmas (`SET memory_limit='512MB'`, `SET threads=2`,
  per-worker `SET temp_directory='$CACHE/tmp/duckdb/{worker_id}'`,
  `SET max_temp_directory_size='8GB'`) inside `/mnt/media_backups/`.
- `estimate_theoretical_ceilings(...) -> CeilingReport`:
  * Strict LOSO raising `ValueError` if any train/test fold shares `donor_group_id` or
    non-empty `family_group_id` (locking e.g. `GIAB_AJ_TRIO` `{HG002, HG003, HG004}` together).
  * Compares Option 2A (pure threshold re-parameterization on core VarDict features) vs
    Option 2C (regularized additive log-odds model combining core features + Tier D1
    fragmentomics & orientation bias).
  * Validates Gate E additive log-odds equivalence (`<= 1e-4`) between fitted sklearn
    probabilities/logits and unfolded raw-feature additive log-odds sums portable to Rust.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
import math
from pathlib import Path
import re
from typing import Any, Mapping, Sequence

import duckdb
import numpy as np
import pyarrow as pa
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.preprocessing import StandardScaler

from lib._conveyor import DEFAULT_CACHE_DIR, validate_media_backups_path

DEFAULT_DUCKDB_MEM_MB = 512
DEFAULT_DUCKDB_THREADS = 2
DEFAULT_DUCKDB_MAX_TEMP_GB = 8
GATE_E_MAX_ABS_TOL = 1e-4

DEFAULT_BASE_FEATURES: tuple[str, ...] = (
    "af",
    "vd",
    "dp",
    "qual",
    "mean_mapq_alt",
    "mean_nm_alt",
    "strand_balance",
)
DEFAULT_AUX_FEATURES: tuple[str, ...] = (
    "ufec",
    "fmed_delta",
    "orientation_asym",
)

_WORKER_ID_RE = re.compile(r"^[A-Za-z0-9._-]+$")


@dataclass(frozen=True)
class GateEResult:
    """Gate E additive log-odds numerical equivalence receipt (tolerance <= 1e-4)."""

    passed: bool
    tolerance: float
    max_abs_logit_diff: float
    max_abs_prob_diff: float
    n_evaluated: int
    component_names: list[str]
    fold_max_logit_diffs: list[float] = field(default_factory=list)
    fold_max_prob_diffs: list[float] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class OptionCeilingMetrics:
    """Out-of-fold LOSO analytical performance summary for Option 2A or Option 2C."""

    option_name: str
    precision: float
    recall: float
    f1: float
    auroc: float
    auprc: float
    fp_per_mb: float
    tp: int
    fp: int
    fn: int
    tn: int
    per_fold: list[dict[str, Any]] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class CeilingReport:
    """Full LOSO theoretical ceiling comparison report (Option 2A vs Option 2C + Gate E)."""

    n_records: int
    n_folds: int
    fold_groups: list[str]
    duckdb_settings: dict[str, Any]
    option_2a: OptionCeilingMetrics
    option_2c: OptionCeilingMetrics
    delta_f1_2c_minus_2a: float
    delta_recall_2c_minus_2a: float
    delta_fp_per_mb_2c_minus_2a: float
    recommended_option: str
    gate_e: GateEResult
    leakage_verified: bool
    report_path: Path | None = None

    def to_dict(self) -> dict[str, Any]:
        d = {
            "n_records": self.n_records,
            "n_folds": self.n_folds,
            "fold_groups": list(self.fold_groups),
            "duckdb_settings": dict(self.duckdb_settings),
            "option_2a": self.option_2a.to_dict(),
            "option_2c": self.option_2c.to_dict(),
            "delta_f1_2c_minus_2a": self.delta_f1_2c_minus_2a,
            "delta_recall_2c_minus_2a": self.delta_recall_2c_minus_2a,
            "delta_fp_per_mb_2c_minus_2a": self.delta_fp_per_mb_2c_minus_2a,
            "recommended_option": self.recommended_option,
            "gate_e": self.gate_e.to_dict(),
            "leakage_verified": self.leakage_verified,
            "report_path": str(self.report_path) if self.report_path is not None else None,
        }
        return d


def _sql_quote(value: str) -> str:
    return "'" + value.replace("'", "''") + "'"


def open_bounded_duckdb(
    cache_dir: Path | str,
    worker_id: str = "main",
    mem_mb: int = DEFAULT_DUCKDB_MEM_MB,
    threads: int = DEFAULT_DUCKDB_THREADS,
    *,
    max_temp_gb: int = DEFAULT_DUCKDB_MAX_TEMP_GB,
    database: str = ":memory:",
) -> duckdb.DuckDBPyConnection:
    """
    Open a resource-bounded DuckDB connection enforcing:
      - SET memory_limit='{mem_mb}MB' (default '512MB')
      - SET threads={threads} (default 2)
      - SET temp_directory='<cache_dir>/tmp/duckdb/{worker_id}'
      - SET max_temp_directory_size='{max_temp_gb}GB' (default '8GB')
    Strictly enforces `/mnt/media_backups/` path containment (zero root-disk spill).
    """
    if not isinstance(worker_id, str) or not _WORKER_ID_RE.fullmatch(worker_id) or ".." in worker_id:
        raise ValueError(
            f"Invalid worker_id {worker_id!r}; must match {_WORKER_ID_RE.pattern} without '..'"
        )
    if isinstance(mem_mb, bool) or not isinstance(mem_mb, int) or mem_mb <= 0:
        raise ValueError(f"mem_mb must be a positive int, got {mem_mb!r}")
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError(f"threads must be a positive int, got {threads!r}")
    if isinstance(max_temp_gb, bool) or not isinstance(max_temp_gb, int) or max_temp_gb < 1:
        raise ValueError(f"max_temp_gb must be a positive int, got {max_temp_gb!r}")

    safe_cache = validate_media_backups_path(Path(cache_dir), label="cache_dir")
    temp_dir = (safe_cache / "tmp" / "duckdb" / worker_id).resolve()
    validate_media_backups_path(temp_dir, label="duckdb_temp_directory")
    temp_dir.mkdir(parents=True, exist_ok=True)

    if database != ":memory:":
        validate_media_backups_path(Path(database), label="duckdb_database")

    con = duckdb.connect(database=database)
    try:
        con.execute(f"SET memory_limit={_sql_quote(f'{mem_mb}MB')}")
        con.execute(f"SET threads={threads}")
        con.execute(f"SET temp_directory={_sql_quote(str(temp_dir))}")
        con.execute(f"SET max_temp_directory_size={_sql_quote(f'{max_temp_gb}GB')}")
    except Exception:
        con.close()
        raise
    return con


def _norm_family(val: Any) -> str:
    s = str(val or "").strip()
    return "" if s.upper() == "NONE" else s


def validate_loso_fold_isolation(
    train_rows: Sequence[Mapping[str, Any]],
    test_rows: Sequence[Mapping[str, Any]],
    *,
    fold_label: str = "",
) -> None:
    """
    Verify zero leakage across train and test folds on BOTH `donor_group_id` and
    non-empty `family_group_id`. Raises `ValueError` on any violation.
    """
    if not train_rows or not test_rows:
        raise ValueError(f"LOSO fold {fold_label!r} must have non-empty train and test splits")

    train_donors: set[str] = set()
    test_donors: set[str] = set()
    train_fams: set[str] = set()
    test_fams: set[str] = set()

    for r in train_rows:
        d = str(r.get("donor_group_id") or "").strip()
        if not d:
            raise ValueError(f"LOSO fold {fold_label!r}: train row missing non-empty donor_group_id")
        train_donors.add(d)
        f = _norm_family(r.get("family_group_id"))
        if f:
            train_fams.add(f)

    for r in test_rows:
        d = str(r.get("donor_group_id") or "").strip()
        if not d:
            raise ValueError(f"LOSO fold {fold_label!r}: test row missing non-empty donor_group_id")
        test_donors.add(d)
        f = _norm_family(r.get("family_group_id"))
        if f:
            test_fams.add(f)

    donor_overlap = train_donors & test_donors
    if donor_overlap:
        raise ValueError(
            f"LOSO donor_group_id leakage in fold {fold_label!r}: "
            f"train and test share donor_group_id={sorted(donor_overlap)}"
        )

    fam_overlap = train_fams & test_fams
    if fam_overlap:
        raise ValueError(
            f"LOSO family_group_id leakage in fold {fold_label!r}: "
            f"train and test share family_group_id={sorted(fam_overlap)}"
        )


def build_strict_loso_folds(
    records: Sequence[Mapping[str, Any]],
    *,
    custom_folds: Sequence[tuple[Sequence[int], Sequence[int]]] | None = None,
) -> list[tuple[str, list[int], list[int]]]:
    """
    Build or validate strict LOSO folds grouped by `family_group_id` (when non-empty / != 'NONE')
    else `donor_group_id`. Always validates zero donor/family overlap via `validate_loso_fold_isolation`.
    """
    n = len(records)
    if n < 2:
        raise ValueError("LOSO evaluation requires at least 2 records")

    # Verify global donor -> family mapping consistency across all records
    donor_to_fams: dict[str, set[str]] = {}
    for idx, r in enumerate(records):
        d = str(r.get("donor_group_id") or "").strip()
        if not d:
            raise ValueError(f"Record {idx} missing non-empty donor_group_id")
        donor_to_fams.setdefault(d, set()).add(_norm_family(r.get("family_group_id")))

    for donor, fams in sorted(donor_to_fams.items()):
        if len(fams) > 1:
            raise ValueError(
                f"Inconsistent family_group_id mapping for donor_group_id={donor!r}: "
                f"found conflicting families {sorted(fams)}"
            )

    if custom_folds is not None:
        if not custom_folds:
            raise ValueError("custom_folds must be non-empty when provided")
        validated: list[tuple[str, list[int], list[int]]] = []
        for f_idx, (tr_raw, te_raw) in enumerate(custom_folds):
            tr = [int(i) for i in tr_raw]
            te = [int(i) for i in te_raw]
            if set(tr) & set(te):
                raise ValueError(f"LOSO fold {f_idx}: overlapping record indices between train and test")
            if any(i < 0 or i >= n for i in tr + te):
                raise ValueError(f"LOSO fold {f_idx}: index out of range [0, {n})")
            label = f"custom_fold_{f_idx}"
            validate_loso_fold_isolation(
                [records[i] for i in tr],
                [records[i] for i in te],
                fold_label=label,
            )
            validated.append((label, tr, te))
        return validated

    group_keys: list[str] = []
    for r in records:
        fam = _norm_family(r.get("family_group_id"))
        donor = str(r["donor_group_id"]).strip()
        group_keys.append(fam if fam else donor)

    unique_groups = sorted(set(group_keys))
    if len(unique_groups) < 2:
        raise ValueError(
            f"Strict LOSO requires >= 2 distinct donor/family groups, found {unique_groups}"
        )

    folds: list[tuple[str, list[int], list[int]]] = []
    for held_out in unique_groups:
        tr = [i for i, g in enumerate(group_keys) if g != held_out]
        te = [i for i, g in enumerate(group_keys) if g == held_out]
        validate_loso_fold_isolation(
            [records[i] for i in tr],
            [records[i] for i in te],
            fold_label=held_out,
        )
        folds.append((held_out, tr, te))
    return folds


def _sigmoid(z: np.ndarray) -> np.ndarray:
    clipped = np.clip(np.asarray(z, dtype=np.float64), -500.0, 500.0)
    return 1.0 / (1.0 + np.exp(-clipped))


def validate_gate_e_additive_log_odds(
    reference_logits: Sequence[float],
    additive_intercept: float,
    component_logits: Mapping[str, Sequence[float]],
    *,
    reference_probs: Sequence[float] | None = None,
    tolerance: float = GATE_E_MAX_ABS_TOL,
) -> GateEResult:
    """
    Validate Gate E additive log-odds equivalence (`<= 1e-4` default tolerance):
      reconstructed_logit = additive_intercept + sum(component_logits.values())
      max(|reference_logit - reconstructed_logit|) <= tolerance
      max(|reference_prob  - sigmoid(reconstructed_logit)|) <= tolerance
    """
    ref_l = np.asarray(reference_logits, dtype=np.float64)
    if ref_l.ndim != 1 or ref_l.size == 0:
        raise ValueError("reference_logits must be a non-empty 1D numeric sequence")
    if not component_logits:
        raise ValueError("component_logits must contain at least one additive log-odds component")

    recon_l = np.full_like(ref_l, float(additive_intercept), dtype=np.float64)
    comp_names: list[str] = []
    for name, vals in component_logits.items():
        arr = np.asarray(vals, dtype=np.float64)
        if arr.shape != ref_l.shape:
            raise ValueError(
                f"Component {name!r} shape {arr.shape} does not match reference_logits shape {ref_l.shape}"
            )
        recon_l = recon_l + arr
        comp_names.append(str(name))

    ref_p = (
        np.asarray(reference_probs, dtype=np.float64)
        if reference_probs is not None
        else _sigmoid(ref_l)
    )
    if ref_p.shape != ref_l.shape:
        raise ValueError("reference_probs shape must match reference_logits shape")

    recon_p = _sigmoid(recon_l)
    max_logit_diff = float(np.max(np.abs(ref_l - recon_l)))
    max_prob_diff = float(np.max(np.abs(ref_p - recon_p)))
    tol = float(tolerance)
    passed = bool(
        math.isfinite(max_logit_diff)
        and math.isfinite(max_prob_diff)
        and max_logit_diff <= tol
        and max_prob_diff <= tol
    )

    return GateEResult(
        passed=passed,
        tolerance=tol,
        max_abs_logit_diff=max_logit_diff,
        max_abs_prob_diff=max_prob_diff,
        n_evaluated=int(ref_l.size),
        component_names=comp_names,
        fold_max_logit_diffs=[max_logit_diff],
        fold_max_prob_diffs=[max_prob_diff],
    )


def _load_records_via_duckdb(
    con: duckdb.DuckDBPyConnection,
    source: Sequence[Mapping[str, Any]] | Sequence[Path | str] | Path | str,
) -> list[dict[str, Any]]:
    if isinstance(source, (Path, str)):
        paths = [Path(source)]
        is_parquet = True
    elif isinstance(source, Sequence) and source and isinstance(source[0], (Path, str)):
        paths = [Path(p) for p in source]  # type: ignore[arg-type]
        is_parquet = True
    else:
        paths = []
        is_parquet = False

    if is_parquet:
        for p in paths:
            if not p.is_file():
                raise FileNotFoundError(f"Ceiling input Parquet not found: {p}")
        if len(paths) == 1:
            rel = con.execute(f"SELECT * FROM read_parquet({_sql_quote(str(paths[0]))})")
        else:
            list_sql = "[" + ", ".join(_sql_quote(str(p)) for p in paths) + "]"
            rel = con.execute(f"SELECT * FROM read_parquet({list_sql}, union_by_name=true)")
        col_names = [desc[0] for desc in rel.description]
        return [dict(zip(col_names, row)) for row in rel.fetchall()]

    raw_list = [dict(r) for r in source]  # type: ignore[arg-type]
    if not raw_list:
        raise ValueError("Ceiling estimation input records must be non-empty")
    arrow_tbl = pa.Table.from_pylist(raw_list)
    con.register("_loso_input_tbl", arrow_tbl)
    try:
        rel = con.execute("SELECT * FROM _loso_input_tbl")
        col_names = [desc[0] for desc in rel.description]
        return [dict(zip(col_names, row)) for row in rel.fetchall()]
    finally:
        con.unregister("_loso_input_tbl")


def _extract_feature_matrix(
    records: Sequence[Mapping[str, Any]],
    feature_names: Sequence[str],
) -> tuple[list[str], np.ndarray]:
    """
    Extract raw numeric feature columns preserving NaN for missing / non-finite entries.
    Imputation MUST happen strictly inside each LOSO training fold via `_impute_fold_medians`
    to guarantee zero train/test preprocessing leakage.
    """
    present: list[str] = [
        name for name in feature_names if any(r.get(name) is not None for r in records)
    ]
    if not present:
        return [], np.zeros((len(records), 0), dtype=np.float64)

    mat = np.full((len(records), len(present)), math.nan, dtype=np.float64)
    for j, name in enumerate(present):
        vals: list[float] = []
        for r in records:
            v = r.get(name)
            if v is None or v == "":
                vals.append(math.nan)
            else:
                fv = float(v)
                vals.append(fv if math.isfinite(fv) else math.nan)
        mat[:, j] = np.asarray(vals, dtype=np.float64)
    return present, mat


def _impute_fold_medians(
    X_train: np.ndarray,
    X_test: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute per-column finite medians strictly on `X_train` and apply those training medians
    to impute non-finite entries in both `X_train` and `X_test` (zero held-out fold leakage).
    Columns with zero finite training values fall back to 0.0.
    """
    n_cols = X_train.shape[1]
    tr_imp = np.array(X_train, dtype=np.float64, copy=True)
    te_imp = np.array(X_test, dtype=np.float64, copy=True)
    medians = np.zeros(n_cols, dtype=np.float64)
    for j in range(n_cols):
        col_tr = tr_imp[:, j]
        finite_tr = col_tr[np.isfinite(col_tr)]
        fill = float(np.median(finite_tr)) if finite_tr.size > 0 else 0.0
        medians[j] = fill
        tr_imp[:, j] = np.where(np.isfinite(col_tr), col_tr, fill)
        col_te = te_imp[:, j]
        te_imp[:, j] = np.where(np.isfinite(col_te), col_te, fill)
    return tr_imp, te_imp, medians


def _compute_binary_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    y_score: np.ndarray,
    *,
    eval_bed_mb: float,
) -> dict[str, Any]:
    tp = int(np.sum((y_true == 1) & (y_pred == 1)))
    fp = int(np.sum((y_true == 0) & (y_pred == 1)))
    fn = int(np.sum((y_true == 1) & (y_pred == 0)))
    tn = int(np.sum((y_true == 0) & (y_pred == 0)))
    precision = float(tp / (tp + fp)) if (tp + fp) > 0 else 0.0
    recall = float(tp / (tp + fn)) if (tp + fn) > 0 else 0.0
    f1 = (2.0 * precision * recall / (precision + recall)) if (precision + recall) > 0.0 else 0.0
    fp_per_mb = float(fp) / float(eval_bed_mb) if eval_bed_mb > 0.0 else 0.0
    if len(np.unique(y_true)) >= 2:
        auroc = float(roc_auc_score(y_true, y_score))
        auprc = float(average_precision_score(y_true, y_score))
    else:
        auroc = 0.0
        auprc = 0.0
    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "tn": tn,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "auroc": auroc,
        "auprc": auprc,
        "fp_per_mb": fp_per_mb,
    }


def _fit_option_2a_thresholds(
    X_train: np.ndarray,
    y_train: np.ndarray,
    feature_names: Sequence[str],
) -> tuple[list[tuple[int, int, float]], np.ndarray]:
    """
    Fit Option 2A (pure threshold-cut operating point on core VarDict features) strictly on
    training fold using greedy coordinate search over training quantiles (up to 3 active cuts).
    Returns (selected_cuts, feature_signs) where each cut is (col_idx, direction(+1/-1), threshold).
    """
    n_cols = X_train.shape[1]
    signs = np.ones(n_cols, dtype=np.float64)
    pos_mask = y_train == 1
    neg_mask = y_train == 0

    for j, name in enumerate(feature_names):
        if "nm" in name.lower():
            signs[j] = -1.0
        elif np.any(pos_mask) and np.any(neg_mask):
            signs[j] = 1.0 if float(np.mean(X_train[pos_mask, j])) >= float(np.mean(X_train[neg_mask, j])) else -1.0

    def _f1_for_mask(pred_mask: np.ndarray) -> float:
        tp = int(np.sum(pos_mask & pred_mask))
        fp = int(np.sum(neg_mask & pred_mask))
        fn = int(np.sum(pos_mask & (~pred_mask)))
        denom = 2 * tp + fp + fn
        return (2.0 * tp / denom) if denom > 0 else 0.0

    # Start with all-pass mask and greedily add up to 3 threshold cuts improving training F1
    active_mask = np.ones(X_train.shape[0], dtype=bool)
    best_f1 = _f1_for_mask(active_mask)
    selected: list[tuple[int, int, float]] = []
    used_cols: set[int] = set()

    quantiles = (0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80)
    for _step in range(min(3, n_cols)):
        step_best: tuple[float, int, int, float, np.ndarray] | None = None
        for j in range(n_cols):
            if j in used_cols:
                continue
            direction = 1 if signs[j] >= 0 else -1
            col = X_train[:, j]
            cand_thresholds = np.unique(np.quantile(col, quantiles))
            for thr in cand_thresholds:
                cond = (col >= thr) if direction > 0 else (col <= thr)
                cand_mask = active_mask & cond
                f1_val = _f1_for_mask(cand_mask)
                if f1_val > best_f1 + 1e-9:
                    if step_best is None or f1_val > step_best[0]:
                        step_best = (f1_val, j, direction, float(thr), cand_mask)
        if step_best is None:
            break
        best_f1, best_j, best_dir, best_thr, active_mask = step_best
        selected.append((best_j, best_dir, best_thr))
        used_cols.add(best_j)

    return selected, signs


def _predict_option_2a(
    X_train: np.ndarray,
    X_test: np.ndarray,
    cuts: Sequence[tuple[int, int, float]],
    signs: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    pred = np.ones(X_test.shape[0], dtype=bool)
    for col_idx, direction, thr in cuts:
        if direction > 0:
            pred &= X_test[:, col_idx] >= thr
        else:
            pred &= X_test[:, col_idx] <= thr

    # Continuous threshold-margin ranking score for AUROC/AUPRC
    mu = np.mean(X_train, axis=0)
    sd = np.std(X_train, axis=0)
    sd = np.where(sd > 1e-12, sd, 1.0)
    z = ((X_test - mu) / sd) * signs
    score = np.mean(z, axis=1) if z.shape[1] > 0 else np.zeros(X_test.shape[0], dtype=np.float64)
    return pred.astype(np.int64), score


def estimate_theoretical_ceilings(
    source: Sequence[Mapping[str, Any]] | Sequence[Path | str] | Path | str,
    *,
    cache_dir: Path | str = DEFAULT_CACHE_DIR,
    worker_id: str = "main",
    mem_mb: int = DEFAULT_DUCKDB_MEM_MB,
    threads: int = DEFAULT_DUCKDB_THREADS,
    max_temp_gb: int = DEFAULT_DUCKDB_MAX_TEMP_GB,
    custom_folds: Sequence[tuple[Sequence[int], Sequence[int]]] | None = None,
    base_features: Sequence[str] = DEFAULT_BASE_FEATURES,
    aux_features: Sequence[str] = DEFAULT_AUX_FEATURES,
    eval_bed_mb: float = 1.0,
    gate_e_tol: float = GATE_E_MAX_ABS_TOL,
    out_path: Path | str | None = None,
) -> CeilingReport:
    """
    Estimate out-of-fold LOSO theoretical ceilings comparing Option 2A (pure threshold
    re-parameterization) vs Option 2C (additive log-odds model including Tier D1 fragmentomics
    and orientation bias), using bounded DuckDB ingestion and Gate E (<= 1e-4) validation.
    """
    con = open_bounded_duckdb(
        cache_dir=cache_dir,
        worker_id=worker_id,
        mem_mb=mem_mb,
        threads=threads,
        max_temp_gb=max_temp_gb,
    )
    try:
        duckdb_settings = {
            "memory_limit": str(con.execute("SELECT current_setting('memory_limit')").fetchall()[0][0]),
            "threads": int(con.execute("SELECT current_setting('threads')").fetchall()[0][0]),
            "temp_directory": str(con.execute("SELECT current_setting('temp_directory')").fetchall()[0][0]),
            "max_temp_directory_size": str(
                con.execute("SELECT current_setting('max_temp_directory_size')").fetchall()[0][0]
            ),
        }
        records = _load_records_via_duckdb(con, source)
    finally:
        con.close()

    # Validate & build strict LOSO folds (raises ValueError on any donor/family leakage)
    folds = build_strict_loso_folds(records, custom_folds=custom_folds)

    y_all = np.asarray([int(r["label"]) for r in records], dtype=np.int64)
    if not set(np.unique(y_all)).issubset({0, 1}):
        raise ValueError(f"Binary labels in {{0, 1}} required, got {sorted(set(y_all.tolist()))}")

    base_present, X_base = _extract_feature_matrix(records, base_features)
    aux_present, X_aux = _extract_feature_matrix(records, aux_features)
    if not base_present:
        raise ValueError(f"No base features found among {list(base_features)}")

    X_2c_all = np.hstack([X_base, X_aux]) if X_aux.shape[1] > 0 else X_base
    n_base = X_base.shape[1]

    oof_indices: list[int] = []
    oof_y: list[np.ndarray] = []
    oof_pred_2a: list[np.ndarray] = []
    oof_score_2a: list[np.ndarray] = []
    oof_pred_2c: list[np.ndarray] = []
    oof_prob_2c: list[np.ndarray] = []
    per_fold_2a: list[dict[str, Any]] = []
    per_fold_2c: list[dict[str, Any]] = []

    fold_gate_e_logit_diffs: list[float] = []
    fold_gate_e_prob_diffs: list[float] = []
    gate_e_components: list[str] = ["base_caller"] + (["aux_fragmentomics"] if X_aux.shape[1] > 0 else [])
    gate_e_n_eval = 0

    for fold_name, tr_idx, te_idx in folds:
        tr = np.asarray(tr_idx, dtype=np.int64)
        te = np.asarray(te_idx, dtype=np.int64)
        y_tr = y_all[tr]
        y_te = y_all[te]
        if len(np.unique(y_tr)) < 2:
            raise ValueError(f"LOSO fold {fold_name!r} training split contains only one class")

        # Compute per-column medians strictly on training fold X[tr] and apply to X[tr] and X[te]
        X_2c_tr, X_2c_te, _ = _impute_fold_medians(X_2c_all[tr], X_2c_all[te])
        X_base_tr = X_2c_tr[:, :n_base]
        X_base_te = X_2c_te[:, :n_base]

        # --- Option 2A: pure threshold cuts on core VarDict features ---
        cuts_2a, signs_2a = _fit_option_2a_thresholds(X_base_tr, y_tr, base_present)
        pred_2a, score_2a = _predict_option_2a(X_base_tr, X_base_te, cuts_2a, signs_2a)
        m2a_fold = _compute_binary_metrics(y_te, pred_2a, score_2a, eval_bed_mb=eval_bed_mb)
        m2a_fold["fold_group"] = fold_name
        m2a_fold["n_test"] = int(te.size)
        per_fold_2a.append(m2a_fold)

        # --- Option 2C: standardized additive L2 logistic regression (core + Tier D1/aux) ---
        scaler = StandardScaler()
        X_tr_std = scaler.fit_transform(X_2c_tr)
        X_te_std = scaler.transform(X_2c_te)

        clf = LogisticRegression(max_iter=1000, solver="lbfgs")
        clf.fit(X_tr_std, y_tr)

        ref_logits = clf.decision_function(X_te_std)
        ref_probs = clf.predict_proba(X_te_std)[:, 1]
        pred_2c = (ref_probs >= 0.5).astype(np.int64)
        m2c_fold = _compute_binary_metrics(y_te, pred_2c, ref_probs, eval_bed_mb=eval_bed_mb)
        m2c_fold["fold_group"] = fold_name
        m2c_fold["n_test"] = int(te.size)
        per_fold_2c.append(m2c_fold)

        # --- Gate E: unfold StandardScaler + LogisticRegression into raw additive log-odds ---
        w_std = clf.coef_[0].astype(np.float64)
        b_std = float(clf.intercept_[0])
        mu = scaler.mean_.astype(np.float64)
        sigma = np.where(scaler.scale_ > 0.0, scaler.scale_, 1.0).astype(np.float64)

        w_raw = w_std / sigma
        b_raw = b_std - float(np.dot(w_raw, mu))

        comp_map: dict[str, np.ndarray] = {
            "base_caller": X_2c_te[:, :n_base] @ w_raw[:n_base],
        }
        if X_aux.shape[1] > 0:
            comp_map["aux_fragmentomics"] = X_2c_te[:, n_base:] @ w_raw[n_base:]

        ge_fold = validate_gate_e_additive_log_odds(
            reference_logits=ref_logits,
            additive_intercept=b_raw,
            component_logits=comp_map,
            reference_probs=ref_probs,
            tolerance=gate_e_tol,
        )
        fold_gate_e_logit_diffs.append(ge_fold.max_abs_logit_diff)
        fold_gate_e_prob_diffs.append(ge_fold.max_abs_prob_diff)
        gate_e_n_eval += ge_fold.n_evaluated

        oof_indices.extend(te_idx)
        oof_y.append(y_te)
        oof_pred_2a.append(pred_2a)
        oof_score_2a.append(score_2a)
        oof_pred_2c.append(pred_2c)
        oof_prob_2c.append(ref_probs)

    y_pooled = np.concatenate(oof_y)
    m2a_all = _compute_binary_metrics(
        y_pooled,
        np.concatenate(oof_pred_2a),
        np.concatenate(oof_score_2a),
        eval_bed_mb=eval_bed_mb * len(folds),
    )
    m2c_all = _compute_binary_metrics(
        y_pooled,
        np.concatenate(oof_pred_2c),
        np.concatenate(oof_prob_2c),
        eval_bed_mb=eval_bed_mb * len(folds),
    )

    opt_2a = OptionCeilingMetrics(
        option_name="Option_2A",
        precision=m2a_all["precision"],
        recall=m2a_all["recall"],
        f1=m2a_all["f1"],
        auroc=m2a_all["auroc"],
        auprc=m2a_all["auprc"],
        fp_per_mb=m2a_all["fp_per_mb"],
        tp=m2a_all["tp"],
        fp=m2a_all["fp"],
        fn=m2a_all["fn"],
        tn=m2a_all["tn"],
        per_fold=per_fold_2a,
    )
    opt_2c = OptionCeilingMetrics(
        option_name="Option_2C",
        precision=m2c_all["precision"],
        recall=m2c_all["recall"],
        f1=m2c_all["f1"],
        auroc=m2c_all["auroc"],
        auprc=m2c_all["auprc"],
        fp_per_mb=m2c_all["fp_per_mb"],
        tp=m2c_all["tp"],
        fp=m2c_all["fp"],
        fn=m2c_all["fn"],
        tn=m2c_all["tn"],
        per_fold=per_fold_2c,
    )

    max_logit_diff = max(fold_gate_e_logit_diffs) if fold_gate_e_logit_diffs else 0.0
    max_prob_diff = max(fold_gate_e_prob_diffs) if fold_gate_e_prob_diffs else 0.0
    gate_e = GateEResult(
        passed=bool(max_logit_diff <= gate_e_tol and max_prob_diff <= gate_e_tol),
        tolerance=float(gate_e_tol),
        max_abs_logit_diff=float(max_logit_diff),
        max_abs_prob_diff=float(max_prob_diff),
        n_evaluated=gate_e_n_eval,
        component_names=gate_e_components,
        fold_max_logit_diffs=fold_gate_e_logit_diffs,
        fold_max_prob_diffs=fold_gate_e_prob_diffs,
    )

    delta_f1 = opt_2c.f1 - opt_2a.f1
    delta_rec = opt_2c.recall - opt_2a.recall
    delta_fp_mb = opt_2c.fp_per_mb - opt_2a.fp_per_mb
    recommended = "Option_2C" if (delta_f1 > 0.01 and gate_e.passed) else "Option_2A"

    written_path: Path | None = None
    if out_path is not None:
        written_path = Path(out_path)
        written_path.parent.mkdir(parents=True, exist_ok=True)

    report = CeilingReport(
        n_records=len(records),
        n_folds=len(folds),
        fold_groups=[f[0] for f in folds],
        duckdb_settings=duckdb_settings,
        option_2a=opt_2a,
        option_2c=opt_2c,
        delta_f1_2c_minus_2a=delta_f1,
        delta_recall_2c_minus_2a=delta_rec,
        delta_fp_per_mb_2c_minus_2a=delta_fp_mb,
        recommended_option=recommended,
        gate_e=gate_e,
        leakage_verified=True,
        report_path=written_path,
    )

    if written_path is not None:
        written_path.write_text(
            json.dumps(report.to_dict(), indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )

    return report


__all__ = [
    "DEFAULT_AUX_FEATURES",
    "DEFAULT_BASE_FEATURES",
    "DEFAULT_DUCKDB_MAX_TEMP_GB",
    "DEFAULT_DUCKDB_MEM_MB",
    "DEFAULT_DUCKDB_THREADS",
    "GATE_E_MAX_ABS_TOL",
    "CeilingReport",
    "GateEResult",
    "OptionCeilingMetrics",
    "build_strict_loso_folds",
    "estimate_theoretical_ceilings",
    "open_bounded_duckdb",
    "validate_gate_e_additive_log_odds",
    "validate_loso_fold_isolation",
]
