# VarDictRust Version Surface Map (`20` Tracked Surfaces)

Reference companion for [`.agents/skills/vardictrust-release/SKILL.md`](../SKILL.md) and [`scripts/check_release_consistency.py`](../scripts/check_release_consistency.py).

---

## 1. Pre-Tag Surfaces (`--phase pre-tag`, 18 Files Updated in Phase 1 PR)

`harness/engine_fingerprint.sh` hashes the raw `HEAD:<path>` git blob OIDs of all `GATE_FILES` (including surfaces #1–#3: `Cargo.toml`, `crates/vardictrust/Cargo.toml`, and `Cargo.lock`). Bumping `X.Y.Z` in Phase 1 Step 2 therefore advances both `FP` and `PERF_FP`; running `bash harness/recertify.sh` in Phase 1 Step 3 refreshes the 16 `benchmarks/evidence/*.json` files under the release fingerprint and invokes `python3 harness/sync_evidence_docs.py` to auto-sync the `Certified Release Engine Fingerprint`, `perf_fingerprint`, and 16-row §13 SHA-256 table across surfaces #10, #11, #12, #14, #15, #16, and this file.

| # | File Path | Exact Version / Metadata Pattern | Purpose |
| :--- | :--- | :--- | :--- |
| 1 | `Cargo.toml` | `[workspace.package]` $\to$ `version = "X.Y.Z"` | Workspace package version inherited by both crates |
| 2 | `crates/vardictrust/Cargo.toml` | `vardictrust-core = { path = "../vardictrust-core", version = "X.Y.Z" }` | Pin required by `cargo publish -p vardictrust` on Crates.io |
| 3 | `Cargo.lock` | `name = "vardictrust"` & `name = "vardictrust-core"` $\to$ `version = "X.Y.Z"` | Updated via `cargo update -w` |
| 4 | `CITATION.cff` | `version: X.Y.Z`, `date-released: "YYYY-MM-DD"`, `abstract:` (`66 CompatProfile switches`), and `references:` (`Lai et al. 2016` `10.1093/nar/gkw227` first) | Zenodo / scholarly citation metadata |
| 5 | `CHANGELOG.md` | `## [Unreleased]`, `## [X.Y.Z] - YYYY-MM-DD`, `[Unreleased]: .../vX.Y.Z...HEAD`, `[X.Y.Z]: .../vPrev...vX.Y.Z` | Keep-a-Changelog release history & diff links |
| 6 | `.github/ISSUE_TEMPLATE/bug_report.yml` | `placeholder: "vardictrust X.Y.Z (commit ...)"` | Issue template version example |
| 7 | `packaging/bioconda/prepare_bioconda_pr.sh` | `VERSION="${1:-X.Y.Z}"` | Default version fallback for Phase 3A Bioconda script |
| 8 | `packaging/nf-core/prepare_nfcore_pr.sh` | `VERSION="${1:-X.Y.Z}"` | Default version fallback for Phase 3B Nextflow script |
| 9 | `harness/run_self_tests.sh` | `# VarDictRust vX.Y.Z — Harness Self-Test Runner` | Header version banner |
| 10 | `docs/release/vX.Y.Z-pr.md` | `# Release vX.Y.Z:` | Release certification dossier (`FP`, `PERF_FP`, test counts, 4-channel checklist) |
| 11 | `README.md` & `docs/cli-reference.md` | `--tag vX.Y.Z`, `version = {X.Y.Z}`, and `1328` test breakdown (`1019 + 110 + 101 + 2 + 3 + 6 + 43 + 44`) in README; the `102`-row CLI parameter table lives in `docs/cli-reference.md` | Main repository landing page & CLI reference |
| 12 | `DIVERGENCES.md` | `Verified Parity Baseline (release/vX.Y.Z`, `##source=VarDict_v1.8.2`, `1328 PASS` (`1019 PASS` core lib), `4.00x speedup, 1.33x flat RSS`, `1bb02714d94ebdaa` | Empirical divergence & certification summary |
| 13 | `CONTRIBUTING.md` | `1328` workspace tests (`§5.4`), `aarch64-unknown-linux-musl` (`§9.5`), and `.agents/skills/` runbook links | Contributor & release guide |
| 14 | `benchmarks/README.md` & `harness/README.md` | `Certified in \`vX.Y.Z\``, link to `docs/release/vX.Y.Z-pr.md`, `1328` workspace tests, and `43` diagnostic test scripts | Benchmark scoreboard & harness overview |
| 15 | `docs/testing/test-matrix-and-ci-audit.md` | `vX.Y.Z`, `1328` workspace tests (`1019` core lib + `110` `corpus_parity` + `101` `engine_behavior` + `2` `amplicon_stream_mem` + `3` `cram_stack` + `6` audit + `43` bin + `44` CLI integration), `1bb02714d94ebdaa` | Testing matrix & CI audit specification |
| 16 | `docs/validation/omnibus-empirical-validation.md` | `Release \`vX.Y.Z\`` header, `1bb02714d94ebdaa`, and §13 16-file SHA-256 manifest | Omnibus empirical validation report |
| 17 | `zensical.toml`, `wiki/Home.md`, & `wiki/_Sidebar.md` | `"Release vX.Y.Z Certification" = "docs/release/vX.Y.Z-pr.md"`, `vX.Y.Z` links, and `1328` workspace tests | ReadTheDocs navigation & GitHub Wiki |
| 18 | `.github/SECURITY.md` | **`X.Y.x`** \| `:white_check_mark:` and `< X.Y.0` \| `:x:` in Supported Versions table (single active `major.minor.x` derived from `Cargo.toml`) | Active supported release branch policy |

### Additional Pre-Tag Consistency Guards (`check_release_consistency.py` Guards `G1`–`G3`)

In addition to the 18 pre-tag version surfaces above, `--phase pre-tag` enforces three cross-surface structural invariants:

| Guard | Validated Surfaces | Invariant Enforced |
| :--- | :--- | :--- |
| `G1` | `crates/vardictrust/src/cli.rs`, `README.md`, `CITATION.cff`, `ROADMAP.md`, `docs/ecosystem-survey.md`, `docs/migration.md`, `zensical.toml`, & `wiki/_Sidebar.md` | Exact 1:1 short/long CLI flag parity across all `102` `Cli` arguments (`7` functional groups) vs `docs/cli-reference.md`'s `102`-row table, `68` `CompatProfile` switches (`consensus_bam_compat`, `continuous_pstd_qstd`, `sv_downstream_vcf_interop`, `tile_span_100k`, `consensus_n_exempt_with_include_n`, `complex_non_conflicting_ref_depth`, `pileup_left_align_sort_and_seam`, `cigar_rescue_anchored_dual_sclip`, `cigar_mnv_no_plus5_qcliff`, `somatic_is_noise_indel_strong`, `paired_pstd_respects_vcf_filter`, `adjust_mnp_sclip_min_span_support`, `sv_filter_proper_pair_and_dovetail_dup`, `sv_filter_weak_unpaired_split_inv`, `hi_check_bounded_by_af`, `sv_filter_long_unpaired_split_inv`, `somatic_likely_requires_tumor_af_gt_normal`, `sv_rescan_sink_guard`, `homopolymer_indel_noise_model`, `hybrid_multi_platform`, `soft_filter_pre_vcf_drops`, & `orientation_bias_rc_deamination_coupling`, including `CITATION.cff` `abstract:`), `Lai et al. 2016` (`10.1093/nar/gkw227`) `CITATION.cff` primacy, and `var2vcf_*.pl` / `--compat=v1.1\|v1.2\|v1.3\|off` migration guide checks |
| `G2` | `UPSTREAM.toml` | Immutable reference comparator pins (`VarDictJava` `1.8.3` commit `0886261`, `VarDict` scripts commit `009e017`, and advisory `vardictcpp` `3` build `hc52dbad_0`) |
| `G3` | `.github/workflows/ci.yml` & `.agents/skills/vardictrust-release/references/version-surface-map.md` | Synchronized workspace test-count breakdown (`1328` total: `1019` `vardictrust-core` lib + `43` `vardictrust` bin + `156` integration + `110` `corpus_parity`) |

---

## 2. Post-Tag & Downstream Surfaces (Updated in Phases 3A & 3B)

These two surfaces depend on live upstream artifacts and must **not** have their `version`, `sha256`, or container/snapshot pins hand-edited in Phase 1 (`AGENTS.md` §0b):

| # | File Path | Phase Updated | Exact Pattern | Upstream Dependency |
| :--- | :--- | :--- | :--- | :--- |
| 19 | `packaging/bioconda/recipes/vardictrust/meta.yaml` | **Phase 3A (`--phase post-bioconda`)** | `{% set version = "X.Y.Z" %}` + live `sha256:` + `build: number: 0` | Requires `https://github.com/palakpsheth/VarDictRust/archive/refs/tags/vX.Y.Z.tar.gz` created in Phase 2 |
| 20 | `packaging/nf-core/modules/vardictrust/{environment.yml,main.nf,.conda-lock/*.txt,tests/main.nf.test.snap}` | **Phase 3B (`--phase post-nfcore`)** | `bioconda::vardictrust=X.Y.Z`, Wave container URLs (also synchronized into `docs/usage.md`), `.conda-lock/` lockfiles, and `["VARDICTRUST", "vardictrust", "X.Y.Z"]` in `main.nf.test.snap` | Requires `bioconda::vardictrust=X.Y.Z` (`linux-64` + `linux-aarch64`) live on `https://api.anaconda.org/package/bioconda/vardictrust` |

### Advisory External Registry Portals (Verified in Phase 3C)

- **ReadTheDocs Project Admin (`vardictrust.readthedocs.io`):** Verify `description` and `project_url` (`https://github.com/palakpsheth/VarDictRust`) in the ReadTheDocs project dashboard alongside `zensical.toml` `site_description`.
- **ELIXIR `bio.tools` (`biotools:vardictrust`):** Update `version` (`X.Y.Z`), license (`MIT`), and dual-mode `--compat=vardictjava` / `--compat=v1.1|v1.2|v1.3|off` summary at `https://bio.tools/vardictrust` (note that `packaging/bioconda/recipes/vardictrust/meta.yaml` is already `1.1.0` pure `MIT`, while `packaging/nf-core/modules/vardictrust/{environment.yml,meta.yml}` retains `MIT` + `GPL-2.0-or-later` while pinned to `1.0.10` and flips to pure `MIT` upon bumping to `1.1.0+` in Phase 3B).
