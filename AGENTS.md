# AGENTS.md — VarDictRust

> **Universal Coding Agent Contract** (Open standard for Claude, Cursor, Copilot, Codex, Gemini CLI, Antigravity, and AI pair-programmers; formerly `CLAUDE.md`).
> In-code citations citing `CLAUDE.md §X` refer directly to section §X of this file (`AGENTS.md`).

VarDictRust is an **idiomatic-Rust rewrite of VarDictJava v1.8.3** (a somatic/germline variant caller for
NGS), consolidating its fragmented Java→R→Perl pipeline into a single, statically-compiled, memory-safe
binary that **scales to deep WGS**. It is built under the [rewrites.bio](https://rewrites.bio) manifesto.

- **Reference implementation:** `./VarDictJava` (v1.8.3, commit `0886261`; Perl/R submodule `./VarDictJava/VarDict`, commit `009e017`).
- **Prime directive:** a faster, more robust tool that produces output **identical to VarDictJava v1.8.3 on valid inputs by default** (`--compat=vardictjava` / `--parity`), with opt-in `--compat=off` (`CompatProfile`) correctness fixes and explicit CLI capabilities (`--vcf-all-alleles`, `--output`, `--tbi`/`--csi`). We are *not* writing a speculative caller and *not* transliterating Java line-by-line.
- **Architecture & Governance:** see [ROADMAP.md](ROADMAP.md) for `--compat=vardictjava|v1.1|v1.2|v1.3|off` (with bare aliases `1.1` / `1.2` / `1.3`, `CompatProfile`) governance, consolidated `var2vcf` flags, and roadmap milestones.
- **Testing & Verification Matrix:** see [docs/testing/test-matrix-and-ci-audit.md](docs/testing/test-matrix-and-ci-audit.md) and [harness/README.md](harness/README.md). This file is the always-loaded agent contract.

---

<a id="0-meta-rule--evidence-before-completion"></a>
## 0. Meta-rule — evidence before completion
**Never claim a task is done without evidence.** Evidence = a passing [`harness/compare.sh`](harness/README.md#key-scripts--runners) **MATCH**, a passing
`cargo test`, or a diff that shows a match. "It should work" / "this looks right" is **not** evidence. If you
cannot produce evidence, say so explicitly and keep working.

---

## 0b. Integrity — never fake a pass
The success criterion exists to catch you being wrong. **Do not defeat it.** You must NEVER:
- relax `--eps`, narrow a `--cols` range, compare fewer records, or edit/skip/`#[ignore]`/comment-out/delete a failing test or anything in `harness/` to turn a MISMATCH into a MATCH;
- hand-edit `golden/`, `expected/`, or oracle output to match your code (golden files change ONLY after a verified upstream correction, with explicit provenance documented in `golden/PROVENANCE`);
- manually edit engine fingerprints, variant counts, or metrics in `benchmarks/evidence/*.json` or fake runner receipts to satisfy acceptance gates. Modifying evidence JSON files by hand without executing the underlying live validation runners ([`harness/run_extended_coverage.sh`](harness/run_extended_coverage.sh), [`harness/run_multimodal_slices.sh`](harness/run_multimodal_slices.sh), or [`harness/recertify.sh`](harness/recertify.sh)) is a **Class-0 integrity violation**. Success criteria must come from verifiable runner execution per [docs/testing/test-matrix-and-ci-audit.md](docs/testing/test-matrix-and-ci-audit.md). If a fingerprint changes due to a dependency or code update, re-certify honestly via `bash harness/recertify.sh`;
- hand-edit, weaken, or loosen any floor or ceiling in `harness/ratchets/portable_confusion_ratchet.json` or `harness/ratchets/rwd_clinical_confusion_ratchet.json` (`TP ↑=`, `FP ↓=`, `FN ↓=`, `TN ↑=`, `fp_hotspot_wt == 0`, exact `==` on frozen tiers `vardictjava`/`v1.1`/`v1.2`/`v1.3`), or alter any ratchet `input_sha256` without a matching provenance note in `golden/PROVENANCE`. Bypassing or loosening the 4-quadrant clinical confusion-matrix ratchet (`harness/confusion_ratchet.py --verify-git-monotonic origin/main`) is a **Class-0 integrity violation**;
- report a MATCH or a passing test you did not actually run, or paste expected output you did not observe.

If a check fails, **your code (or your understanding) is wrong — fix the port, not the test.** If you can't make it pass honestly, **stop and report the MISMATCH with the diff.** A real mismatch reported honestly is worth far more than a fake match.

**Oracle nondeterminism:** VarDictJava has known run-to-run output-*ordering* nondeterminism (issue #282; see `VarDictJava/tests/integration/test_non_deterministic_behavior`). The comparators align records by `chrom/pos/ref/alt`, so ordering alone never causes a false mismatch — if order is the only difference it is already a MATCH; never change the engine to chase it.

---

<a id="0c-real-data-empirical-grounding"></a>
## 0c. Real-data empirical grounding — never base findings or rulings on synthetic data or theory alone
**Every scientific, calling, normalization, statistical, or performance finding and autonomous ruling MUST be grounded in real sequencing data.**
- Before adopting or certifying any calling heuristic, allele-consolidation policy, strand/statistical model, `CompatProfile` switch, or performance claim, validate it empirically against real public sequencing BAMs/CRAMs and orthogonal truth callsets (e.g. `scratch/g4`: NIST GIAB `HG002` + `CMRG`, NIST GIAB `HG008`, FDA `SEQC2 HCC1395/HCC1395BL`, `COLO829`, `Wave-4` `QIAseq` SPE ctDNA & `Illumina` Amplicon PE) using read-level inspection (`QNAME`, CIGAR, pileup `-p -D`) and truth-set evaluation (`rtg vcfeval`, `bcftools norm`).
- Synthetic micro-BAMs and unit tests (`engine_behavior.rs`, `fixtures/micro/`) exist to lock in minimal deterministic regression cases *after* behavior is proven on real sequencing alignments; they are **never** sufficient on their own to justify a scientific finding or design ruling.

---

*The four behavioral principles below are Andrej Karpathy's ([multica-ai/andrej-karpathy-skills](https://github.com/multica-ai/andrej-karpathy-skills)), reproduced and merged with VarDictRust-specific notes (marked **VR:**) as that file invites.*

**Tradeoff:** these guidelines bias toward caution over speed. For trivial tasks, use judgment. They override habit, not the project rules in §5–§18.

## 1. Think Before Coding
**Don't assume. Don't hide confusion. Surface tradeoffs.**

Before implementing:
- State your assumptions explicitly. If uncertain, ask.
- If multiple interpretations exist, present them — don't pick silently.
- If a simpler approach exists, say so. Push back when warranted.
- If something is unclear, stop. Name what's confusing. Ask.
- **VR:** before porting any function, read its VarDictJava source and restate in one sentence what it does; flag any ambiguity in the Java before writing Rust.

## 2. Simplicity First
**Minimum code that solves the problem. Nothing speculative.**

- No features beyond what was asked.
- No abstractions for single-use code.
- No "flexibility" or "configurability" that wasn't requested.
- No error handling for impossible scenarios.
- If you write 200 lines and it could be 50, rewrite it.

Ask yourself: "Would a senior engineer say this is overcomplicated?" If yes, simplify.
- **VR:** the primary exception is **fidelity** — replicating VarDict's exact heuristics and edge cases in default `--compat=vardictjava` mode *is* the task, so it is never "speculative." Beyond parity, only governed opt-in `CompatProfile` (`--compat=off`) corrections and explicit CLI flags (`--vcf-all-alleles`, `--output`, `--tbi`/`--csi`, `--stats-json`) in [ROADMAP.md](ROADMAP.md) are permitted.

## 3. Surgical Changes
**Touch only what you must. Clean up only your own mess.**

When editing existing code:
- Don't "improve" adjacent code, comments, or formatting.
- Don't refactor things that aren't broken.
- Match existing style, even if you'd do it differently.
- If you notice unrelated dead code, mention it — don't delete it.

When your changes create orphans:
- Remove imports/variables/functions that YOUR changes made unused.
- Don't remove pre-existing dead code unless asked.

The test: every changed line should trace directly to the task.

## 4. Goal-Driven Execution
**Define success criteria. Loop until verified.**

Transform tasks into verifiable goals:
- "Port `isGoodVar`" → "write the unit test encoding VarDictJava's accept/reject table, then make it pass"
- "Fix the mismatch" → "make `bash harness/compare.sh <ref> <bam> <bed>` print MATCH"
- "Refactor the pileup" → "`bash harness/run_integration.sh` and `bash harness/rgate.sh` are green before and after"

For multi-step tasks, state a brief plan:
```
1. [Step] → verify: [check]
2. [Step] → verify: [check]
3. [Step] → verify: [check]
```

Strong success criteria let you loop independently. Weak criteria ("make it work") require constant clarification. Here the criterion is almost always **`harness/compare.sh` exits 0 (MATCH)** or the named `cargo test` passes.

---

**These principles are working if:** fewer unnecessary changes in diffs, fewer rewrites due to overcomplication, and clarifying questions come before implementation rather than after mistakes.

---

## 5. Emulate exactly (the rewrites.bio prime directive)
Default output (`--compat=vardictjava` / `--parity`) must match **VarDictJava v1.8.3** on valid inputs:
- **Exact:** the variant set (chrom/pos/ref/alt), every FILTER decision, the INFO/FORMAT keys present, genotypes, TYPE, somatic STATUS, and the **intermediate column counts & order** — Simple **36/38**, Amplicon **38/40**, Somatic **55/61** (no-`--fisher` / with-`--fisher`).
- **Float tolerance:** Fisher p-values/SBF/SSF, odds ratios, AF/AdjAF/HIAF, QUAL means within **ε = 1e-6**, after replicating R's 5-decimal **HALF_EVEN** rounding (Fisher MLE tol `ulp(1)^0.25`).
- **Bug policy (`v1.x` default parity vs `--compat=v1.1|v1.2|v1.3|off`):** if v1.8.3 has an **output** bug, **replicate it** under default `--compat=vardictjava` (`--parity`) and track it — do **not** silently change default output. Bona fide corrections to upstream output bugs ship under opt-in `--compat=v1.1|v1.2|v1.3|off` (`CompatProfile`, stamping `##VarDictRustCompat={v1.1|v1.2|v1.3|off}` in VCF headers). Where v1.8.3 **crashes** (e.g. `modifyCigar`), do **not** crash: produce the same output it would on valid inputs. That is allowed and is the whole point.
- **Three commitments:** credit the original ([README.md](README.md)/`--version`/[Lai et al. 2016](https://doi.org/10.1093/nar/gkw227)/AstraZeneca-NGS); emulate exactly by default; be transparent about AI (document tools, role, and exactly what was/wasn't validated, against which version + dataset).
- **Release policy (`v1.x` Default Parity vs `v1.1.0+` `CompatProfile` & Opt-In Flags):** Default invocations across `v1.x` (`--compat=vardictjava`, aliases `vardictjava-1.8.3` / `1.8.3`, or `--parity`) preserve 100% byte-for-byte parity with v1.8.3: no default output-changing fixes and zero per-bug `--fix` CLI flags — except *parity-restoring* fixes, which ship UNGATED as default. A fix qualifies iff (a) it MATCHes the v1.8.3 oracle everywhere measured, (b) the prior default never matched the oracle on that path (Rust-only artifact, no upstream behavior replicated), and (c) any unreleased gating plumbing is removed rather than kept as a no-op. Precedent: `splice-tile-ownership`, `mate-window-ownership` ([ROADMAP.md](ROADMAP.md) "Landed as Default"). True output-changing corrections to upstream v1.8.3 bugs ship from `v1.1.0+` per [ROADMAP.md](ROADMAP.md) as fields on `CompatProfile` activated together by `--compat=off` (default off, zero per-bug `--fix` flags) with a diff-confinement gate, alongside explicit opt-in CLI feature flags (`--vcf-all-alleles` / `--all-alleles`, `--output`, `--tbi` / `--csi`, `--stats-json`).

---

<a id="6-coordinate-indexing--the-1-silent-footgun"></a>
## 6. Coordinate indexing — the #1 silent footgun
- BAM/SAM positions from noodles are **0-based, half-open** → type `Pos0`.
- VCF output and VarDict-internal logic are **1-based** → type `Pos1`.
- Convert **only** via `.to_one_based()` / `.to_zero_based()`. Never add a raw integer to a position.
- If you are unsure whether a value is 0- or 1-based: **STOP and re-read the Java.** Do not guess. Coordinate errors are silent and clinically catastrophic.

---

## 7. The port loop (rewrites.bio "work small")
```
Pick ONE VarDictJava function
  → read its source (cite it: /// ports CigarModifier.java:61-71)
  → write the Rust port + its unit test
  → run harness/compare.sh `<case>`  (or `cargo test <name>`)
        MATCH   → commit, pick the next function
        MISMATCH→ debug THIS function; change nothing else
```
Never port multiple functions in one change without per-function evidence. "Output doesn't match on paired-end
data" is actionable; "port the whole pipeline" is not.

---

## 8. Fidelity hazards (these break output equivalence silently)
- **Iteration order is correctness.** Use `indexmap::IndexMap` where Java uses `LinkedHashMap`, `BTreeMap` where Java uses `TreeMap`. **Never** iterate a `HashMap` in an output/realignment path.
- **Rounding.** Every float written to a `.var`/VCF field goes through [`round_half_even`](DIVERGENCES.md#statistical-rounding--floating-point-half-even) (default `--compat=vardictjava` OpenJDK `DecimalFormat` banker's rounding) or `round_half_even_compat` (when `CompatProfile::exact_binary_half_even` is active under `--compat=off`), never Rust's default. Replicate the formatter split: no-`--fisher` keeps trailing zeros (`x==0?0:fmt`); `--fisher` strips trailing zeros.
- **Sequences are bytes.** Use `&[u8]`/`Vec<u8>`, never `String`. Replace Java's negative-index `charAt`/`substr` with bounds-checked slice helpers returning `Option`.
- **Quality is Phred+33.** `Phred(byte.saturating_sub(33))`.
- **`maxReadLength` propagation** matters: SomaticMode seeds BAM2's pipeline with BAM1's value.
- **Java `HashMap` iteration that reaches output** is emulated with [`JavaHashMap`](DIVERGENCES.md#ub-3-var-row-order-across-positions-follows-hashmap-iteration-order-282-family). It ports `java.util.HashMap` spread, bin, resize and treeify-trigger semantics, and is validated against real Java by the op-log tests. This is the only sanctioned non-sorted order. Never use `std::collections::HashMap` there.

---

<a id="9-idiomatic-rust--the-no-panic-rule"></a>
## 9. Idiomatic Rust + the no-panic rule
- **No panics in library code.** In `crates/vardictrust-core/src/**` (outside `#[cfg(test)]`) you may **not** use `unwrap`, `expect`, `panic!`, `unreachable!`, bare slice indexing `x[i]` without a prior bounds check, or arithmetic that can overflow on input. Use `Result<_, VardictError>` + `?`, `.get(i)?`, checked/saturating math. **This is what fixes the VarDictJava crash-issue family by design.**
- **`#![forbid(unsafe_code)]`** in `vardictrust-core`. `unsafe` only via vetted SIMD crates (e.g. `block-aligner`) behind safe APIs.
- Model the data contract as **types**, not strings: `enum VariantDesc/CigarOp/VarType/SomaticStatus` each with a `Display` that reproduces the exact VarDict tokens (`+seq`, `-len`, `&`, `^`, `#`, `<DUP>`, `StrongSomatic`, …).
- `thiserror` for the library error enum, `anyhow` in the CLI. Errors must be actionable (no cryptic stacktraces).
- Pass `Arc<Config>` explicitly — no mutable global singleton.
- Prefer iterators/pattern-matching over index loops and string-switches — **while preserving iteration order**.
- Decompose large Java god-classes (e.g. the 2376-line `CigarParser`) into cohesive functions. Add traits only where there are ≥2 real implementations.

---

## 10. Scale rules (optimize for large WGS by default)
- **Bounded memory at any depth.** The unit of work is a region **tile** with a **halo**; never hold whole-chromosome state. Stream reads through the per-tile pipeline and drop them promptly (RAII).
- Tiled output **must equal** a single-region run (overlap + boundary-variant dedup). Scale optimizations must never change output.
- `rayon` work-stealing across tiles; **deterministic** ordered output (stable sort + ordered collect; bounded backpressure).
- Sort only within a tile (no global sort). Multi-thread BGZF. AVX2 (`block-aligner`) for the realignment hot path — but only after correctness is established, and re-validate via `bash harness/acceptance.sh` after.
- **Cluster Resource Etiquette & Concurrency Guidelines:**
  - Multi-threaded testing and variant calling should be matched to available cores without exhausting host memory (`-th <N>`, default all cores; for tests, `RUST_TEST_THREADS=4` or `--test-threads=8`).
  - On shared multi-tenant clusters or memory-constrained machines, wrap long-running benchmarks or differential tests with [`harness/courtesy.sh`](harness/README.md) (`nice -n 19 ionice -c 3`, with disk headroom `MIN_FREE_GB=150` and memory headroom `MIN_AVAIL_GB=12`).

---

<a id="11-which-vardictjava-issues-we-fix-v10--robustness-only"></a>
## 11. Which VarDictJava issues we fix (default parity vs --compat=off)
- **Default parity (`--compat=vardictjava` / `--parity`):** fixes **only** issues that change **no valid-input output** (staying byte-comparable to v1.8.3 while strictly more robust): the `modifyCigar` crash family (#341/#243/#253/#283/#7/#38/…), NPE/AIOOBE/div-by-zero, OOM (#197/#384 — fixed by tiling in §10), CRAM (#249/#380 — noodles + `-G` decode), locale-independent formatting, fail-fast on missing index (#187) and missing/past-end FASTA `.fai` contigs (#393), BED column 4 `'` apostrophe gene annotations such as `3'_UTR` (VarDict #172 — no R `read.table` quote truncation), lenient SAM validation, nondeterminism (#282/#181/#356), and correct `##contig` lengths from `.fai` (#320).
- **Opt-in `v1.1.x+` `--compat=v1.1|v1.2|v1.3|off` (`CompatProfile`, `##VarDictRustCompat={v1.1|v1.2|v1.3|off}`), `--hotspot`, `--orientation-bias`, `--noise-model`, `--methylation` & `--vcf-all-alleles`:** `--compat=v1.1` pins the exact `32` `v1.1.0` switches (`1..=32`), `--compat=v1.2` permanently freezes the `v1.2.1` switches (`1..=53`), and `--compat=v1.3` permanently freezes the `v1.3` switches (`1..=57`), while rolling `--compat=off` (`1..=68`) activates 68 verified correctness fixes without per-bug `--fix` flags (`sanitize_sample_info` `AstraZeneca-NGS/VarDictJava#116`, `standard_dup_symbolic_alt` `AstraZeneca-NGS/VarDictJava#342` `<dup-N>` $\to$ `<DUP>`, `shift3_3prime_alleles` `AstraZeneca-NGS/VarDictJava#292`, `strict_region_bounds` `AstraZeneca-NGS/VarDictJava#369`, `suppress_pileup_sentinels` UB-1/UB-2, `live_duprate`, `preserve_mixed_sex_contigs`, `cigar_homopolymer_merge` `AstraZeneca-NGS/VarDictJava#402`, `eqx_cigar_read_length` SAM `=`/`X`, `preserve_discordant_svs` UB-5, `mark_dup_sv_inclusive_end` UB-6, `sv_lazy_mate_pileup`, `exact_binary_half_even`, `reconcile_vd_dp` `AstraZeneca-NGS/VarDictJava#92`/`AstraZeneca-NGS/VarDictJava#386`/`AstraZeneca-NGS/VarDictJava#400`, `coordinate_sorted_vars` UB-3/`AstraZeneca-NGS/VarDictJava#282`, `exact_35_overlap`, `exact_cigar_dlen_match`, `somatic_continue_after_bad_var` `joachimwolff/VarDictJava#4`/`clintval/vartovcf#139`, `adaptor_all_consensus_dirs` `AstraZeneca-NGS/VarDictJava#240`/`AstraZeneca-NGS/VarDict#119`, `canonical_sv_vcf_anchoring` `AstraZeneca-NGS/VarDictJava#398`/`clintval/vartovcf#192`, `paired_somatic_amplicon` `AstraZeneca-NGS/VarDictJava#378`, `cigar_strip_outer_hard_clips` `AstraZeneca-NGS/VarDictJava#341`/`AstraZeneca-NGS/VarDictJava#103`, `nonnegative_subtracted_means` `bcbio/bcbio-nextgen#1704`, `reconcile_strand_and_hq_sums` `AstraZeneca-NGS/VarDictJava#316`/`clintval/vartovcf#120`/`clintval/vartovcf#142`, `reconcile_rd_vd_dp` `AstraZeneca-NGS/VarDict#168`/`AstraZeneca-NGS/VarDictJava#323`/`clintval/vartovcf#102`, `sanitize_iupac_alt_alleles` `AstraZeneca-NGS/VarDictJava#267`/`AstraZeneca-NGS/VarDictJava#287`/`bcbio/bcbio-nextgen#3321`, `sv_respect_min_len` `AstraZeneca-NGS/VarDictJava#328`/`AstraZeneca-NGS/VarDict#157` including `< -L` (strict `< 32,768 bp`, max `32,767 bp`) explicit `REF`/`ALT` materialization (intra-contig `SA:Z` chaining requires `--preset hifi|ont`), `pileup_preserve_shifted_ref` `AstraZeneca-NGS/VarDictJava#330`, `recompute_vartype_after_adj_complex` `clintval/vartovcf#109`/`clintval/vartovcf#147`, `strict_vcf_ad_number_r` `clintval/vartovcf#101`/`AstraZeneca-NGS/VarDict#75`/`AstraZeneca-NGS/VarDict#76`/`EBIvariation/vcf-validator#99`, `omit_nonsv_vcf_end` `clintval/vartovcf#105`, `canonical_vcf_gt` `clintval/vartovcf#99`/`clintval/vartovcf#54`/`AstraZeneca-NGS/VarDictJava#344`/`AstraZeneca-NGS/VarDict#186`, `sclip_majority_count_first` `VariationUtils.java:90`, `mate_overlap_both_strands` `Clinical-Genomics/BALSAMIC#1396`/`AstraZeneca-NGS/VarDictJava#239`, `canonical_vcf_complex_left_align` `AstraZeneca-NGS/VarDictJava#264`/`mskcc/vcf2maf#279`, `somatic_reconcile_split_alleles` `clintval/vartovcf#191`/`clintval/vartovcf#195`, `adj_snv_full_sclip_match` `clintval/vartovcf#181`/`clintval/vartovcf#186`, `indel_only_shift3` `AstraZeneca-NGS/VarDictJava#263`/`clintval/vartovcf#117`, `somatic_loh_homozygous_alt` `SomaticPostProcessModule.java:221,238`, `mnp_exact_right_fold` `clintval/vartovcf#101`/`clintval/vartovcf#155`/`clintval/vartovcf#160`, `strict_unspanned_lgins_stitch` `VariationRealigner.java:1872-1960`/`AstraZeneca-NGS/VarDictJava#363`, `consensus_bam_compat` `palakpsheth/VarDictRust#96` `fgumi`/`fgbio` `cD`/`aD`/`bD`/`MI` + per-base `ad`/`bd`/`ae`/`be`/`cd`/`ce`/`ac`/`bc` + `DRAGEN` `XV`/`XW` + `UMI-tools` `UG` consensus-BAM/CRAM interop, `insertion_hicov_and_local_amp_dp` `ToVarsBuilder.java:395,551,868`, `mnp_cis_haplotype_phasing` `VariationRealigner.java:280-360`/`clintval/vartovcf#160`, `complex_indel_and_lgins_concordance` `VariationRealigner.java:903,2061`/`AstraZeneca-NGS/VarDictJava#363`, `spliced_overhang_and_homopolymer_filter` `CigarParser.java`/`AstraZeneca-NGS/VarDictJava#381`, `somatic_multiallelic_loh_rescue` `SomaticPostProcessModule.java:221,238`, `continuous_pstd_qstd` `clintval/vartovcf#140`/`AstraZeneca-NGS/VarDictJava#274`, `sv_downstream_vcf_interop` `palakpsheth/VarDictRust#160` VCFv4.2/v4.3 `SVLEN Number=A`, `<INS>`, and paired `SPLITREAD`/`SPANPAIR` SV/BND interop, `tile_span_100k` `100 kbp` dynamic-halo auto-tiling, `consensus_n_exempt_with_include_n` `palakpsheth/VarDictRust#190` keeping consensus-`'N'` `NM`/clipping exemption active under `-K`, `complex_non_conflicting_ref_depth` `palakpsheth/VarDictRust#188` coalesced per-tile non-conflicting `M_conflict` Complex/MNV reference-depth (`AD[0]`/`REFBIAS`/`BIAS`/`METH`) sweep, `pileup_left_align_sort_and_seam` `palakpsheth/VarDictRust#190` `-p` pileup `Switch 35` left-alignment, monotonic `Start` sorting, and split-tile seam dedup, `cigar_rescue_anchored_dual_sclip` `palakpsheth/VarDictRust#199`/`AstraZeneca-NGS/VarDictJava#362` anchored `>= 25 bp` & `>= 50%` bilateral soft-clip rescue, `cigar_mnv_no_plus5_qcliff` `palakpsheth/VarDictRust#199`/`CigarParser.java:417,460` removing the `+5.0` Phred cliff on *cis*-MNV extension, `somatic_is_noise_indel_strong` `palakpsheth/VarDictRust#199`/`SomaticPostProcessModule.java:359` promoting concrete non-symbolic `is_noise`-zeroed normal somatic indels/complex calls to `StrongSomatic`, `paired_pstd_respects_vcf_filter` `palakpsheth/VarDictRust#220` making paired somatic `pSTD` honor `--no-pstd-filter` / `--preset hifi|ont` while `--compat=vardictjava|v1.1|v1.2` retain upstream `var2vcf_paired.pl` behavior, `adjust_mnp_sclip_min_span_support` `palakpsheth/VarDictRust#240` truncating soft-clip consensus prefixes in `adjust_mnp` and `adj_snv` to majority-supported spans `sum(nt[k]) * 2 >= cnt` while `--compat=vardictjava|v1.1|v1.2|v1.3` retain full-span soft-clip consensus, `sv_filter_proper_pair_and_dovetail_dup` `palakpsheth/VarDictRust#231` (`#214` Group 1 pure bugfix) rejecting overlapping proper-pair and adapter-dovetail FR read-through alignments in `<DUP>` seeding while preserving outward RF / disjoint `bwa mem` `pes[RF]` `<DUP>`, and `sv_filter_weak_unpaired_split_inv` `palakpsheth/VarDictRust#231` (`#214` Group 2 threshold/hardening policy) requiring `min_reads + 3` floor or dynamic homology reciprocal opposite-breakpoint soft-clip / discordant pair support on weak unpaired split-only `<INV>` plus `scv.cnt >= minr` in `find_inv_sub_paths` [audit backlog `#245`], `hi_check_bounded_by_af` `palakpsheth/VarDictRust#231` Part 2 bounding single-sample `hi_check` by `AF`, `sv_filter_long_unpaired_split_inv` `palakpsheth/VarDictRust#231` Part 2 suppressing long-span unpaired split-only `<INV>` of any read count on paired short-read non-amplicon runs while preserving `Germline`, and `somatic_likely_requires_tumor_af_gt_normal` `palakpsheth/VarDictRust#246`/`#231` requiring finite `T_AF > N_AF` or `N_VD <= 1 && N_AF < 0.5` for `LikelySomatic`, and `sv_rescan_sink_guard` `palakpsheth/VarDictRust#229` guarding legacy `sv.rs` remote mate/endpoint re-scans against index sinks, and `homopolymer_indel_noise_model` `palakpsheth/VarDictRust#232` stratifying Del/Ins/GC homopolymer indel slippage with universal `vd2 >= 1` paired normal priors and uncapped `msi` saturation, and `hybrid_multi_platform` `palakpsheth/VarDictRust#261` enabling native multi-platform/hybrid calling via repeatable `--input` and tagged `-b` specs, and `soft_filter_pre_vcf_drops` `palakpsheth/VarDictRust#185` Gate G retaining clean post-realignment `is_good_var` drops as soft `FILTER=PreVcfDrop` records, and `orientation_bias_rc_deamination_coupling` `palakpsheth/VarDictRust#233` Part 2 coupling Watson-Crick `C>T <-> G>A` FFPE deamination priors in `NetAsym12` orientation bias), while explicit `--vcf-all-alleles` (`--all-alleles`, hidden alias `--vcfall`) resolves UB-7/`AstraZeneca-NGS/VarDictJava#65` multi-allelic collapsing (`var2vcf_*.pl -A`), `HotspotCatalog` (`--hotspot`, `Policy B`, `INFO/HOTSPOT`) rescues duplex-confirmed `VD >= 1` (`min_vd = 2` on simplex) and `AF >= 0.0005` hotspot alleles, `--orientation-bias` annotates `F1R2`/`F2R1`/`OBP`/`SOB` and filters low-AF FFPE/8-oxoG artifacts, `--noise-model` annotates `INFO/ERRP` and filters sub-ceiling polymer-stutter indels (`PolymerNoise`, enabled by default on `--preset hifi|ont|ultima`), `--methylation` annotates `FORMAT/METH` and `INFO/DMETH` from `MM:Z`/`ML:B:C`, `--amplicon-single-primer` (`-sp`) supports single-primer extension panels (`AstraZeneca-NGS/VarDictJava#303`), and `--preset wgs|somatic|wes|amplicon|ctdna|hifi|ont|ultima` calibrates short-read, ctDNA, Ultima UG100, and PacBio HiFi / ONT long-read workflows.
- **Deferred (`v2.0`) & Permanently Delegated Externally:** specification-gated calling heuristics (`AstraZeneca-NGS/VarDictJava#62` over-filtering / pre-VCF hard-drop audit, `VarDictRust#185`) and evaluating `--compat=off` as default + protected `release/v1.x` LTS branching (`VarDictRust#184`) target `v2.0` (undecoded `BamPreFilter`, 8-byte ASCII SWAR `find_mm5`/`find_mm3`, and `Switch 50` `tile_span_100k` landed in `v1.2+`), while raw UMI read collapsing (`fgumi`/`fgbio`/`UMI-tools`/`DRAGEN`), full-read gap-affine alignment (`minimap2`/`pbmm2`/`bwa-mem2`), tandem-repeat/VNTR genotyping (`TRGT`/`LongTR`/`sawfish`), and inter-chromosomal fusions/`BND`s (`Severus`/`Sniffles2`/`SAVANA`/`SvABA`/`Manta`) stay permanently delegated to external tools, as is extended VCF/gVCF conversion for MutSeqR workflows beyond upstream `var2vcf_*` parity (`clintval/vartovcf`: `--fill-gvcf`, `SITE_DP`/`DP_N`/`CONTEXT_3mer`, leaky-MNV repair, HTSJDK `AD` patching; `MutSeqR` consumes its gVCF). VarDictRust keeps only the calling, the upstream-parity `.var`/VCF surface, and a consumable `.var` contract; the sort-only pileup ordering option independent of `Switch 53`'s 3-prime shifts ships as `--pileup-sort` ([`VarDictRust#211`](https://github.com/palakpsheth/VarDictRust/issues/211)) and a vartovcf interop test remains planned ([`VarDictRust#213`](https://github.com/palakpsheth/VarDictRust/issues/213)). See [ROADMAP.md](ROADMAP.md) and [docs/upstream-bugs.md](docs/upstream-bugs.md).

---

## 12. Unsupported features error loudly
If a flag/mode isn't implemented: `return Err(VardictError::Unsupported("--foo not implemented in VarDictRust; use VarDictJava"))` (e.g., `-C`, `-Z`/`--downsample`, `-VS STRICT`, and `AstraZeneca-NGS/VarDictJava#378` paired `-b "tumor|normal"` + `-a` in default `--compat=vardictjava` VCF mode), reject unknown `--compat` targets with `VardictError::Unsupported`, and reject conflicting `--compat`/`--parity` flags with `VardictError::Parse`.
**Never** silently ignore a flag or emit wrong output.

---

## 13. Do NOT use these crates (hallucinated or unfit)
`genomicframe-core`, `rustalign-simd`, `ksw2rs`, `seqair`, `cyanea-align`.
Use: **noodles** (BAM/CRAM/FASTA/VCF/BGZF), **bio** + (later) **block-aligner** (alignment), **statrs** +
**fishers_exact** (stats), **rayon**, **clap**, **anyhow**/**thiserror**, **indexmap**.

---

## 14. Commands
**Setup (run once):** see [CONTRIBUTING.md](CONTRIBUTING.md) (Prerequisites) — rustup, miniconda, samtools, JDK, and reference-genome setup. Confirm every version prints before starting development.  
**Testing Hierarchy Details:** see [docs/testing/test-matrix-and-ci-audit.md](docs/testing/test-matrix-and-ci-audit.md) and [harness/README.md](harness/README.md).
```bash
# Build / test / lint / format — ALL must pass before any commit (zero warnings):
cargo fmt --all
cargo clippy --all-targets --all-features -- -D warnings
cargo test
cargo build --release

# Reference oracle (VarDictJava 1.8.3 via bioconda, env "vardict-oracle"):
bash harness/setup_oracle.sh
bash harness/run_oracle.sh <ref.fa> <bam|tumor.bam|normal.bam> <bed> <out.vcf> [sample]

# Differential testing (Acceptance gates — see harness/README.md):
# Tier 1 (Intermediate Table Parity): validates .var schema (36/38, 38/40, 55/61 cols), ratios, p-values
python3 harness/compare_var.py golden/<case>.var <ours.var>

# Tier 2 (Full VCF Parity): validates VCF coordinates, alleles, INFO/FORMAT tags, half-even float rounding
bash harness/compare.sh <ref> <bam|tumor.bam|normal.bam> <bed> [sample]

# Fast developer inner-loop gate (<30s):
bash harness/rgate.sh

# Slice big BAMs for the dev loop:
bash harness/slice.sh <in.bam> <chr:start-end> <out.bam>
```
**Pinned baseline reuse (never re-prove the same oracle twice):** VarDictJava is EOL/archived — its pin is immutable, so recorded java outputs are permanent goldens. vardictcpp stays on its pinned version; bump it only by deliberate decision (then regenerate cpp goldens). Reuse a baseline IFF inputs + flags + pin are identical, verified by sha manifest; otherwise rerun the oracle and store the new outputs + manifest entry (new tests run only their own cells, then append). Deterministic outputs gate; host-dependent measurements (wall/RSS) are recorded with host context, never gated across hosts.

## 15. Definition of done (every change)
1. `cargo fmt --all`, `cargo clippy --all-targets --all-features -- -D warnings`, `cargo test` all pass.
2. The relevant `harness/compare.sh` prints **MATCH** (or the named test passes). Pre-PR compound gate passes: `bash harness/pr_check.sh` (Tier A Per-PR Gate: workspace tests, 92-fixture Tier-1 corpus, `micro` + `s1a..s9` slices, 17-modality extended coverage `--no-record`, 18-slice multimodal suite `--no-record`, `perf_budget.py`, and `gitleaks`).
3. `golden/` updated if output legitimately changed (with provenance).
4. **Two-Tier Release Recertification Policy:** Normal feature/fix PRs run `bash harness/pr_check.sh` without rewriting `benchmarks/evidence/*.json`. When cutting a release (`release/vX.Y.Z`) or certifying a milestone baseline, run `bash harness/recertify.sh` to refresh all 15 non-scale `benchmarks/evidence/*.json` files, synchronize documentation SHA-256/fingerprint tables (`python3 harness/sync_evidence_docs.py`), and pass `bash harness/acceptance.sh` (8/8) under [docs/testing/test-matrix-and-ci-audit.md](docs/testing/test-matrix-and-ci-audit.md). Run `bash harness/scale_bench.sh` only when `engine_fingerprint.sh --perf` (`PERF_FP`) changed since `benchmarks/evidence/scale.json`.
5. The commit/PR states: **"validated vs VarDictJava 1.8.3, dataset `<name>`, cmd `<…>`"**.
6. `gitleaks protect --staged` (commit) / `gitleaks detect --source .` (push) clean.
7. The PR body completes `.github/pull_request_template.md`, which is authoritative on what may be skipped: engine-gate boxes are either run or marked **N/A with a one-line justification** under the template's docs/infra-only note (the same code-change filter the pre-push hook enforces).
8. **Mandatory Multi-Skill & Independent Review Gate:** Every PR must be reviewed and fixed through `/ponytail-review`, `/rust-router`, and `/pragmatic-rust-guidelines` before merge. Every PR must also complete at least one **independent review** (e.g. an external model/CLI review such as `opencode-go/muse-ember-1.1` or `opencode-go/subq-savant-1.5`, a human reviewer, or `copilot-pull-request-reviewer[bot]` when enabled on the account/repository). Never merge solely because CI checks are green while any requested PR review is pending or in progress. Every posted GitHub PR review comment must be refuted or fixed with an inline reply (`repos/<owner>/<repo>/pulls/<PR>/comments/<ID>/replies`) and every review thread must be resolved (`resolveReviewThread` GraphQL mutation) before squash-merging; for CLI/external-model reviews without GitHub inline threads, record findings and fix commits in the PR body or a PR comment before merging.
9. **Real-Data Empirical Grounding (`§0c`):** Any PR introducing or modifying calling, normalization, statistical, or performance rulings must validate its claims on real public sequencing BAMs/CRAMs and truth sets (`scratch/g4`), never on synthetic fixtures alone.
10. **Scholarly, Specification & Dataset Citations (`§15.10`):** Any PR introducing or modifying calling algorithms, statistical/noise/orientation models, file/tag specifications, curated variant catalogs, or benchmark datasets MUST synchronize DOI-verified primary scholarly, specification, and dataset citations across [`README.md`](README.md) (`## Attribution & Citation`), [`CITATION.cff`](CITATION.cff) (`abstract:` `CompatProfile` switch count + `references:`), [`docs/`](docs/), and [`paper/`](paper/README.md), strictly preserving `rewrites.bio` Principle 1 attribution primacy of [`Lai et al. 2016`](https://doi.org/10.1093/nar/gkw227) (`doi:10.1093/nar/gkw227`).
11. **Four-Quadrant Clinical Confusion-Matrix Monotonicity Ratchet (`§15.11`):** Every PR must pass the permanent two-tier 4-quadrant ratchet (`TP ↑=`, `FP ↓=`, `FN ↓=`, `TN ↑=`; `fp_hotspot_wt == 0` on 0% WT blanks; exact `==` on frozen tiers `vardictjava`/`v1.1`/`v1.2`/`v1.3`; one-way `--tighten` on active tiers `off`/`--preset *`): Tier-1 portable ratchet (`harness/confusion_ratchet.py --check-portable` via `harness/run_portable_invariants.sh`) and git anti-tamper guard (`harness/confusion_ratchet.py --verify-git-monotonic origin/main` via `harness/pr_check.sh` and CI Step 8), plus Tier-2 RWD clinical ratchet (`--check-rwd` via `harness/verify_public_data.py`, `harness/recertify.sh`, and `harness/acceptance.sh` Item 6).

## 16. Repo layout
```
crates/vardictrust-core/   engine library (all logic; #![forbid(unsafe_code)])
crates/vardictrust/    bin "vardictrust" (clap front-end → core)
harness/               compare.sh, compare_var.py, compare_vcf.py, slice.sh, run_oracle.sh, setup_oracle.sh
golden/                versioned oracle outputs (.vcf, .var) + PROVENANCE
benchmarks/            hardware, datasets, exact commands
VarDictJava/           the v1.8.3 reference (read-only; the source of truth for ports)
ROADMAP.md             --compat=vardictjava|v1.1|v1.2|off (CompatProfile) governance and architecture roadmap
```

## 17. Quick map: where things live in VarDictJava (for porting)
`src/main/java/com/astrazeneca/vardict/` — `modes/{Simple,Somatic,Amplicon,Splicing}Mode` (orchestration);
`modules/CigarModifier` (read-level CIGAR rewrite → `src/cigar/modify.rs`); `modules/CigarParser` (the pileup
engine → `src/cigar/parse.rs`); `modules/VariationRealigner` (→ `src/realign.rs`); `modules/ToVarsBuilder`
(variant finalization → `src/tovars.rs`); `modules/StructuralVariantsProcessor` (→ `src/sv.rs`);
`data/fishertest/{FisherExact,UnirootZeroIn}` (→ `src/stats/fisher.rs`); `postprocessmodules/*` (filter +
somatic STATUS → `src/postprocess/`); `printers/*` (→ `src/output/`); `variations/*` (→ `src/variations/`).
Somatic STATUS is computed in **Java** (`SomaticPostProcessModule.determinateType`), not Perl.

## 18. Commits
Atomic commits per task: `git add -A && git commit -m "<type>: <short desc>"`. Branch off `origin/main` (`git fetch origin && git checkout -b <type>/<slug> origin/main`); never push `main` directly (the pre-push hook blocks it) — merge via a PR opened with `gh`, with the PR template filled, `/ponytail-review` + `/rust-router` + `/pragmatic-rust-guidelines` completed, and an independent review (e.g. `opencode-go/muse-ember-1.1`, `opencode-go/subq-savant-1.5`, human reviewer, or `copilot-pull-request-reviewer[bot]` when available) completed with any posted PR comments replied to inline and threads resolved (`resolveReviewThread`) per §15.8. Run `bash harness/setup_hooks.sh` once per clone so the repo-managed hooks are active. Full gate semantics live in [CONTRIBUTING.md](CONTRIBUTING.md) §§5–6 and `harness/pr_check.sh` (6 stages).
Never commit secrets, **data** (BAM/CRAM/FASTA/VCF beyond the tiny `golden/` fixtures), `target/`, conda envs, or ephemeral agent scratch/planning trees (e.g. `docs/superpowers/` — agent plans belong in the external `<appDataDir>/brain/<conversation-id>` artifact store; see `.gitignore`). **Do** commit `Cargo.lock` (this is an application workspace). MIT-licensed, open-source project. Do not include `Co-Authored-By` commit trailers; machine assistance and AI tool participation are disclosed transparently in [README.md](README.md) and [CITATION.cff](CITATION.cff).

<a id="19-repository-specific-agent-skills"></a>
## 19. Repository-Specific Agent Skills (`.agents/skills/`)
Specialized workflow skills live under `.agents/skills/<name>/SKILL.md` (validated by `harness/tests/test_bioconda_recipe.py`):
- **[`vardictrust-issue`](.agents/skills/vardictrust-issue/SKILL.md):** Filing, triaging, reproducing, or auditing GitHub issues (default `--compat=vardictjava` parity/robustness vs `v1.1+ --compat=off` `CompatProfile` classification, `harness/slice.sh` minimal slices, and `compare.sh` oracle receipts).
- **[`vardictrust-pr`](.agents/skills/vardictrust-pr/SKILL.md):** Opening, updating, reviewing, recertifying (`harness/recertify.sh`), or squash-merging pull requests, completing `.github/pull_request_template.md`, and replying inline to review comments.
- **[`vardictrust-profiling`](.agents/skills/vardictrust-profiling/SKILL.md):** Profiling CPU (`profile-cpu`), jemalloc heap (`profile-heap`), or DHAT allocation churn (`profile-dhat`) via `harness/profile.sh` and `harness/profile_catalog.py` ([`references/rust-profiling-api.md`](.agents/skills/vardictrust-profiling/references/rust-profiling-api.md)).
- **[`vardictrust-release`](.agents/skills/vardictrust-release/SKILL.md):** Multi-channel release engineering across GitHub Releases (`cargo-dist` SLSA Level 3), Crates.io, Bioconda, Nextflow `nf-core/modules`, and ReadTheDocs ([`scripts/check_release_consistency.py`](.agents/skills/vardictrust-release/scripts/check_release_consistency.py) and [`references/version-surface-map.md`](.agents/skills/vardictrust-release/references/version-surface-map.md)).

**Agent Discovery:** `.agents/skills/` is committed in-tree and auto-discovered natively by Gemini CLI, OpenAI Codex, GitHub Copilot, Cursor, and OpenCode.
