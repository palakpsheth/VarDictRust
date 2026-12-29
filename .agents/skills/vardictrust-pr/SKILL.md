---
name: vardictrust-pr
description: Use when opening, updating, reviewing, recertifying, or merging pull requests in VarDictRust, filling .github/pull_request_template.md, or replying inline to automated and human code review threads.
---

# VarDictRust Pull Request Lifecycle & Governance (`vardictrust-pr`)

## Overview

Every change to `VarDictRust` lands via a feature branch off `origin/main` and a pull request completing `.github/pull_request_template.md` (`AGENTS.md` §§0, 0b, 0c, 14, 15, 18). Direct pushes to `main` are blocked by `.githooks/pre-push`.

**Core principle:** Evidence before completion (`AGENTS.md` §0), Class-0 integrity (`AGENTS.md` §0b), and real-data empirical grounding (`AGENTS.md` §0c). Every calling, normalization, statistical, or performance finding and autonomous ruling must be validated on real public sequencing BAMs/CRAMs and truth callsets (`scratch/g4`: GIAB `HG002`/`CMRG`/`HG008`, FDA `SEQC2`, `COLO829`, `Wave-4`), never on synthetic micro-BAMs or theory alone. Never hand-edit `benchmarks/evidence/*.json`, never relax `--eps` or `--cols`, never regress default `--compat=vardictjava` parity, and never mark engine checkboxes `N/A` when engine, `Cargo.*`, `harness/`, or workflow files change.

---

## Quick Reference: Code-Change Filter & Required Gates

`.githooks/pre-push` inspects `git diff --name-only` against `\.rs$|Cargo\.(toml|lock)$|crates/|harness/|\.github/|\.githooks/|\.agents/|fixtures/|golden/|benchmarks/evidence/|deny\.toml|\.cargo/|packaging/|\.gitleaks|\.pre-commit-config\.yaml|zensical\.toml|mkdocs\.yml|\.readthedocs\.yaml`:

| PR Scope | `.githooks/pre-push` Classification | `engine_fingerprint.sh` (`FP` / `PERF_FP`) | Required Verification & PR Template Policy |
| :--- | :--- | :--- | :--- |
| Docs/Wiki only (`docs/`, `wiki/`, `README.md`) | Docs/infra-only (`CODE_CHANGES` empty) | Unchanged | `cargo fmt`, `cargo clippy`, `bash harness/run_self_tests.sh`, `zensical build --clean --strict`. Engine checkboxes in `.github/pull_request_template.md` may be marked `N/A` with a 1-line justification. |
| Feature, Bugfix, Harness, Packaging, Config, Workflow, or Skill PR (`CODE_CHANGES` match: `*.rs`, `Cargo.*`, `crates/`, `harness/`, `.github/`, `.githooks/`, `.agents/`, `fixtures/`, `golden/`, `benchmarks/evidence/`, `deny.toml`, `.cargo/`, `packaging/`, `.gitleaks*`, `.pre-commit-config.yaml`, `zensical.toml`, `mkdocs.yml`, `.readthedocs.yaml`) | `CODE_CHANGES` non-empty | Unchanged or Changed | **Tier A Per-PR Gate (`<25s`):** Run `bash harness/pr_check.sh` (6/6: workspace tests, 92-fixture corpus, `micro` + `s1a..s9`, `run_extended_coverage.sh --no-record`, `run_portable_invariants.sh`, `run_multimodal_slices.sh --no-record`, `perf_budget.py`, `gitleaks` + `cargo deny` + `cargo audit`). Do **not** rewrite `benchmarks/evidence/*.json` on normal PRs; mark the Release Recertification checkbox `N/A — deferred to release cut per two-tier testing policy`. |
| Release Branch (`release/vX.Y.Z`) or Milestone Certification PR | `CODE_CHANGES` non-empty | Certified at `HEAD` | **Tier B Release Gate:** Run `bash harness/recertify.sh` (which refreshes all 15 non-scale `benchmarks/evidence/*.json` files, runs `python3 harness/sync_evidence_docs.py`, and executes `bash harness/acceptance.sh` 8/8) + `bash harness/pr_check.sh` (6/6). (`scale_bench.sh` runs only if `PERF_FP` changed since `scale.json`.) |

---

## End-to-End Pull Request Workflow

### 1. Branch & Hook Initialization
```bash
bash harness/setup_hooks.sh
git fetch origin
git checkout -b <type>/<slug> origin/main
```
- Allowed `<type>` prefixes: `feat`, `fix`, `perf`, `refactor`, `test`, `docs`, `chore`, `release`.
- **Commit hygiene (`AGENTS.md` §18):** Atomic commits (`git commit -m "<type>: <short desc>"`). **Never** include `Co-Authored-By` trailers.
- **Validation statement (`AGENTS.md` §15.5):** Engine commits/PRs must state:
  `validated vs VarDictJava 1.8.3, dataset <name>, cmd <…>` (and include targeted `--compat=v1.1|v1.2|v1.3|off` diff-confinement tests in `engine_behavior.rs` / `robustness.rs` when modifying `CompatProfile` paths).
- **Scholarly, specification & dataset citations (`AGENTS.md` §15.10):** Whenever a PR adds or modifies algorithms, statistical/noise/orientation models, SAM/VCF specifications, curated catalogs, or benchmark datasets, synchronize DOI-verified citations across `README.md`, `CITATION.cff`, `docs/`, and `paper/` while keeping `Lai et al. 2016` (`doi:10.1093/nar/gkw227`) first and primary.

### 2. Pre-PR Verification Sequence
Commit your changes first, then run:
```bash
# 1. Run all 43 harness self-tests, release/citation consistency guard, and strict Zensical build check
bash harness/run_self_tests.sh
python3 .agents/skills/vardictrust-release/scripts/check_release_consistency.py --phase pre-tag --verify-cargo-list
python3 harness/prepare_docs_site.py && zensical build --clean --strict && rm -rf .docs_staged site .cache

# 2. Tier A (Every PR): Run 6-stage pre-PR compound gate (<25s, --no-record on Tier-2 suites)
bash harness/pr_check.sh

# 3. Tier B (Release branch release/vX.Y.Z or milestone certification ONLY):
# bash harness/recertify.sh
```

### 3. Push & Open Pull Request (`gh pr create`)
Complete every section of `.github/pull_request_template.md` (store ephemeral PR/squash bodies in your agent scratch directory or outside the repo tree, and set `GH_PROMPT_DISABLED=1 GH_PAGER=cat` for non-interactive safety):
```bash
git push -u origin <type>/<slug>
GH_PROMPT_DISABLED=1 GH_PAGER=cat gh pr create --repo palakpsheth/VarDictRust \
  --base main \
  --head <type>/<slug> \
  --title "<type>(<scope>): <concise summary>" \
  --body-file /tmp/pr_body.md
```

### 4. Mandatory Multi-Skill Review, Independent Review & Thread Resolution (`AGENTS.md` §15.8)
Every PR in `VarDictRust` **must** complete both the multi-skill review gate and an **independent review** gate before merging:
1. **Run Multi-Skill Review (`/ponytail-review`, `/rust-router`, and `/pragmatic-rust-guidelines`):**
   Audit `git diff origin/main...HEAD` through all three skills (`/ponytail-review`, `/rust-router`, and `/pragmatic-rust-guidelines`) and fix all findings using Red/Green TDD before merging.
2. **Complete & Wait for Independent Review (e.g. `opencode-go/muse-ember-1.1`, `opencode-go/subq-savant-1.5`, Human Reviewer, or `copilot-pull-request-reviewer[bot]` When Available):**
   Run at least one independent external review — for example via `opencode-go/muse-ember-1.1`, `opencode-go/subq-savant-1.5`, a human reviewer, or `copilot-pull-request-reviewer[bot]` when enabled on the account/repository. **Never** merge a PR solely because CI checks are green while any requested PR reviewer is still pending. For CLI/external-model reviews without GitHub inline threads, record findings and fix commits in the PR body or a PR comment. When GitHub reviewers are requested, poll non-interactively (`GH_PROMPT_DISABLED=1 GH_PAGER=cat`, never `gh pr view` or `gh pr checks --watch`) until `requested_reviewers` clears and reviews post:
   ```bash
   gh api repos/palakpsheth/VarDictRust/pulls/<PR>/requested_reviewers \
     --jq '.users[].login'
   gh api --paginate repos/palakpsheth/VarDictRust/pulls/<PR>/reviews \
     --jq '.[] | {id: .id, user: .user.login, state: .state, commit_id: .commit_id}'
   gh api --paginate repos/palakpsheth/VarDictRust/pulls/<PR>/comments \
     --jq '.[] | {id: .id, path: .path, line: .line, user: .user.login, body: .body}'
   ```
3. **Refute or Fix, Reply Inline, and Resolve Every Review Thread (`resolveReviewThread`):**
   Verify each review comment technically. Fix valid findings (or refute invalid ones with code/oracle evidence), push and re-verify gates, reply **inline** to each comment ID, and resolve every review thread via GraphQL before merging:
   ```bash
   # Reply inline to each review comment:
   gh api -X POST repos/palakpsheth/VarDictRust/pulls/<PR>/comments/<COMMENT_ID>/replies \
     -f body="Fixed in \`<commit-sha>\` — <concise technical explanation and verification receipt>."

   # Query all review thread node IDs with GraphQL cursor pagination and resolve each thread:
   gh api graphql --paginate -f query='
     query($pr: Int!, $endCursor: String) {
       repository(owner: "palakpsheth", name: "VarDictRust") {
         pullRequest(number: $pr) {
           reviewThreads(first: 100, after: $endCursor) {
             pageInfo { hasNextPage endCursor }
             nodes { id isResolved comments(first: 1) { nodes { databaseId path } } }
           }
         }
       }
     }' -F pr=<PR>

   gh api graphql -f query='
     mutation($threadId: ID!) {
       resolveReviewThread(input: {threadId: $threadId}) {
         thread { id isResolved }
       }
     }' -f threadId="<THREAD_NODE_ID>"
   ```
4. **Confirm All CI Check-Runs Green & Zero Unresolved Threads Before Squash-Merging Explicitly:**
   Always pass `--subject` and `--body-file` (containing `validated vs VarDictJava 1.8.3, ...` and **zero** `Co-Authored-By` trailers) so GitHub never concatenates intermediate branch subjects or injects trailer lines:
   ```bash
   gh api --paginate repos/palakpsheth/VarDictRust/commits/<HEAD_SHA>/check-runs \
     --jq '.check_runs[] | {name: .name, status: .status, conclusion: .conclusion}'
   GH_PROMPT_DISABLED=1 GH_PAGER=cat gh pr merge <PR> --repo palakpsheth/VarDictRust --squash --delete-branch \
     --subject "<type>(<scope>): <concise summary> (#<PR>)" \
     --body-file /tmp/squash_body.md
   # If `gh pr edit` or `gh pr merge` fails on GitHub's deprecated classic `projectCards` GraphQL query,
   # merge via the REST API with explicit `commit_title` and `commit_message` instead:
   # gh api -X PUT repos/palakpsheth/VarDictRust/pulls/<PR>/merge \
   #   -f merge_method=squash \
   #   -f commit_title="<type>(<scope>): <concise summary> (#<PR>)" \
   #   -F commit_message=@/tmp/squash_body.md
   ```

---

## Rationalization Counter-Table

| Excuse / Rationalization | Reality / Mandatory Action |
| :--- | :--- |
| "My synthetic unit test in `engine_behavior.rs` passed, so my calling, normalization, statistical, or performance ruling is proven." | **Forbidden (`AGENTS.md` §0c).** Synthetic fixtures lock in minimal regressions *after* empirical validation; every scientific finding or ruling must first be tested against real public sequencing BAMs/CRAMs and truth callsets (`scratch/g4`: GIAB, SEQC2, COLO829, Wave-4) via read-level inspection and `rtg vcfeval` / `bcftools norm`. |
| "Only a comment or variable name changed in `crates/`; I'll manually update `engine_fingerprint` in `benchmarks/evidence/*.json`." | **Class-0 Integrity Violation (`AGENTS.md` §0b).** Never hand-edit `benchmarks/evidence/*.json`. Routine feature/bugfix PRs run `bash harness/pr_check.sh` (`<25s`, `--no-record`) without touching `benchmarks/evidence/*.json`; release certification PRs (`release/vX.Y.Z`) run `bash harness/recertify.sh`. |
| "I only bumped `Cargo.toml` and `harness/tests/*`, so I'll mark the engine checkboxes `N/A` in the PR body." | `.githooks/pre-push` classifies `Cargo.*` and `harness/` as `CODE_CHANGES`. Run `bash harness/pr_check.sh` (6/6) and check `[x]` the Tier A engine checkboxes (marking the Tier B Release Recertification checkbox `N/A — deferred to release cut per two-tier testing policy` on routine PRs, or running `recertify.sh` + `acceptance.sh` on `release/vX.Y.Z` PRs). |
| "I'll post one top-level PR comment instead of replying to each inline review comment." | Reply directly to each inline review thread (`/pulls/<PR>/comments/<id>/replies`) and resolve every review thread via `resolveReviewThread` so reviewers and auditors can trace every resolution. |
| "All GitHub Actions CI checks are green, so I can merge right away without waiting for an independent review or running the review skills." | **Forbidden (`AGENTS.md` §15.8).** Every PR must run `/ponytail-review`, `/rust-router`, and `/pragmatic-rust-guidelines`, complete an independent review (e.g. `opencode-go/muse-ember-1.1`, `opencode-go/subq-savant-1.5`, human reviewer, or `copilot-pull-request-reviewer[bot]` when available), refute/fix + reply inline to every GitHub PR comment, and resolve all review threads (`resolveReviewThread`) before squash-merging. |
| "I cited the paper in a Rust doc-comment, so `CITATION.cff`, `README.md`, `docs/`, and `paper/` can wait until the next release." | **Forbidden (`AGENTS.md` §15.10).** Every PR introducing or modifying algorithms, models, specifications, curated catalogs, or benchmark datasets must synchronize DOI-verified citations across `README.md`, `CITATION.cff` (`abstract:` switch count + `references:`), `docs/`, and `paper/` before merge, preserving `Lai et al. 2016` (`doi:10.1093/nar/gkw227`) attribution primacy. |

## Red Flags — STOP Immediately If You Catch Yourself

- Editing any file under `benchmarks/evidence/*.json` or `golden/` by hand.
- Adding `unwrap()`, `expect()`, `panic!()`, `unreachable!()`, or `unsafe` in `crates/vardictrust-core/src/**` outside `#[cfg(test)]`.
- Including `Co-Authored-By` trailers in commit messages or squash-merge descriptions.
- Pushing binary genomic files (`.bam`, `.cram`, `.fa`, `.vcf` outside `golden/`), `target/`, `.docs_staged/`, `site/`, or `.cache/`.
