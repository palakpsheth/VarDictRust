#!/usr/bin/env python3
"""Seed the persistent cargo-fuzz corpus from real v120 fixture reads.

Every seed is assembled from verbatim `REF` / `SAM` records in
`fixtures/v120/v120_real_loci.tsv.gz` (`AGENTS.md §0c`), never synthetic
sequence. Files that already exist are left untouched, so a campaign resumes
from (and grows) the same corpus instead of restarting. `--prune` caps each
target's corpus by file count/bytes (newest by mtime kept first) so campaigns
cannot grow it without bound.

Usage: python3 crates/vardictrust-core/fuzz/seed_corpus.py [CORPUS_ROOT] [--prune]
       (default CORPUS_ROOT: scratch/fuzz-corpus, same as harness/run_deep_fuzz.sh)
       Reset the persistent corpus with: rm -rf scratch/fuzz-corpus
"""

from __future__ import annotations

import argparse
import gzip
import pathlib
import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
FIXTURE = REPO_ROOT / "fixtures" / "v120" / "v120_real_loci.tsv.gz"

# Per-target caps for --prune; libFuzzer corpora keep their value in the newest
# entries, so older ones are dropped first.
DEFAULT_MAX_CORPUS_FILES = 2048
DEFAULT_MAX_CORPUS_BYTES = 64 * 1024 * 1024


def load_v120() -> tuple[dict[str, str], list[tuple[str, str, int, str, str]]]:
    """Load `REF` windows and `SAM` reads from the v120 provenance fixture.

    Returns `(refs, reads)` where `refs` maps locus name to reference sequence
    and each read is `(rname, qname, pos, SEQ, QUAL)`.
    """
    refs: dict[str, str] = {}
    reads: list[tuple[str, str, int, str, str]] = []
    with gzip.open(FIXTURE, "rt", encoding="utf-8") as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if cols[0] == "REF" and len(cols) >= 6:
                refs.setdefault(cols[1], cols[5])
            elif cols[0] == "SAM" and len(cols) >= 13:
                # SAM <sample> <qname> <flag> <rname> <pos> <mapq> <cigar>
                #     <rnext> <pnext> <tlen> <SEQ> <QUAL>
                reads.append((cols[4], cols[2], int(cols[5]), cols[11], cols[12]))
    return refs, reads


def write_seed(path: pathlib.Path, data: bytes) -> None:
    if not path.exists():
        path.write_bytes(data)


def prune_corpus(
    corpus_root: pathlib.Path,
    max_files: int = DEFAULT_MAX_CORPUS_FILES,
    max_bytes: int = DEFAULT_MAX_CORPUS_BYTES,
) -> list[pathlib.Path]:
    """Cap every target corpus under `corpus_root`, keeping newest files first.

    Returns the removed paths. Each immediate subdirectory (a fuzz target) is
    pruned independently by mtime, so one busy target cannot evict another's
    corpus.
    """
    removed: list[pathlib.Path] = []
    if not corpus_root.is_dir():
        return removed
    for target_dir in sorted(p for p in corpus_root.iterdir() if p.is_dir()):
        files = sorted(
            (p for p in target_dir.rglob("*") if p.is_file()),
            key=lambda p: (p.stat().st_mtime, str(p)),
            reverse=True,
        )
        kept_bytes = 0
        for idx, path in enumerate(files):
            size = path.stat().st_size
            if idx >= max_files or kept_bytes + size > max_bytes:
                path.unlink()
                removed.append(path)
            else:
                kept_bytes += size
    return removed


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Seed (and optionally prune) the persistent cargo-fuzz corpus."
    )
    parser.add_argument(
        "corpus_root",
        nargs="?",
        type=pathlib.Path,
        default=REPO_ROOT / "scratch" / "fuzz-corpus",
        help="Persistent corpus root (default: scratch/fuzz-corpus)",
    )
    parser.add_argument(
        "--prune",
        action="store_true",
        help="Prune each target corpus to the caps before seeding",
    )
    parser.add_argument(
        "--max-files",
        type=int,
        default=DEFAULT_MAX_CORPUS_FILES,
        help=f"Max corpus files kept per target (default: {DEFAULT_MAX_CORPUS_FILES})",
    )
    parser.add_argument(
        "--max-bytes",
        type=int,
        default=DEFAULT_MAX_CORPUS_BYTES,
        help=f"Max corpus bytes kept per target (default: {DEFAULT_MAX_CORPUS_BYTES})",
    )
    args = parser.parse_args(argv)
    corpus_root = args.corpus_root
    if args.prune:
        removed = prune_corpus(corpus_root, args.max_files, args.max_bytes)
        print(
            f"[seed-corpus] Pruned {len(removed)} stale corpus file(s) under {corpus_root}"
        )
    refs, reads = load_v120()
    if not refs or not reads:
        print(f"ERROR: no REF/SAM records in {FIXTURE}", file=sys.stderr)
        return 1
    # Verbatim real reference window + verbatim real read (SEQ/QUAL).
    ref_name = next((name for name, s in refs.items() if len(s) >= 1024), None)
    if ref_name is None:
        print(f"ERROR: no REF window >= 1024 bp in {FIXTURE}", file=sys.stderr)
        return 1
    ref = refs[ref_name]
    rname, _, pos, seq, qual = reads[0]
    n = min(len(ref), len(seq))

    # fuzz_bed_parser: [data[0] preset/extension/z] [column selector] [BED payload].
    bed = corpus_root / "fuzz_bed_parser"
    bed.mkdir(parents=True, exist_ok=True)
    write_seed(
        bed / "seed_v120_4col",
        bytes([0, 3, 0x10, 2])
        + f"{rname}\t{pos - 1}\t{pos + n}\t{ref_name}\t0\t+\n".encode(),
    )
    write_seed(
        bed / "seed_v120_default_columns",
        bytes([0])
        + (
            f"x\tx\t{rname}\t0\t+\tx\t{pos}\t{pos + n}\tx\t{pos}\t{pos + n}\t{ref_name}\n"
        ).encode(),
    )
    # Malformed amplicon row (end < start): known Java-parity quirk - the parser
    # accepts it exactly like VarDictJava's RegionBuilder, and the Region tiles
    # to nothing downstream.
    write_seed(
        bed / "seed_amp_inverted",
        # Even second byte: the fuzzer takes the default-column amplicon path
        # (odd would divert the payload into the custom-column branch).
        bytes([14, 10]) + b"chr1\t100\t50\tGENE\t0\t+\t60\t70\n",
    )

    # fuzz_modify_cigar: [pos u16] [max_rl] [compat << 5 | offset] [mask x8]
    #                    [REF third] [SEQ third] [QUAL third].
    mc = corpus_root / "fuzz_modify_cigar"
    mc.mkdir(parents=True, exist_ok=True)
    header = bytes([0x10, 0x00, 0xFF, 0x05]) + bytes(8)
    write_seed(
        mc / "seed_v120_read",
        header + ref[:n].encode() + seq[:n].encode() + qual[:n].encode(),
    )
    zero_op_qual = bytearray(qual[:n].encode())
    zero_op_qual[0] = 0  # pass 1 builds a 0-length op -> modify_cigar rejects it
    write_seed(
        mc / "seed_err_zero_len_op",
        header + ref[:n].encode() + seq[:n].encode() + bytes(zero_op_qual),
    )

    # fuzz_realign: [mode] [indel_len] [pos u16] [mask x8] [seq5 | seq3].
    rl = corpus_root / "fuzz_realign"
    rl.mkdir(parents=True, exist_ok=True)
    realign_header = bytes([0x00, 0x04, 0x40, 0x00]) + bytes(8)
    write_seed(rl / "seed_v120_read", realign_header + seq.encode())
    write_seed(rl / "seed_v120_ref_long", realign_header + ref[:500].encode())

    # fuzz_parse_and_realign: 19-byte header (span 512, start 1, realign) + payload.
    pr = corpus_root / "fuzz_parse_and_realign"
    pr.mkdir(parents=True, exist_ok=True)
    header19 = bytes(
        [0x04, 0xFF, 0x01, 0x00, 0x00, 0x64, 0x00, 0x02, 0x00, 0x00, 0x00]
    ) + bytes(8)
    write_seed(pr / "seed_v120_ref_read", header19 + ref[:512].encode() + seq.encode())

    print(f"[seed-corpus] Seeded {corpus_root} from {FIXTURE.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
