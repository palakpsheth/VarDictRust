#!/usr/bin/env python3
"""Seed the persistent cargo-fuzz corpus from real v120 fixture reads.

Every seed is assembled from verbatim `REF` / `SAM` records in
`fixtures/v120/v120_real_loci.tsv.gz` (`AGENTS.md §0c`), never synthetic
sequence. Files that already exist are left untouched, so a campaign resumes
from (and grows) the same corpus instead of restarting.

Usage: python3 crates/vardictrust-core/fuzz/seed_corpus.py [CORPUS_ROOT]
       (default CORPUS_ROOT: scratch/fuzz-corpus, same as harness/run_deep_fuzz.sh)
"""

from __future__ import annotations

import gzip
import pathlib
import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
FIXTURE = REPO_ROOT / "fixtures" / "v120" / "v120_real_loci.tsv.gz"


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


def main() -> int:
    corpus_root = (
        pathlib.Path(sys.argv[1])
        if len(sys.argv) > 1
        else (REPO_ROOT / "scratch" / "fuzz-corpus")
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
