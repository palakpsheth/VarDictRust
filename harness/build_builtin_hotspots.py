#!/usr/bin/env python3
"""Build reproducible dual-assembly (GRCh38 + GRCh37) built-in somatic hotspot catalog.

Generates `crates/vardictrust-core/src/hotspot_builtin.rs` from 6 peer-reviewed
open-data cancer/CHIP mutation resources, scrubs theoretical non-coding codon
expansions, silent `p.X=X` synonymous substitutions, ClinVar Benign/Likely-benign
entries, and common polymorphisms (`AF_popmax >= 0.01`), applies parsimonious
5' left-alignment (Tan et al., Bioinformatics 2015, doi:10.1093/bioinformatics/btv112),
and verifies 100% of emitted `REF` alleles against both local GRCh38 (`GRCh38.d1.vd1.fa`)
and local GRCh37 (`human_g1k_v37.fasta`) FASTA files.

Curated Sources, DOIs, and Licenses:
  1. MSK CancerHotspots v2 (`SRC_CANCER_HOTSPOTS = 0x01`)
     - Chang MT et al., Nat. Biotechnol. 2016 (doi:10.1038/nbt.3391)
     - Chang MT et al., Cancer Discov. 2018 (doi:10.1158/2159-8290.CD-17-0321)
     - URL: https://www.cancerhotspots.org/files/hotspots_v2.xls
     - Transcript map: https://www.cancerhotspots.org/api/hotspots/single
     - Data License: Open Data Commons Open Database License (ODbL v1.0)
  2. 3D-Hotspots (`SRC_HOTSPOTS_3D = 0x02`)
     - Gao J et al., Genome Med. 2017 (doi:10.1186/s13073-016-0393-x)
     - URL: https://www.3dhotspots.org/files/3d_hotspots.xls
     - Transcript map: https://www.3dhotspots.org/api/hotspots/single
     - Data License: Open Data Commons Open Database License (ODbL v1.0)
  3. CIViC — Clinical Interpretation of Variants in Cancer (`SRC_CIVIC = 0x04`)
     - Griffith M et al., Nat. Genet. 2017 (doi:10.1038/ng.3774)
     - URL: https://civicdb.org/downloads/nightly/nightly-civic_accepted.vcf
     - Data License: CC0 1.0 Universal (Public Domain Dedication)
  4. NCBI ClinVar Somatic (`ONC` / `SCI`, `SRC_CLINVAR = 0x08`)
     - Landrum MJ et al., Nucleic Acids Res. 2020 (doi:10.1093/nar/gkz972)
     - URLs: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
             https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz
     - Data License: Public Domain (US Government work)
  5. DoCM — Database of Curated Mutations (`SRC_DOCM = 0x10`)
     - Ainscough BJ et al., Nat. Methods 2016 (doi:10.1038/nmeth.4000)
     - URLs: https://raw.githubusercontent.com/griffithlab/docm/master/data/variants.vcf.gz
             https://raw.githubusercontent.com/griffithlab/docm/master/data/variants.tsv.gz
     - Data License: CC BY 4.0
  6. Clonal Hematopoiesis — CHIP (`SRC_CHIP = 0x20`)
     - Jaiswal S et al., N. Engl. J. Med. 2014 (doi:10.1056/NEJMoa1408617)
     - Bick AG et al., Nature 2020 (doi:10.1038/s41586-020-2819-2)
     - Curated whitelist encoding: Vlasschaert C et al., Blood 2023
       (doi:10.1182/blood.2022018825; briansha/Annovar_Whitelist_Filter_WDL)
     - URL: https://raw.githubusercontent.com/briansha/Annovar_Whitelist_Filter_WDL/main/whitelist_filter_20230531.zip
     - License: MIT License

Reference Transcript & Liftover Resources (Open / Public Domain):
  - UCSC GENCODE v19 (`wgEncodeGencodeCompV19.txt.gz`, GRCh37)
  - UCSC GENCODE v46 (`wgEncodeGencodeCompV46.txt.gz`, GRCh38)
  - UCSC LiftOver chains (`hg19ToHg38.over.chain.gz`, `hg38ToHg19.over.chain.gz`)

Usage:
  python3 harness/build_builtin_hotspots.py [--download] [--check] \\
      [--cache-dir scratch/g4/v120/raw/hotspots] \\
      [--grch38-fa scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa] \\
      [--grch37-fa scratch/g4/ref/grch37/human_g1k_v37.fasta] \\
      [--out crates/vardictrust-core/src/hotspot_builtin.rs]
"""

from __future__ import annotations

import argparse
import bisect
from collections import Counter, defaultdict
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import struct
import sys
import urllib.request
import zipfile

# Source & lineage bitmask flags matching `hotspot_builtin.rs`
SRC_CANCER_HOTSPOTS = 1 << 0  # 0x01 MSK CancerHotspots v2
SRC_HOTSPOTS_3D = 1 << 1      # 0x02 3D-Hotspots
SRC_CIVIC = 1 << 2            # 0x04 CIViC (CC0)
SRC_CLINVAR = 1 << 3          # 0x08 NCBI ClinVar ONC/SCI (Public Domain)
SRC_DOCM = 1 << 4             # 0x10 DoCM (CC BY 4.0)
SRC_CHIP = 1 << 5             # 0x20 Clonal Hematopoiesis (CHIP)
SRC_NON_CHIP_MASK = (
    SRC_CANCER_HOTSPOTS | SRC_HOTSPOTS_3D | SRC_CIVIC | SRC_CLINVAR | SRC_DOCM
)
LINEAGE_SOLID = 1 << 6        # 0x40 Solid-tumor catalog (--hotspot=builtin-solid)
LINEAGE_HEME = 1 << 7         # 0x80 Hematologic / myeloid / CHIP catalog (--hotspot=builtin-heme)

# Hematologic / myeloid / lymphoid / CHIP-restricted genes tagged strictly `LINEAGE_HEME` (`0x80`)
# so `--hotspot=builtin-solid` never rescues background WBC CHIP clones on solid-tumor cfDNA.
HEME_RESTRICTED_GENES: frozenset[str] = frozenset({
    "DNMT3A", "TET2", "ASXL1", "ASXL2", "JAK2", "JAK3", "SF3B1", "SRSF2", "U2AF1", "U2AF2",
    "ZRSR2", "PPM1D", "CALR", "MPL", "NPM1", "FLT3", "CEBPA", "RUNX1", "CSF3R", "CSF1R",
    "ETNK1", "SETBP1", "CBL", "CBLB", "BCOR", "BCORL1", "CUX1", "ETV6", "GATA1", "GATA2",
    "IKZF1", "IKZF2", "IKZF3", "PHF6", "PRPF8", "PRPF40B", "SF1", "SF3A1", "LUC7L2", "SH2B3",
    "BRCC3", "YLPM1", "ZBTB33", "SRCAP", "ABL1", "BCL2", "PLCG2", "CD79B", "CXCR4", "IL7R",
    "STAT5B", "CARD11", "DDX41", "PAX5", "MECOM", "KLF2", "MEF2B", "GNB1", "GNA13", "EED",
})

# Shared pan-cancer + hematologic driver genes tagged `LINEAGE_SOLID | LINEAGE_HEME` (`0xC0`).
SHARED_PANCANCER_HEME_GENES: frozenset[str] = frozenset({
    "TP53", "KRAS", "NRAS", "BRAF", "IDH1", "IDH2", "KIT", "PTPN11", "EZH2", "SUZ12", "PTEN",
    "NF1", "CREBBP", "EP300", "KDM6A", "STAG2", "GATA3", "GNAS", "CTCF", "RAD21", "SMC1A",
    "SMC3", "WT1", "KMT2A", "KMT2D", "MYC", "MYD88", "BTK", "NOTCH1", "STAT3", "JAK1", "XPO1",
})

# Maximum allele length (bp) included in exact static CPRA table (large SVs excluded).
MAX_ALLELE_LEN = 200
# Maximum population allele frequency permitted (strictly `< 0.01`).
MAX_POP_AF = 0.01

# Upstream raw file manifest for `--download`
UPSTREAM_FILES: list[tuple[str, str]] = [
    ("hotspots_v2.xls", "https://www.cancerhotspots.org/files/hotspots_v2.xls"),
    ("cancerhotspots_api_single.json", "https://www.cancerhotspots.org/api/hotspots/single"),
    ("3d_hotspots.xls", "https://www.3dhotspots.org/files/3d_hotspots.xls"),
    ("3d_hotspots_api_single.json", "https://www.3dhotspots.org/api/hotspots/single"),
    ("civic_accepted.vcf", "https://civicdb.org/downloads/nightly/nightly-civic_accepted.vcf"),
    ("clinvar_GRCh38.vcf.gz", "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"),
    ("clinvar_GRCh37.vcf.gz", "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz"),
    ("docm_variants.vcf.gz", "https://raw.githubusercontent.com/griffithlab/docm/master/data/variants.vcf.gz"),
    ("docm_variants.tsv.gz", "https://raw.githubusercontent.com/griffithlab/docm/master/data/variants.tsv.gz"),
    ("briansha_whitelist.zip", "https://raw.githubusercontent.com/briansha/Annovar_Whitelist_Filter_WDL/main/whitelist_filter_20230531.zip"),
    ("wgEncodeGencodeCompV19.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/wgEncodeGencodeCompV19.txt.gz"),
    ("wgEncodeGencodeCompV46.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV46.txt.gz"),
    ("hg19ToHg38.over.chain.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"),
    ("hg38ToHg19.over.chain.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"),
]

# Standard NCBI genetic code table 1 (nuclear)
CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
ALT_AA = STD_AA | frozenset("*")
ACGT_RE = re.compile(r"^[ACGT]+$")
COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Canonical chromosome mapping: 1..=22, X=23, Y=24, MT/M=25
CHROM_TO_ID: dict[str, int] = {}
for _i in range(1, 23):
    CHROM_TO_ID[str(_i)] = _i
    CHROM_TO_ID[f"chr{_i}"] = _i
CHROM_TO_ID.update({"X": 23, "chrX": 23, "Y": 24, "chrY": 24, "MT": 25, "M": 25, "chrM": 25, "chrMT": 25})

ID_TO_GRCH38 = {i: f"chr{i}" for i in range(1, 23)} | {23: "chrX", 24: "chrY", 25: "chrM"}
ID_TO_GRCH37 = {i: str(i) for i in range(1, 23)} | {23: "X", 24: "Y", 25: "MT"}

# Curated recurrent CHIP hotspot indels from Jaiswal et al., NEJM 2014
# (doi:10.1056/NEJMoa1408617, Table S2) & Bick et al., Nature 2020
# (doi:10.1038/s41586-020-2819-2, Supplementary Table 2) — all FASTA REF-verified
# and normalized before inclusion. Only coordinates on GRCh37 (lifted to GRCh38).
CANONICAL_CHIP_INDELS_GRCH37: list[tuple[int, int, str, str, str]] = [
    # NPM1 W288fs*12 type A (c.860_863dupTCTG, NC_000005.9:g.170837544_170837547dup),
    # type B (c.863_864insCATG, NC_000005.9:g.170837547_170837548insCATG),
    # type D (c.863_864insCCTG, NC_000005.9:g.170837547_170837548insCCTG)
    (5, 170837543, "C", "CTCTG", "NPM1 W288fs type A (Jaiswal 2014 / Bick 2020)"),
    (5, 170837545, "C", "CTGCA", "NPM1 W288fs type B (Jaiswal 2014 / Bick 2020)"),
    (5, 170837544, "T", "TCTGC", "NPM1 W288fs type D (Jaiswal 2014 / Bick 2020)"),
    # ASXL1 G646Wfs*12 (c.1934dupG, NC_000020.10:g.31022449dup) &
    # E635Rfs*15 (c.1900_1922del, NC_000020.10:g.31022415_31022437del)
    (20, 31022441, "A", "AG", "ASXL1 G646Wfs*12 (Jaiswal 2014 / Bick 2020)"),
    (20, 31022402, "TCACCACTGCCATAGAGAGGCGGC", "T", "ASXL1 E635Rfs*15 (Jaiswal 2014 / Bick 2020)"),
    # CALR type 1 (L367fs*46, c.1099_1150del, NC_000019.9:g.13054572_13054623del) &
    # type 2 (K385fs*47, c.1154_1155insTTGTC, NC_000019.9:g.13054627_13054628insTTGTC)
    (19, 13054564, "AGCAGAGGCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAG", "A", "CALR type 1 52-bp del (Jaiswal 2014 / Bick 2020)"),
    (19, 13054627, "A", "ATTGTC", "CALR type 2 5-bp ins (Jaiswal 2014 / Bick 2020)"),
    # SRSF2 P95_R102del (24-bp hotspot deletion, c.284_307del, left-aligned on GRCh37)
    (17, 74732935, "CGGCGGCTGTGGTGTGAGTCCGGGG", "C", "SRSF2 P95_R102del (Jaiswal 2014 / Bick 2020)"),
]

# Non-coding & canonical EGFR/driver check table verified after build (GRCh38 normalized CPRA).
REQUIRED_CANONICAL_DRIVERS_GRCH38: list[tuple[str, int, int, str, str]] = [
    # KRAS G12 / G13 / Q61 (chr12, minus strand)
    ("KRAS G12D", 12, 25245350, "C", "T"),
    ("KRAS G12V", 12, 25245350, "C", "A"),
    ("KRAS G12A", 12, 25245350, "C", "G"),
    ("KRAS G12C", 12, 25245351, "C", "A"),
    ("KRAS G12S", 12, 25245351, "C", "T"),
    ("KRAS G12R", 12, 25245351, "C", "G"),
    ("KRAS G13D", 12, 25245347, "C", "T"),
    ("KRAS G13C", 12, 25245348, "C", "A"),
    ("KRAS Q61H (T>A)", 12, 25227341, "T", "A"),
    ("KRAS Q61H (T>G)", 12, 25227341, "T", "G"),
    ("KRAS Q61R", 12, 25227342, "T", "C"),
    ("KRAS Q61L", 12, 25227342, "T", "A"),
    ("KRAS Q61K", 12, 25227343, "G", "T"),
    # BRAF V600E (chr7, minus strand)
    ("BRAF V600E", 7, 140753336, "A", "T"),
    # EGFR L858R / T790M / C797S / ex19del / ex20ins (chr7, plus strand)
    ("EGFR L858R", 7, 55191822, "T", "G"),
    ("EGFR T790M", 7, 55181378, "C", "T"),
    ("EGFR C797S", 7, 55181398, "T", "A"),
    ("EGFR ex19del E746_A750del", 7, 55174772, "GGAATTAAGAGAAGCA", "G"),
    ("EGFR ex20ins N771_H773dup", 7, 55181317, "G", "GACAACCCCC"),
    # PIK3CA E542K / E545K / H1047R (chr3, plus strand)
    ("PIK3CA E542K", 3, 179218294, "G", "A"),
    ("PIK3CA E545K", 3, 179218303, "G", "A"),
    ("PIK3CA H1047R", 3, 179234297, "A", "G"),
    # NRAS Q61 (chr1, minus strand)
    ("NRAS Q61R", 1, 114713908, "T", "C"),
    ("NRAS Q61K", 1, 114713909, "G", "T"),
    ("NRAS Q61L", 1, 114713908, "T", "A"),
    ("NRAS Q61H (T>A)", 1, 114713907, "T", "A"),
    # AKT1 E17K (chr14, minus strand)
    ("AKT1 E17K", 14, 104780214, "C", "T"),
    # ERBB2 Y772_A775dup (chr17, plus strand)
    ("ERBB2 Y772_A775dup", 17, 39724728, "A", "AGCATACGTGATG"),
    # TP53 canonical drivers (chr17, minus strand)
    ("TP53 R175H", 17, 7675088, "C", "T"),
    ("TP53 Y220C", 17, 7674872, "T", "C"),
    ("TP53 G245S", 17, 7674230, "C", "T"),
    ("TP53 R248Q", 17, 7674220, "C", "T"),
    ("TP53 R248W", 17, 7674221, "G", "A"),
    ("TP53 R273H", 17, 7673802, "C", "T"),
    ("TP53 R273C", 17, 7673803, "G", "A"),
    ("TP53 R282W", 17, 7673776, "G", "A"),
    # IDH1 R132 / IDH2 R140Q, R172K
    ("IDH1 R132H", 2, 208248388, "C", "T"),
    ("IDH1 R132C", 2, 208248389, "G", "A"),
    ("IDH1 R132G", 2, 208248389, "G", "C"),
    ("IDH1 R132S", 2, 208248389, "G", "T"),
    ("IDH1 R132L", 2, 208248388, "C", "A"),
    ("IDH2 R140Q", 15, 90088702, "C", "T"),
    ("IDH2 R172K", 15, 90088606, "C", "T"),
    # JAK2 V617F (chr9, plus strand)
    ("JAK2 V617F", 9, 5073770, "G", "T"),
    # NPM1 W288fs type A (chr5, plus strand)
    ("NPM1 W288fs type A", 5, 171410539, "C", "CTCTG"),
    # DNMT3A R882H / R882C (chr2, minus strand)
    ("DNMT3A R882H", 2, 25234373, "C", "T"),
    ("DNMT3A R882C", 2, 25234374, "G", "A"),
    # SF3B1 K700E (chr2, minus strand)
    ("SF3B1 K700E", 2, 197402110, "T", "C"),
    # SRSF2 P95 (chr17, minus strand)
    ("SRSF2 P95H", 17, 76736877, "G", "T"),
    ("SRSF2 P95L", 17, 76736877, "G", "A"),
    ("SRSF2 P95R", 17, 76736877, "G", "C"),
    # U2AF1 S34F / Q157 (chr21, minus strand)
    ("U2AF1 S34F", 21, 43104346, "G", "A"),
    ("U2AF1 Q157P", 21, 43094667, "T", "G"),
    ("U2AF1 Q157R", 21, 43094667, "T", "C"),
    # MYD88 L265P (chr3, plus strand)
    ("MYD88 L265P", 3, 38141150, "T", "C"),
    # TERT promoter C228T / C250T (chr5, minus strand promoter)
    ("TERT C228T", 5, 1295113, "G", "A"),
    ("TERT C250T", 5, 1295135, "G", "A"),
    # ESR1 Y537S / D538G (chr6, plus strand)
    ("ESR1 Y537S", 6, 152098788, "A", "C"),
    ("ESR1 D538G", 6, 152098791, "A", "G"),
]


def revcomp(seq: str) -> str:
    return seq.translate(COMP_TRANS)[::-1]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class FaiFasta:
    """Zero-dependency random-access FASTA reader backed by `.fai` index."""

    def __init__(self, fasta_path: Path, fai_path: Path | None = None) -> None:
        resolved_fai = fai_path if fai_path is not None else Path(str(fasta_path) + ".fai")
        if not fasta_path.is_file() or not resolved_fai.is_file():
            raise FileNotFoundError(f"FASTA or .fai missing: {fasta_path} / {resolved_fai}")
        self.path = fasta_path
        self._fh = fasta_path.open("rb")
        self.index: dict[int, tuple[int, int, int, int]] = {}
        self.lengths: dict[int, int] = {}
        with resolved_fai.open("r", encoding="utf-8") as fh:
            for ln in fh:
                parts = ln.rstrip("\n").split("\t")
                cid = CHROM_TO_ID.get(parts[0])
                if cid is not None and cid not in self.index:
                    length, offset, line_blen, line_len = (
                        int(parts[1]), int(parts[2]), int(parts[3]), int(parts[4])
                    )
                    self.index[cid] = (length, offset, line_blen, line_len)
                    self.lengths[cid] = length

    def close(self) -> None:
        self._fh.close()

    def fetch(self, cid: int, pos1: int, length: int) -> str:
        """Fetch 1-based closed `[pos1, pos1 + length - 1]` uppercase sequence."""
        if pos1 < 1 or length <= 0 or cid not in self.index:
            return ""
        contig_len, base_off, line_blen, line_len = self.index[cid]
        start0 = pos1 - 1
        end0 = start0 + length
        if end0 > contig_len:
            return ""
        start_line, start_col = divmod(start0, line_blen)
        end_line, end_col = divmod(end0 - 1, line_blen)
        byte_start = base_off + start_line * line_len + start_col
        byte_end = base_off + end_line * line_len + end_col + 1
        self._fh.seek(byte_start)
        raw = self._fh.read(byte_end - byte_start)
        seq = raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()
        return seq if len(seq) == length else ""


def normalize_allele(
    fasta: FaiFasta, cid: int, pos1: int, ref: str, alt: str
) -> tuple[int, int, str, str] | None:
    """Verify REF against FASTA and parsimoniously 5' left-align (Tan et al. 2015)."""
    ref = ref.upper().strip()
    alt = alt.upper().strip()
    if not ref or not alt or ref == alt:
        return None
    if len(ref) > MAX_ALLELE_LEN or len(alt) > MAX_ALLELE_LEN:
        return None
    if not ACGT_RE.match(ref) or not ACGT_RE.match(alt):
        return None
    if fasta.fetch(cid, pos1, len(ref)) != ref:
        return None
    # Right-trim & left-extend (Tan et al. 2015 Algorithm 1)
    while ref[-1] == alt[-1]:
        if len(ref) > 1 and len(alt) > 1:
            ref = ref[:-1]
            alt = alt[:-1]
        elif pos1 > 1:
            pos1 -= 1
            prev = fasta.fetch(cid, pos1, 1)
            if len(prev) != 1 or prev not in "ACGT":
                return None
            ref = prev + ref[:-1]
            alt = prev + alt[:-1]
        else:
            break
    # Left-trim while keeping at least 1 base in both REF and ALT
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        pos1 += 1
    if ref == alt or len(ref) > MAX_ALLELE_LEN or len(alt) > MAX_ALLELE_LEN:
        return None
    if fasta.fetch(cid, pos1, len(ref)) != ref:
        return None
    return (cid, pos1, ref, alt)


class ChainLifter:
    """Exact pure-Python UCSC `.over.chain.gz` interval lifter (highest-score ungapped block)."""

    def __init__(self, chain_gz: Path) -> None:
        # Per source chrom: list of (t_start0, t_end0, score, q_cid, q_size, q_strand, q_start0)
        blocks_by_src: dict[int, list[tuple[int, int, int, int, int, str, int]]] = defaultdict(list)
        with gzip.open(chain_gz, "rt", encoding="ascii") as fh:
            active = None
            t_cur = q_cur = 0
            for ln in fh:
                ln = ln.strip()
                if not ln or ln.startswith("#"):
                    continue
                if ln.startswith("chain "):
                    p = ln.split()
                    score = int(p[1])
                    t_cid = CHROM_TO_ID.get(p[2])
                    t_strand = p[4]
                    t_start = int(p[5])
                    q_cid = CHROM_TO_ID.get(p[7])
                    q_size = int(p[8])
                    q_strand = p[9]
                    q_start = int(p[10])
                    if t_cid is not None and q_cid is not None and t_strand == "+":
                        active = (score, t_cid, q_cid, q_size, q_strand)
                        t_cur = t_start
                        q_cur = q_start
                    else:
                        active = None
                elif active is not None:
                    p = ln.split()
                    sz = int(p[0])
                    score, t_cid, q_cid, q_size, q_strand = active
                    blocks_by_src[t_cid].append((t_cur, t_cur + sz, score, q_cid, q_size, q_strand, q_cur))
                    if len(p) == 3:
                        t_cur += sz + int(p[1])
                        q_cur += sz + int(p[2])
                    else:
                        active = None
        self._starts: dict[int, list[int]] = {}
        self._blocks: dict[int, list[tuple[int, int, int, int, int, str, int]]] = {}
        self._max_len: dict[int, int] = {}
        for cid, blks in blocks_by_src.items():
            blks.sort(key=lambda b: b[0])
            self._blocks[cid] = blks
            self._starts[cid] = [b[0] for b in blks]
            self._max_len[cid] = max(b[1] - b[0] for b in blks)

    def lift_interval(self, cid: int, start0: int, end0: int) -> tuple[int, int, str] | None:
        """Lift 0-based half-open `[start0, end0)` if enclosed in an ungapped chain block."""
        blks = self._blocks.get(cid)
        if not blks:
            return None
        starts = self._starts[cid]
        hi = bisect.bisect_right(starts, start0)
        lo = bisect.bisect_left(starts, max(0, start0 - self._max_len[cid]))
        best = None
        best_score = -1
        span = end0 - start0
        for i in range(lo, hi):
            ts, te, sc, q_cid, q_size, q_strand, qs = blks[i]
            if ts <= start0 and end0 <= te and sc > best_score:
                off = start0 - ts
                if q_strand == "+":
                    q_pos0 = qs + off
                else:
                    q_pos0 = q_size - (qs + off + span)
                best = (q_cid, q_pos0, q_strand)
                best_score = sc
        return best

    def lift_allele(
        self, target_fasta: FaiFasta, cid: int, pos1: int, ref: str, alt: str
    ) -> tuple[int, int, str, str] | None:
        """Lift a normalized allele and re-verify/re-normalize on `target_fasta`."""
        start0 = pos1 - 1
        end0 = start0 + len(ref)
        lifted = self.lift_interval(cid, start0, end0)
        if lifted is None:
            return None
        q_cid, q_pos0, q_strand = lifted
        if q_strand == "+":
            t_ref, t_alt = ref, alt
        else:
            t_ref, t_alt = revcomp(ref), revcomp(alt)
        return normalize_allele(target_fasta, q_cid, q_pos0 + 1, t_ref, t_alt)


def read_ole_stream(path: Path, target_names: tuple[str, ...] = ("Workbook", "Book")) -> bytes:
    """Minimal pure-Python OLE2 compound document stream reader for BIFF8 `.xls` files."""
    data = path.read_bytes()
    if data[:8] != b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1":
        raise ValueError(f"Not an OLE2/BIFF8 file: {path}")
    sec_sz = 1 << struct.unpack_from("<H", data, 30)[0]
    dir_start = struct.unpack_from("<I", data, 48)[0]
    mini_cutoff = struct.unpack_from("<I", data, 56)[0]
    difat_start = struct.unpack_from("<I", data, 68)[0]
    num_difat = struct.unpack_from("<I", data, 72)[0]

    def sec_off(s: int) -> int:
        return (s + 1) * sec_sz

    difat = [s for s in struct.unpack_from("<109I", data, 76) if s < 0xFFFFFFFC]
    cur = difat_start
    for _ in range(num_difat):
        if cur >= 0xFFFFFFFC:
            break
        vals = struct.unpack_from(f"<{sec_sz // 4}I", data, sec_off(cur))
        difat.extend(s for s in vals[:-1] if s < 0xFFFFFFFC)
        cur = vals[-1]

    fat: list[int] = []
    for s in difat:
        fat.extend(struct.unpack_from(f"<{sec_sz // 4}I", data, sec_off(s)))

    def read_chain(start: int, size: int | None = None) -> bytes:
        out = bytearray()
        s = start
        seen: set[int] = set()
        while s < 0xFFFFFFFC and s not in seen:
            seen.add(s)
            o = sec_off(s)
            out.extend(data[o : o + sec_sz])
            s = fat[s]
        return bytes(out[:size] if size is not None else out)

    dir_bytes = read_chain(dir_start)
    for i in range(0, len(dir_bytes), 128):
        entry = dir_bytes[i : i + 128]
        nlen = struct.unpack_from("<H", entry, 64)[0]
        if nlen < 2:
            continue
        name = entry[: nlen - 2].decode("utf-16le", errors="replace")
        etype = entry[66]
        start = struct.unpack_from("<I", entry, 116)[0]
        sz = struct.unpack_from("<I", entry, 120)[0]
        if etype == 2 and name in target_names and sz >= mini_cutoff:
            return read_chain(start, sz)
    raise ValueError(f"Workbook stream not found in {path}")


def parse_biff8_xls(path: Path) -> dict[str, list[list[object]]]:
    """Parse BIFF8 `.xls` worksheets into `sheet_name -> list[row]` using stdlib only."""
    wb = read_ole_stream(path)
    recs: list[tuple[int, int, bytes]] = []
    pos = 0
    while pos + 4 <= len(wb):
        rt, rl = struct.unpack_from("<HH", wb, pos)
        recs.append((pos, rt, wb[pos + 4 : pos + 4 + rl]))
        pos += 4 + rl

    def decode_str(buf: bytes, off: int, two_byte_len: bool) -> str:
        nchars = struct.unpack_from("<H", buf, off)[0] if two_byte_len else buf[off]
        off += 2 if two_byte_len else 1
        flags = buf[off]
        off += 1
        is_u16 = bool(flags & 0x01)
        if flags & 0x08:
            off += 2
        if flags & 0x04:
            off += 4
        blen = nchars * (2 if is_u16 else 1)
        return buf[off : off + blen].decode("utf-16le" if is_u16 else "latin1")

    def decode_rk(rk: int) -> int | float:
        if rk & 0x02:
            val: float = float(struct.unpack("<i", struct.pack("<I", rk))[0] >> 2)
        else:
            val = struct.unpack("<d", struct.pack("<II", 0, rk & 0xFFFFFFFC))[0]
        if rk & 0x01:
            val /= 100.0
        return int(val) if val == int(val) else val

    sst: list[str] = []
    sheets: list[tuple[str, int]] = []
    for idx, (_, rt, payload) in enumerate(recs):
        if rt == 0x0085:  # BOUNDSHEET
            bof_off = struct.unpack_from("<I", payload, 0)[0]
            sheets.append((decode_str(payload, 6, False), bof_off))
        elif rt == 0x00FC:  # SST + CONTINUE
            chunks = [payload]
            j = idx + 1
            while j < len(recs) and recs[j][1] == 0x003C:
                chunks.append(recs[j][2])
                j += 1
            _, unique = struct.unpack_from("<II", chunks[0], 0)
            ci, cp = 0, 8

            def rd(k: int) -> bytes:
                nonlocal ci, cp
                out = bytearray()
                while len(out) < k:
                    take = min(len(chunks[ci]) - cp, k - len(out))
                    out.extend(chunks[ci][cp : cp + take])
                    cp += take
                    if cp == len(chunks[ci]) and len(out) < k:
                        ci += 1
                        cp = 0
                return bytes(out)

            for _ in range(unique):
                if cp == len(chunks[ci]):
                    ci += 1
                    cp = 0
                nc = struct.unpack("<H", rd(2))[0]
                fl = rd(1)[0]
                u16 = bool(fl & 0x01)
                rich = struct.unpack("<H", rd(2))[0] if (fl & 0x08) else 0
                ext = struct.unpack("<I", rd(4))[0] if (fl & 0x04) else 0
                parts: list[str] = []
                rem = nc
                while rem > 0:
                    if cp == len(chunks[ci]):
                        ci += 1
                        u16 = bool(chunks[ci][0] & 0x01)
                        cp = 1
                    csz = 2 if u16 else 1
                    take = min(rem, (len(chunks[ci]) - cp) // csz)
                    parts.append(chunks[ci][cp : cp + take * csz].decode("utf-16le" if u16 else "latin1"))
                    cp += take * csz
                    rem -= take
                if rich * 4 + ext:
                    rd(rich * 4 + ext)
                sst.append("".join(parts))

    off_to_idx = {off: i for i, (off, _, _) in enumerate(recs)}
    result: dict[str, list[list[object]]] = {}
    for sname, bof_off in sheets:
        i = off_to_idx[bof_off]
        rows: dict[int, dict[int, object]] = {}
        while i < len(recs):
            _, rt, p = recs[i]
            if rt == 0x000A:
                break
            elif rt == 0x00FD:  # LABELSST
                r, c, _, si = struct.unpack_from("<HHHI", p, 0)
                rows.setdefault(r, {})[c] = sst[si]
            elif rt == 0x0204:  # LABEL
                r, c, _ = struct.unpack_from("<HHH", p, 0)
                rows.setdefault(r, {})[c] = decode_str(p, 6, True)
            elif rt == 0x0203:  # NUMBER
                r, c, _, v = struct.unpack_from("<HHHd", p, 0)
                rows.setdefault(r, {})[c] = int(v) if v == int(v) else v
            elif rt == 0x027E:  # RK
                r, c, _, rk = struct.unpack_from("<HHHI", p, 0)
                rows.setdefault(r, {})[c] = decode_rk(rk)
            elif rt == 0x00BD:  # MULRK
                r, c0 = struct.unpack_from("<HH", p, 0)
                for k in range((len(p) - 6) // 6):
                    rk = struct.unpack_from("<I", p, 4 + k * 6 + 2)[0]
                    rows.setdefault(r, {})[c0 + k] = decode_rk(rk)
            i += 1
        max_r = max(rows) + 1 if rows else 0
        max_c = max((max(rv) for rv in rows.values()), default=-1) + 1
        result[sname] = [[rows.get(r, {}).get(c, "") for c in range(max_c)] for r in range(max_r)]
    return result


class TranscriptCDS:
    """Coding transcript exon model (1-based genomic coordinates in coding order)."""

    __slots__ = ("tx_id", "gene", "cid", "strand", "cds_blocks", "cds_len", "complete")

    def __init__(
        self,
        tx_id: str,
        gene: str,
        cid: int,
        strand: str,
        cds_blocks: list[tuple[int, int]],
        complete: bool,
    ) -> None:
        self.tx_id = tx_id
        self.gene = gene
        self.cid = cid
        self.strand = strand
        # In coding order: 5'->3' along transcript; each block is (start1, end1) inclusive.
        self.cds_blocks = cds_blocks
        self.cds_len = sum(e - s + 1 for s, e in cds_blocks)
        self.complete = complete

    def codon_coords(self, aa_pos1: int) -> list[tuple[int, int]] | None:
        """Return 3 `(chrom_id, pos1)` coordinates in coding 5'->3' order for 1-based codon."""
        if aa_pos1 < 1:
            return None
        need_start = (aa_pos1 - 1) * 3
        if need_start + 3 > self.cds_len:
            return None
        coords: list[tuple[int, int]] = []
        cursor = 0
        for s1, e1 in self.cds_blocks:
            blen = e1 - s1 + 1
            if cursor + blen <= need_start:
                cursor += blen
                continue
            for idx in range(max(need_start, cursor), min(need_start + 3, cursor + blen)):
                off = idx - cursor
                p1 = s1 + off if self.strand == "+" else e1 - off
                coords.append((self.cid, p1))
            if len(coords) == 3:
                return coords
            cursor += blen
        return None

    def ref_codon(self, fasta: FaiFasta, aa_pos1: int) -> tuple[str, list[tuple[int, int]]] | None:
        coords = self.codon_coords(aa_pos1)
        if coords is None:
            return None
        bases = []
        for cid, p1 in coords:
            b = fasta.fetch(cid, p1, 1)
            if b not in "ACGT":
                return None
            bases.append(b if self.strand == "+" else revcomp(b))
        return ("".join(bases), coords)

    def hamming1_snvs(
        self, fasta: FaiFasta, aa_pos1: int, ref_aa: str, alt_aa: str
    ) -> list[tuple[int, int, str, str]]:
        """Emit all Hamming-1 SNVs turning `ref_aa` into `alt_aa` (`ref_aa != alt_aa`)."""
        if ref_aa == alt_aa or ref_aa not in STD_AA or alt_aa not in ALT_AA:
            return []
        rc = self.ref_codon(fasta, aa_pos1)
        if rc is None:
            return []
        codon, coords = rc
        if CODON_TABLE.get(codon) != ref_aa:
            return []
        out: list[tuple[int, int, str, str]] = []
        for k in range(3):
            orig = codon[k]
            for nb in "ACGT":
                if nb == orig:
                    continue
                alt_codon = codon[:k] + nb + codon[k + 1 :]
                if CODON_TABLE.get(alt_codon) == alt_aa:
                    cid, p1 = coords[k]
                    g_ref = orig if self.strand == "+" else revcomp(orig)
                    g_alt = nb if self.strand == "+" else revcomp(nb)
                    out.append((cid, p1, g_ref, g_alt))
        return out


def load_genepred_cds(
    path: Path,
) -> tuple[dict[str, TranscriptCDS], dict[str, list[TranscriptCDS]]]:
    """Load UCSC `wgEncodeGencodeComp*.txt.gz` (`genePredExt`) coding transcripts."""
    by_tx: dict[str, TranscriptCDS] = {}
    by_gene: dict[str, list[TranscriptCDS]] = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 15:
                continue
            tx_full = p[1]
            tx_id = tx_full.split(".", 1)[0]
            cid = CHROM_TO_ID.get(p[2])
            if cid is None:
                continue
            strand = p[3]
            if strand not in ("+", "-"):
                continue
            cds_s = int(p[6])
            cds_e = int(p[7])
            if cds_e <= cds_s:
                continue
            ex_starts = [int(x) for x in p[9].rstrip(",").split(",") if x]
            ex_ends = [int(x) for x in p[10].rstrip(",").split(",") if x]
            gene = p[12]
            complete = (p[13] == "cmpl" and p[14] == "cmpl")
            blocks: list[tuple[int, int]] = []
            for es, ee in zip(ex_starts, ex_ends):
                s = max(es, cds_s)
                e = min(ee, cds_e)
                if s < e:
                    blocks.append((s + 1, e))  # 1-based inclusive
            if not blocks:
                continue
            if strand == "-":
                blocks.reverse()
            # Keep only frame-0 complete CDS starts for clean codon indexing (frame != 0 fallback avoided)
            if p[13] != "cmpl":
                continue
            rec = TranscriptCDS(tx_id, gene, cid, strand, blocks, complete)
            prev = by_tx.get(tx_id)
            if prev is None or (rec.complete and not prev.complete):
                by_tx[tx_id] = rec
            by_gene[gene].append(rec)
    for g in by_gene:
        by_gene[g].sort(key=lambda t: (t.complete, t.cds_len), reverse=True)
    return by_tx, by_gene


def load_lineage_gene_spans(path: Path) -> dict[int, list[tuple[int, int, str]]]:
    """Load merged 1-based closed coding transcript spans `(start1, end1, gene)` for lineage tagging."""
    tracked = HEME_RESTRICTED_GENES | SHARED_PANCANCER_HEME_GENES
    by_cg: dict[tuple[int, str], list[tuple[int, int]]] = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 15:
                continue
            cid = CHROM_TO_ID.get(p[2])
            gene = p[12]
            if cid is None or gene not in tracked:
                continue
            if int(p[7]) <= int(p[6]):
                continue
            tx_s1 = int(p[4]) + 1
            tx_e1 = int(p[5])
            if tx_s1 <= tx_e1:
                by_cg[(cid, gene)].append((tx_s1, tx_e1))
    out: dict[int, list[tuple[int, int, str]]] = defaultdict(list)
    for (cid, gene), ivs in by_cg.items():
        ivs.sort()
        merged = [ivs[0]]
        for s1, e1 in ivs[1:]:
            if s1 <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e1))
            else:
                merged.append((s1, e1))
        for s1, e1 in merged:
            out[cid].append((s1, e1, gene))
    return out


def attach_lineage_bits(
    entries: list[tuple[int, int, str, str, int]],
    lineage_spans: dict[int, list[tuple[int, int, str]]],
) -> list[tuple[int, int, str, str, int]]:
    """Classify each entry into `LINEAGE_SOLID` (`0x40`), `LINEAGE_HEME` (`0x80`), or both (`0xC0`)."""
    tagged: list[tuple[int, int, str, str, int]] = []
    for cid, pos1, ref, alt, src_mask in entries:
        end1 = pos1 + len(ref) - 1
        genes = {
            g
            for s1, e1, g in lineage_spans.get(cid, ())
            if s1 <= end1 and pos1 <= e1
        }
        if (src_mask & SRC_NON_CHIP_MASK) == 0 or (genes & HEME_RESTRICTED_GENES):
            lin = LINEAGE_HEME
        elif (genes & SHARED_PANCANCER_HEME_GENES) or (
            (src_mask & SRC_CHIP) != 0 and (src_mask & SRC_NON_CHIP_MASK) != 0
        ):
            lin = LINEAGE_SOLID | LINEAGE_HEME
        else:
            lin = LINEAGE_SOLID
        tagged.append((cid, pos1, ref, alt, src_mask | lin))
    return tagged


def build_coding_pos_index(
    by_gene: dict[str, list[TranscriptCDS]], fasta: FaiFasta, target_positions: set[tuple[int, int]]
) -> dict[tuple[int, int], list[tuple[TranscriptCDS, int]]]:
    """Map `(cid, pos1)` -> list of `(tx, codon_idx1)` for fast synonymous-SNV scrubbing."""
    out: dict[tuple[int, int], list[tuple[TranscriptCDS, int]]] = defaultdict(list)
    seen_tx: set[str] = set()
    by_cid: dict[int, set[int]] = defaultdict(set)
    for cid, p1 in target_positions:
        by_cid[cid].add(p1)
    for txs in by_gene.values():
        for tx in txs:
            if tx.tx_id in seen_tx or not tx.complete or tx.cds_len % 3 != 0:
                continue
            seen_tx.add(tx.tx_id)
            cset = by_cid.get(tx.cid)
            if not cset:
                continue
            cursor = 0
            for s1, e1 in tx.cds_blocks:
                blen = e1 - s1 + 1
                # Quick range check only if any target pos lies in this exon
                if any(s1 <= p <= e1 for p in cset):
                    for p in cset:
                        if s1 <= p <= e1:
                            off = (p - s1) if tx.strand == "+" else (e1 - p)
                            aa_pos1 = (cursor + off) // 3 + 1
                            out[(tx.cid, p)].append((tx, aa_pos1))
                cursor += blen
    return out


def is_purely_synonymous_snv(
    fasta: FaiFasta,
    pos_idx: dict[tuple[int, int], list[tuple[TranscriptCDS, int]]],
    cid: int,
    pos1: int,
    ref: str,
    alt: str,
) -> bool:
    """Return True if SNV overlaps >= 1 complete CDS transcript and is silent in ALL of them."""
    if len(ref) != 1 or len(alt) != 1:
        return False
    hits = pos_idx.get((cid, pos1))
    if not hits:
        return False
    checked = 0
    for tx, aa_pos1 in hits:
        rc = tx.ref_codon(fasta, aa_pos1)
        if rc is None:
            continue
        codon, coords = rc
        ref_aa = CODON_TABLE.get(codon)
        if ref_aa is None:
            continue
        k = next((i for i, (_, cp) in enumerate(coords) if cp == pos1), None)
        if k is None:
            continue
        t_alt = alt if tx.strand == "+" else revcomp(alt)
        alt_codon = codon[:k] + t_alt + codon[k + 1 :]
        alt_aa = CODON_TABLE.get(alt_codon)
        if alt_aa is None:
            continue
        checked += 1
        if alt_aa != ref_aa:
            return False
    return checked > 0


def parse_clinvar(
    vcf_gz: Path,
    fasta: FaiFasta,
    cand_bins: set[tuple[int, int]] | None = None,
) -> tuple[
    set[tuple[int, int, str, str]],
    set[tuple[int, int, str, str]],
    set[tuple[int, int, str, str]],
    Counter[str],
]:
    """Stream ClinVar VCF -> `(onc_sci_set, benign_set, common_af_set, stats)`."""
    onc_sci: set[tuple[int, int, str, str]] = set()
    benign: set[tuple[int, int, str, str]] = set()
    common_af: set[tuple[int, int, str, str]] = set()
    stats: Counter[str] = Counter()

    with gzip.open(vcf_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln or ln[0] == "#":
                continue
            p = ln.split("\t", 8)
            if len(p) < 8:
                continue
            cid = CHROM_TO_ID.get(p[0])
            if cid is None:
                continue
            ref = p[3]
            alt = p[4]
            if "," in alt or len(ref) > MAX_ALLELE_LEN or len(alt) > MAX_ALLELE_LEN:
                continue
            info = p[7]
            has_onc = "ONC=" in info
            has_sci = "SCI=" in info
            has_af = ("AF_EXAC=" in info or "AF_TGP=" in info or "AF_ESP=" in info)
            has_ben = ("CLNSIG=Benign" in info or "CLNSIG=Likely_benign" in info)
            if not (has_onc or has_sci or has_af or has_ben):
                continue
            pos1 = int(p[1])
            # For non-ONC/SCI rows (only used for benign/AF scrubbing), skip FASTA I/O
            # when outside any 512-bp candidate hotspot bin (exact for len <= MAX_ALLELE_LEN = 200).
            if not (has_onc or has_sci) and cand_bins is not None:
                b = pos1 // 512
                if (cid, b) not in cand_bins and (cid, b - 1) not in cand_bins and (cid, b + 1) not in cand_bins:
                    continue

            onc_val = sci_val = clnsig = mc_val = ""
            max_af = 0.0
            for tok in info.rstrip("\n").split(";"):
                if tok.startswith("ONC="):
                    onc_val = tok[4:]
                elif tok.startswith("SCI="):
                    sci_val = tok[4:]
                elif tok.startswith("CLNSIG="):
                    clnsig = tok[7:]
                elif tok.startswith("MC="):
                    mc_val = tok[3:]
                elif tok.startswith(("AF_EXAC=", "AF_TGP=", "AF_ESP=")):
                    try:
                        v = float(tok.split("=", 1)[1].split(",", 1)[0])
                        if v > max_af:
                            max_af = v
                    except ValueError:
                        pass

            onc_pos = onc_val in ("Oncogenic", "Likely_oncogenic", "Oncogenic/Likely_oncogenic")
            sci_pos = ("Tier_I_-_Strong" in sci_val or "Tier_II_-_Potential" in sci_val) and (
                "Tier_IV" not in sci_val
            )
            onc_ben = onc_val in ("Benign", "Likely_benign", "Benign/Likely_benign")
            sci_ben = "Tier_IV_-_Benign" in sci_val
            germ_ben = clnsig in ("Benign", "Likely_benign", "Benign/Likely_benign")

            if not (onc_pos or sci_pos or onc_ben or sci_ben or germ_ben or max_af >= MAX_POP_AF):
                continue

            norm = normalize_allele(fasta, cid, pos1, ref, alt)
            if norm is None:
                if onc_pos or sci_pos:
                    stats["clinvar_ref_or_len_skip"] += 1
                continue

            if max_af >= MAX_POP_AF:
                common_af.add(norm)
            if onc_ben or sci_ben or (germ_ben and not (onc_pos or sci_pos)):
                benign.add(norm)
            if (onc_pos or sci_pos) and not (onc_ben or sci_ben) and max_af < MAX_POP_AF:
                # Scrub purely synonymous ClinVar entries without splice impact
                if mc_val:
                    terms = [t.split("|", 1)[-1] for t in mc_val.split(",")]
                    if all(t == "synonymous_variant" for t in terms):
                        stats["clinvar_silent_scrubbed"] += 1
                        continue
                onc_sci.add(norm)
                stats["clinvar_included"] += 1

    return onc_sci, benign, common_af, stats


def parse_cancerhotspots_codon_change(
    fasta: FaiFasta,
    strand: str,
    cid: int,
    gpos_list: list[int],
    codon_change_field: str,
    is_indel: bool,
) -> list[tuple[int, int, str, str]]:
    """Decode observed `Codon_Change` tokens against local GRCh37 FASTA using `Genomic_Position`."""
    results: list[tuple[int, int, str, str]] = []
    if not codon_change_field or codon_change_field == "NA":
        return results
    for entry in str(codon_change_field).split("|"):
        if "/" not in entry:
            continue
        change = entry.split(":", 1)[0].strip()
        wt_raw, mut_raw = change.split("/", 1)
        wt_up = "" if wt_raw == "-" else wt_raw.upper()
        mut_up = "" if mut_raw == "-" else mut_raw.upper()
        if wt_up == mut_up:
            continue
        if (wt_up and not ACGT_RE.match(wt_up)) or (mut_up and not ACGT_RE.match(mut_up)):
            continue
        if not is_indel:
            # Skip silent codon changes (`wt` and `mut` same length, multiple of 3, identical translation)
            if len(wt_up) == len(mut_up) and len(wt_up) % 3 == 0:
                wt_aa = "".join(CODON_TABLE.get(wt_up[i : i + 3], "?") for i in range(0, len(wt_up), 3))
                mut_aa = "".join(CODON_TABLE.get(mut_up[i : i + 3], "?") for i in range(0, len(mut_up), 3))
                if "?" not in wt_aa and wt_aa == mut_aa:
                    continue
        if strand == "+":
            g_wt, g_mut = wt_up, mut_up
        else:
            g_wt, g_mut = revcomp(wt_up), revcomp(mut_up)

        matched = None
        if g_wt:
            # Match `g_wt` cleanly in a tight window around reported `Genomic_Position`
            cands: list[tuple[int, int]] = []
            for gp in gpos_list:
                win_s = max(1, gp - len(g_wt) - 4)
                win_len = len(g_wt) * 2 + 10
                win = fasta.fetch(cid, win_s, win_len)
                start = 0
                while True:
                    idx = win.find(g_wt, start)
                    if idx == -1:
                        break
                    p1 = win_s + idx
                    # Prefer match overlapping `gp`
                    if p1 <= gp <= p1 + len(g_wt):
                        cands.append((abs(p1 - gp), p1))
                    start = idx + 1
            if cands:
                cands.sort()
                p1 = cands[0][1]
                if g_mut == "":
                    # Pure deletion: anchor with preceding base
                    if p1 > 1:
                        anc = fasta.fetch(cid, p1 - 1, 1)
                        if anc in "ACGT":
                            matched = normalize_allele(fasta, cid, p1 - 1, anc + g_wt, anc)
                else:
                    matched = normalize_allele(fasta, cid, p1, g_wt, g_mut)
        else:
            # Pure insertion (`-/INS`): anchor at `gp` (MAF/Hotspots reports 5' base on GRCh37)
            for gp in gpos_list:
                anc = fasta.fetch(cid, gp, 1)
                if anc in "ACGT":
                    # Check if inserted sequence matches adjacent repeat (duplication) to disambiguate `gp` vs `gp-1`
                    norm = normalize_allele(fasta, cid, gp, anc, anc + g_mut)
                    if norm is not None:
                        # Prefer exact adjacent duplication if `g_mut` equals flanking ref sequence
                        right_seq = fasta.fetch(cid, gp + 1, len(g_mut))
                        left_seq = fasta.fetch(cid, max(1, gp - len(g_mut) + 1), len(g_mut))
                        if right_seq == g_mut or left_seq == g_mut:
                            matched = norm
                            break
                        if matched is None:
                            matched = norm
        if matched is not None:
            results.append(matched)
    return results


def _validate_path(raw: Path, label: str) -> Path:
    raw_str = os.fspath(raw)
    if not raw_str or "\x00" in raw_str:
        raise ValueError(f"Invalid {label} path: {raw_str!r}")
    real = os.path.realpath(raw_str)
    parent_real = os.path.realpath(os.path.dirname(real))
    if os.path.commonpath([parent_real, real]) != parent_real:
        raise ValueError(f"{label} path escapes parent directory: {raw_str!r}")
    if real == parent_real:
        raise ValueError(f"{label} path must not be filesystem root: {raw_str!r}")
    return Path(real)


def _resolve_fasta_fai(raw_fasta: Path, canon_fasta: Path, label: str) -> Path:
    alias_fai = _validate_path(Path(os.fspath(raw_fasta) + ".fai"), f"{label} (.fai)")
    if alias_fai.is_file():
        return alias_fai
    return _validate_path(Path(os.fspath(canon_fasta) + ".fai"), f"{label} (.fai)")


def _safe_child(base_dir: Path, leaf: str) -> Path:
    if (
        not leaf
        or "\x00" in leaf
        or "/" in leaf
        or "\\" in leaf
        or leaf in (".", "..")
    ):
        raise ValueError(f"Unsafe child filename: {leaf!r}")
    base_real = os.path.realpath(os.fspath(base_dir))
    cand_real = os.path.realpath(os.path.join(base_real, leaf))
    if os.path.commonpath([base_real, cand_real]) != base_real or cand_real == base_real:
        raise ValueError(f"Path {cand_real!r} escapes base directory {base_real!r}")
    return Path(cand_real)


def download_missing(cache_dir: Path) -> None:
    cache_dir = _validate_path(cache_dir, "--cache-dir")
    cache_dir.mkdir(parents=True, exist_ok=True)
    for fname, url in UPSTREAM_FILES:
        dest = _safe_child(cache_dir, fname)
        if dest.is_file() and dest.stat().st_size > 0:
            print(f"  [cached] {fname} ({dest.stat().st_size} B)")
            continue
        print(f"  [downloading] {fname} <- {url}")
        tmp = _safe_child(cache_dir, fname + ".tmp")
        req = urllib.request.Request(url, headers={"User-Agent": "VarDictRust/1.2"})
        with urllib.request.urlopen(req, timeout=60) as resp, tmp.open("wb") as out:
            while True:
                chunk = resp.read(1 << 20)
                if not chunk:
                    break
                out.write(chunk)
        os.replace(tmp, dest)


def format_rust_catalog(
    entries_38: list[tuple[int, int, str, str, int]],
    entries_37: list[tuple[int, int, str, str, int]],
    src_counts_38: dict[int, int],
    src_counts_37: dict[int, int],
    scrub_stats: Counter[str],
    input_digests: list[tuple[str, str]],
) -> str:
    def render_array(name: str, doc: str, rows: list[tuple[int, int, str, str, int]]) -> str:
        lines = [
            f"/// {doc}",
            "#[rustfmt::skip]",
            f"pub const {name}: &[BuiltinHotspot] = &[",
        ]
        # Pack 4 compact SNV entries per line or 1 long indel entry per line for readability & fast compile
        buf: list[str] = []
        buf_len = 0
        for cid, pos1, ref, alt, mask in rows:
            tok = f'h({cid},{pos1},"{ref}","{alt}",0x{mask:02X}),'
            if buf and buf_len + len(tok) + 1 > 116:
                lines.append("    " + " ".join(buf))
                buf = [tok]
                buf_len = len(tok)
            else:
                buf.append(tok)
                buf_len += len(tok) + (1 if len(buf) > 1 else 0)
        if buf:
            lines.append("    " + " ".join(buf))
        lines.append("];")
        return "\n".join(lines)

    digest_doc = "\n".join(f"//! - `{fn}`: `{sha}`" for fn, sha in input_digests)
    def fmt_canon(label: str, cid: int, pos1: int, ref: str, alt: str) -> str:
        one = f'            ("{label}", {cid}, {pos1}, "{ref}", "{alt}"),'
        if len(one) <= 78:
            return one
        return (
            "            (\n"
            f'                "{label}",\n'
            f"                {cid},\n"
            f"                {pos1},\n"
            f'                "{ref}",\n'
            f'                "{alt}",\n'
            "            ),"
        )

    canonical_tests = "\n".join(
        fmt_canon(label, cid, pos1, ref, alt)
        for label, cid, pos1, ref, alt in REQUIRED_CANONICAL_DRIVERS_GRCH38
    )

    arr38 = render_array(
        "BUILTIN_HOTSPOTS_GRCH38",
        f"Sorted, deduplicated GRCh38 (`GRCh38.d1.vd1.fa` `REF`-verified) built-in somatic hotspot CPRA catalog ({len(entries_38)} entries).",
        entries_38,
    )
    arr37 = render_array(
        "BUILTIN_HOTSPOTS_GRCH37",
        f"Sorted, deduplicated GRCh37 (`human_g1k_v37.fasta` `REF`-verified) built-in somatic hotspot CPRA catalog ({len(entries_37)} entries).",
        entries_37,
    )

    return f'''//! Built-in dual-assembly (`GRCh38` + `GRCh37`) static somatic hotspot CPRA catalog.
//!
//! **AUTO-GENERATED — DO NOT EDIT BY HAND.**
//! Regenerate via `python3 harness/build_builtin_hotspots.py` (verify with `--check`).
//!
//! # Curated Peer-Reviewed Sources, DOIs & Open-Data Attribution
//! Every entry is a parsimoniously 5' left-aligned (`Tan et al., Bioinformatics 2015`,
//! `doi:10.1093/bioinformatics/btv112`), strictly sorted, deduplicated `(chrom_id, pos1, ref, alt)`
//! allele merged across **6 peer-reviewed open-data resources**:
//!
//! 1. **MSK CancerHotspots v2** (`SRC_CANCER_HOTSPOTS = 0x01`, ODbL v1.0):
//!    Chang MT et al., *Nat. Biotechnol.* 2016 (`doi:10.1038/nbt.3391`) &
//!    Chang MT et al., *Cancer Discov.* 2018 (`doi:10.1158/2159-8290.CD-17-0321`).
//! 2. **3D-Hotspots** (`SRC_HOTSPOTS_3D = 0x02`, ODbL v1.0):
//!    Gao J et al., *Genome Med.* 2017 (`doi:10.1186/s13073-016-0393-x`).
//! 3. **CIViC** (`SRC_CIVIC = 0x04`, CC0 1.0 Universal Public Domain):
//!    Griffith M et al., *Nat. Genet.* 2017 (`doi:10.1038/ng.3774`).
//! 4. **NCBI ClinVar (`ONC`/`SCI`)** (`SRC_CLINVAR = 0x08`, Public Domain):
//!    Landrum MJ et al., *Nucleic Acids Res.* 2020 (`doi:10.1093/nar/gkz972`).
//! 5. **DoCM** (`SRC_DOCM = 0x10`, CC BY 4.0):
//!    Ainscough BJ et al., *Nat. Methods* 2016 (`doi:10.1038/nmeth.4000`).
//! 6. **Clonal Hematopoiesis (CHIP)** (`SRC_CHIP = 0x20`, MIT whitelist encoding):
//!    Jaiswal S et al., *N. Engl. J. Med.* 2014 (`doi:10.1056/NEJMoa1408617`),
//!    Bick AG et al., *Nature* 2020 (`doi:10.1038/s41586-020-2819-2`), &
//!    Vlasschaert C et al., *Blood* 2023 (`doi:10.1182/blood.2022018825`).
//!
//! Notice regarding ODbL v1.0 inputs (MSK CancerHotspots v2 & 3D-Hotspots): derived hotspot
//! coordinate records from `cancerhotspots.org` and `3dhotspots.org` are attributed above and
//! reproducibly reconstructed by `harness/build_builtin_hotspots.py`.
//!
//! # Quality Scrubbing & Reference Verification Summary
//! - **GRCh38 (`GRCh38.d1.vd1.fa`):** `{len(entries_38)}` alleles (`CancerHotspots={src_counts_38[SRC_CANCER_HOTSPOTS]}`,
//!   `3D-Hotspots={src_counts_38[SRC_HOTSPOTS_3D]}`, `CIViC={src_counts_38[SRC_CIVIC]}`,
//!   `ClinVar={src_counts_38[SRC_CLINVAR]}`, `DoCM={src_counts_38[SRC_DOCM]}`, `CHIP={src_counts_38[SRC_CHIP]}`;
//!   `builtin-solid={src_counts_38[LINEAGE_SOLID]}`, `builtin-heme={src_counts_38[LINEAGE_HEME]}`).
//! - **GRCh37 (`human_g1k_v37.fasta`):** `{len(entries_37)}` alleles (`CancerHotspots={src_counts_37[SRC_CANCER_HOTSPOTS]}`,
//!   `3D-Hotspots={src_counts_37[SRC_HOTSPOTS_3D]}`, `CIViC={src_counts_37[SRC_CIVIC]}`,
//!   `ClinVar={src_counts_37[SRC_CLINVAR]}`, `DoCM={src_counts_37[SRC_DOCM]}`, `CHIP={src_counts_37[SRC_CHIP]}`;
//!   `builtin-solid={src_counts_37[LINEAGE_SOLID]}`, `builtin-heme={src_counts_37[LINEAGE_HEME]}`).
//! - Scrubbed non-coding/splice/invalid codon expansions (input rows): `{scrub_stats['noncoding_codon_scrubbed']}`.
//! - Scrubbed silent `p.X=X` / synonymous SNVs (input + per-assembly: `GRCh38={scrub_stats['silent_scrubbed_GRCh38']}`, `GRCh37={scrub_stats['silent_scrubbed_GRCh37']}`, total=`{scrub_stats['silent_scrubbed']}`).
//! - Scrubbed ClinVar `Benign`/`Likely_benign` / `Tier_IV` alleles (`GRCh38={scrub_stats['benign_scrubbed_GRCh38']}`, `GRCh37={scrub_stats['benign_scrubbed_GRCh37']}`).
//! - Scrubbed common polymorphisms `AF_popmax >= 0.01` (`GRCh38={scrub_stats['common_af_scrubbed_GRCh38']}`, `GRCh37={scrub_stats['common_af_scrubbed_GRCh37']}`).
//! - FASTA `REF`-verification failures among emitted entries: `0` (100% verified on both assemblies).
//!
//! # Input SHA-256 Provenance Digests
{digest_doc}

/// Source bitmask: MSK CancerHotspots v2 (`doi:10.1038/nbt.3391`, `doi:10.1158/2159-8290.CD-17-0321`, ODbL v1.0).
pub const SRC_CANCER_HOTSPOTS: u8 = 1 << 0;
/// Source bitmask: 3D-Hotspots (`doi:10.1186/s13073-016-0393-x`, ODbL v1.0).
pub const SRC_HOTSPOTS_3D: u8 = 1 << 1;
/// Source bitmask: CIViC (`doi:10.1038/ng.3774`, CC0 1.0).
pub const SRC_CIVIC: u8 = 1 << 2;
/// Source bitmask: NCBI ClinVar `ONC`/`SCI` (`doi:10.1093/nar/gkz972`, Public Domain).
pub const SRC_CLINVAR: u8 = 1 << 3;
/// Source bitmask: DoCM (`doi:10.1038/nmeth.4000`, CC BY 4.0).
pub const SRC_DOCM: u8 = 1 << 4;
/// Source bitmask: Clonal Hematopoiesis / CHIP (`doi:10.1056/NEJMoa1408617`, `doi:10.1038/s41586-020-2819-2`, `doi:10.1182/blood.2022018825`, MIT).
pub const SRC_CHIP: u8 = 1 << 5;
/// Union bitmask of all 6 built-in curated hotspot sources.
pub const SRC_ALL_MASK: u8 =
    SRC_CANCER_HOTSPOTS | SRC_HOTSPOTS_3D | SRC_CIVIC | SRC_CLINVAR | SRC_DOCM | SRC_CHIP;
/// Lineage bitmask: solid-tumor somatic hotspot catalog (`--hotspot=builtin-solid`, `0x40`).
pub const LINEAGE_SOLID: u8 = 1 << 6;
/// Lineage bitmask: hematologic / myeloid / CHIP hotspot catalog (`--hotspot=builtin-heme`, `0x80`).
pub const LINEAGE_HEME: u8 = 1 << 7;
/// Union bitmask of all built-in lineage flags (`LINEAGE_SOLID | LINEAGE_HEME`, `0xC0`).
pub const LINEAGE_ALL_MASK: u8 = LINEAGE_SOLID | LINEAGE_HEME;

/// Supported human reference assemblies for the built-in hotspot catalog.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BuiltinAssembly {{
    /// GRCh38 / hg38 (`chr1..chr22, chrX, chrY, chrM` or bare `1..22, X, Y, MT`).
    Grch38,
    /// GRCh37 / hg19 / b37 (`1..22, X, Y, MT` or `chr`-prefixed).
    Grch37,
}}

/// Canonical 24 nuclear + mitochondrial contig lengths (`(chrom_id, length_bp)`) for GRCh38.
pub const GRCH38_CONTIG_LENGTHS: [(u8, u32); 25] = [
    (1, 248_956_422),
    (2, 242_193_529),
    (3, 198_295_559),
    (4, 190_214_555),
    (5, 181_538_259),
    (6, 170_805_979),
    (7, 159_345_973),
    (8, 145_138_636),
    (9, 138_394_717),
    (10, 133_797_422),
    (11, 135_086_622),
    (12, 133_275_309),
    (13, 114_364_328),
    (14, 107_043_718),
    (15, 101_991_189),
    (16, 90_338_345),
    (17, 83_257_441),
    (18, 80_373_285),
    (19, 58_617_616),
    (20, 64_444_167),
    (21, 46_709_983),
    (22, 50_818_468),
    (23, 156_040_895),
    (24, 57_227_415),
    (25, 16_569),
];

/// Canonical 24 nuclear + mitochondrial contig lengths (`(chrom_id, length_bp)`) for GRCh37/b37.
/// Note: UCSC `hg19` `chrM` is `16,571 bp` (non-rCRS), whereas `GRCh37`/`b37` `MT` is `16,569 bp`.
pub const GRCH37_CONTIG_LENGTHS: [(u8, u32); 25] = [
    (1, 249_250_621),
    (2, 243_199_373),
    (3, 198_022_430),
    (4, 191_154_276),
    (5, 180_915_260),
    (6, 171_115_067),
    (7, 159_138_663),
    (8, 146_364_022),
    (9, 141_213_431),
    (10, 135_534_747),
    (11, 135_006_516),
    (12, 133_851_895),
    (13, 115_169_878),
    (14, 107_349_540),
    (15, 102_531_392),
    (16, 90_354_753),
    (17, 81_195_210),
    (18, 78_077_248),
    (19, 59_128_983),
    (20, 63_025_520),
    (21, 48_129_895),
    (22, 51_304_566),
    (23, 155_270_560),
    (24, 59_373_566),
    (25, 16_569),
];

/// A single static, parsimonious 5' left-aligned CPRA somatic hotspot entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BuiltinHotspot {{
    /// Canonical contig identifier (`1..=22` autosomes, `23 = X`, `24 = Y`, `25 = MT/M`).
    pub chrom: u8,
    /// 1-based closed genomic anchor position (`Pos1`).
    pub pos: u32,
    /// Uppercase `[ACGT]+` reference allele (verified against assembly FASTA).
    pub ref_allele: &'static str,
    /// Uppercase `[ACGT]+` alternate allele (`alt_allele != ref_allele`).
    pub alt_allele: &'static str,
    /// Bitmask of contributing peer-reviewed sources (`SRC_*`, bits `0..=5`) and lineage flags (`LINEAGE_*`, bits `6..=7`).
    pub source_mask: u8,
}}

#[inline]
const fn h(
    chrom: u8,
    pos: u32,
    ref_allele: &'static str,
    alt_allele: &'static str,
    source_mask: u8,
) -> BuiltinHotspot {{
    BuiltinHotspot {{
        chrom,
        pos,
        ref_allele,
        alt_allele,
        source_mask,
    }}
}}

/// Map a contig name (`"chr17"`, `"17"`, `"chrX"`, `"X"`, `"chrM"`, `"MT"`, `"M"`) to its
/// canonical identifier (`1..=25`), returning `None` for non-canonical/alt/decoy contigs.
#[inline]
pub fn canonical_chrom_id(chrom: &str) -> Option<u8> {{
    let stripped = chrom.strip_prefix("chr").unwrap_or(chrom);
    match stripped {{
        "1" => Some(1),
        "2" => Some(2),
        "3" => Some(3),
        "4" => Some(4),
        "5" => Some(5),
        "6" => Some(6),
        "7" => Some(7),
        "8" => Some(8),
        "9" => Some(9),
        "10" => Some(10),
        "11" => Some(11),
        "12" => Some(12),
        "13" => Some(13),
        "14" => Some(14),
        "15" => Some(15),
        "16" => Some(16),
        "17" => Some(17),
        "18" => Some(18),
        "19" => Some(19),
        "20" => Some(20),
        "21" => Some(21),
        "22" => Some(22),
        "X" => Some(23),
        "Y" => Some(24),
        "M" | "MT" => Some(25),
        _ => None,
    }}
}}

/// Convert a canonical contig identifier (`1..=25`) to its UCSC (`chr`-prefixed) contig name.
#[inline]
pub const fn chrom_id_to_ucsc(chrom_id: u8) -> Option<&'static str> {{
    match chrom_id {{
        1 => Some("chr1"),
        2 => Some("chr2"),
        3 => Some("chr3"),
        4 => Some("chr4"),
        5 => Some("chr5"),
        6 => Some("chr6"),
        7 => Some("chr7"),
        8 => Some("chr8"),
        9 => Some("chr9"),
        10 => Some("chr10"),
        11 => Some("chr11"),
        12 => Some("chr12"),
        13 => Some("chr13"),
        14 => Some("chr14"),
        15 => Some("chr15"),
        16 => Some("chr16"),
        17 => Some("chr17"),
        18 => Some("chr18"),
        19 => Some("chr19"),
        20 => Some("chr20"),
        21 => Some("chr21"),
        22 => Some("chr22"),
        23 => Some("chrX"),
        24 => Some("chrY"),
        25 => Some("chrM"),
        _ => None,
    }}
}}

/// Convert a canonical contig identifier (`1..=25`) to its Ensembl/b37 bare contig name.
#[inline]
pub const fn chrom_id_to_b37(chrom_id: u8) -> Option<&'static str> {{
    match chrom_id {{
        1 => Some("1"),
        2 => Some("2"),
        3 => Some("3"),
        4 => Some("4"),
        5 => Some("5"),
        6 => Some("6"),
        7 => Some("7"),
        8 => Some("8"),
        9 => Some("9"),
        10 => Some("10"),
        11 => Some("11"),
        12 => Some("12"),
        13 => Some("13"),
        14 => Some("14"),
        15 => Some("15"),
        16 => Some("16"),
        17 => Some("17"),
        18 => Some("18"),
        19 => Some("19"),
        20 => Some("20"),
        21 => Some("21"),
        22 => Some("22"),
        23 => Some("X"),
        24 => Some("Y"),
        25 => Some("MT"),
        _ => None,
    }}
}}

/// Return the sorted static hotspot slice for `assembly`.
#[inline]
pub const fn hotspots_for(assembly: BuiltinAssembly) -> &'static [BuiltinHotspot] {{
    match assembly {{
        BuiltinAssembly::Grch38 => BUILTIN_HOTSPOTS_GRCH38,
        BuiltinAssembly::Grch37 => BUILTIN_HOTSPOTS_GRCH37,
    }}
}}

/// Zero-allocation `O(log N)` binary search for a normalized `(chrom_id, pos1, ref, alt)` allele.
///
/// Expects uppercase `ref_allele` and `alt_allele` strings; callers holding mixed-case bytes
/// should uppercase prior to lookup.
#[inline]
pub fn lookup_builtin_by_id(
    assembly: BuiltinAssembly,
    chrom_id: u8,
    pos1: u32,
    ref_allele: &str,
    alt_allele: &str,
) -> Option<&'static BuiltinHotspot> {{
    let table = hotspots_for(assembly);
    let idx = table
        .binary_search_by(|entry| {{
            entry
                .chrom
                .cmp(&chrom_id)
                .then_with(|| entry.pos.cmp(&pos1))
                .then_with(|| entry.ref_allele.as_bytes().cmp(ref_allele.as_bytes()))
                .then_with(|| entry.alt_allele.as_bytes().cmp(alt_allele.as_bytes()))
        }})
        .ok()?;
    table.get(idx)
}}

/// Zero-allocation `O(log N)` lookup accepting either `chr`-prefixed or bare contig names.
#[inline]
pub fn lookup_builtin(
    assembly: BuiltinAssembly,
    chrom: &str,
    pos1: u32,
    ref_allele: &str,
    alt_allele: &str,
) -> Option<&'static BuiltinHotspot> {{
    let cid = canonical_chrom_id(chrom)?;
    lookup_builtin_by_id(assembly, cid, pos1, ref_allele, alt_allele)
}}

/// Return `true` iff the exact normalized CPRA exists in the built-in catalog for `assembly`.
#[inline]
pub fn contains_builtin(
    assembly: BuiltinAssembly,
    chrom: &str,
    pos1: u32,
    ref_allele: &str,
    alt_allele: &str,
) -> bool {{
    lookup_builtin(assembly, chrom, pos1, ref_allele, alt_allele).is_some()
}}

{arr38}

{arr37}

#[cfg(test)]
mod tests {{
    use super::*;
    use std::cmp::Ordering;

    fn cmp_entry(a: &BuiltinHotspot, b: &BuiltinHotspot) -> Ordering {{
        a.chrom
            .cmp(&b.chrom)
            .then_with(|| a.pos.cmp(&b.pos))
            .then_with(|| a.ref_allele.as_bytes().cmp(b.ref_allele.as_bytes()))
            .then_with(|| a.alt_allele.as_bytes().cmp(b.alt_allele.as_bytes()))
    }}

    fn is_valid_acgt(s: &str) -> bool {{
        !s.is_empty() && s.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    }}

    fn assert_table_invariants(assembly: BuiltinAssembly) {{
        let table = hotspots_for(assembly);
        assert!(
            table.len() > 5_000,
            "catalog unexpectedly small for {{assembly:?}}"
        );
        let mut union_mask = 0u8;
        for (i, entry) in table.iter().enumerate() {{
            assert!((1..=25).contains(&entry.chrom), "invalid chrom_id at {{i}}");
            assert!(entry.pos >= 1, "invalid 1-based pos at {{i}}");
            assert!(
                is_valid_acgt(entry.ref_allele),
                "non-ACGT ref at {{i}}: {{entry:?}}"
            );
            assert!(
                is_valid_acgt(entry.alt_allele),
                "non-ACGT alt at {{i}}: {{entry:?}}"
            );
            assert_ne!(
                entry.ref_allele, entry.alt_allele,
                "ref==alt at {{i}}: {{entry:?}}"
            );
            assert_ne!(
                entry.source_mask & SRC_ALL_MASK,
                0,
                "empty source bits at {{i}}: {{entry:?}}"
            );
            assert_ne!(
                entry.source_mask & LINEAGE_ALL_MASK,
                0,
                "empty lineage bits at {{i}}: {{entry:?}}"
            );
            union_mask |= entry.source_mask;
            if i > 0 {{
                assert_eq!(
                    cmp_entry(&table[i - 1], entry),
                    Ordering::Less,
                    "table not strictly sorted/deduped at index {{i}}: {{:?}} vs {{:?}}",
                    table[i - 1],
                    entry
                );
            }}
        }}
        assert_eq!(
            union_mask,
            SRC_ALL_MASK | LINEAGE_ALL_MASK,
            "all 6 curated sources and both lineage flags must contribute to {{assembly:?}} (got 0x{{union_mask:02X}})"
        );
    }}

    #[test]
    fn builtin_hotspot_tables_sorted_unique_and_valid() {{
        assert_table_invariants(BuiltinAssembly::Grch38);
        assert_table_invariants(BuiltinAssembly::Grch37);
    }}

    #[test]
    fn builtin_hotspot_canonical_drivers_grch38() {{
        // Real-data provenance: verified canonical somatic drivers across GRCh38.d1.vd1.fa
        // and the 6 peer-reviewed sources documented in the module header.
        let required: &[(&str, u8, u32, &str, &str)] = &[
{canonical_tests}
        ];
        for &(label, cid, pos1, r, a) in required {{
            let hit = lookup_builtin_by_id(BuiltinAssembly::Grch38, cid, pos1, r, a);
            assert!(
                hit.is_some(),
                "missing canonical GRCh38 driver {{label}} (cid={{cid}}:{{pos1}} {{r}}>{{a}})"
            );
            let ucsc = chrom_id_to_ucsc(cid).expect("canonical ucsc");
            let b37 = chrom_id_to_b37(cid).expect("canonical b37");
            assert!(contains_builtin(BuiltinAssembly::Grch38, ucsc, pos1, r, a));
            assert!(contains_builtin(BuiltinAssembly::Grch38, b37, pos1, r, a));
        }}
        // Lineage bitmask partitioning: solid-only drivers = 0x40, CHIP/heme-only = 0x80, shared = 0xC0.
        for &(cid, pos1, r, a, exp_lin) in &[
            (7u8, 55_191_822u32, "T", "G", LINEAGE_SOLID),
            (3, 179_234_297, "A", "G", LINEAGE_SOLID),
            (17, 39_724_728, "A", "AGCATACGTGATG", LINEAGE_SOLID),
            (2, 25_234_373, "C", "T", LINEAGE_HEME),
            (9, 5_073_770, "G", "T", LINEAGE_HEME),
            (20, 32_434_638, "A", "AG", LINEAGE_HEME),
            (2, 197_402_110, "T", "C", LINEAGE_HEME),
            (17, 76_736_877, "G", "T", LINEAGE_HEME),
            (5, 171_410_539, "C", "CTCTG", LINEAGE_HEME),
            (17, 7_674_220, "C", "T", LINEAGE_SOLID | LINEAGE_HEME),
            (12, 25_245_350, "C", "T", LINEAGE_SOLID | LINEAGE_HEME),
            (7, 140_753_336, "A", "T", LINEAGE_SOLID | LINEAGE_HEME),
            (2, 208_248_388, "C", "T", LINEAGE_SOLID | LINEAGE_HEME),
        ] {{
            let entry = lookup_builtin_by_id(BuiltinAssembly::Grch38, cid, pos1, r, a)
                .expect("canonical GRCh38 lineage check entry");
            assert_eq!(
                entry.source_mask & LINEAGE_ALL_MASK,
                exp_lin,
                "unexpected GRCh38 lineage mask for cid={{cid}}:{{pos1}} {{r}}>{{a}}"
            );
        }}
    }}

    #[test]
    fn builtin_hotspot_canonical_drivers_grch37() {{
        // Real-data provenance: canonical somatic driver coordinates verified on human_g1k_v37.fasta.
        let required_37: &[(&str, &str, u32, &str, &str)] = &[
            ("KRAS G12D", "12", 25_398_284, "C", "T"),
            ("KRAS G12C", "12", 25_398_285, "C", "A"),
            ("KRAS G13D", "12", 25_398_281, "C", "T"),
            ("KRAS Q61H", "12", 25_380_275, "T", "A"),
            ("BRAF V600E", "7", 140_453_136, "A", "T"),
            ("EGFR L858R", "7", 55_259_515, "T", "G"),
            ("EGFR T790M", "7", 55_249_071, "C", "T"),
            ("EGFR C797S", "7", 55_249_091, "T", "A"),
            ("EGFR ex19del", "7", 55_242_465, "GGAATTAAGAGAAGCA", "G"),
            ("EGFR ex20ins", "7", 55_249_010, "G", "GACAACCCCC"),
            ("PIK3CA E542K", "3", 178_936_082, "G", "A"),
            ("PIK3CA E545K", "3", 178_936_091, "G", "A"),
            ("PIK3CA H1047R", "3", 178_952_085, "A", "G"),
            ("NRAS Q61R", "1", 115_256_529, "T", "C"),
            ("AKT1 E17K", "14", 105_246_551, "C", "T"),
            ("ERBB2 Y772_A775dup", "17", 37_880_981, "A", "AGCATACGTGATG"),
            ("TP53 R175H", "17", 7_578_406, "C", "T"),
            ("TP53 Y220C", "17", 7_578_190, "T", "C"),
            ("TP53 G245S", "17", 7_577_548, "C", "T"),
            ("TP53 R248Q", "17", 7_577_538, "C", "T"),
            ("TP53 R248W", "17", 7_577_539, "G", "A"),
            ("TP53 R273H", "17", 7_577_120, "C", "T"),
            ("TP53 R273C", "17", 7_577_121, "G", "A"),
            ("TP53 R282W", "17", 7_577_094, "G", "A"),
            ("IDH1 R132H", "2", 209_113_112, "C", "T"),
            ("IDH2 R140Q", "15", 90_631_934, "C", "T"),
            ("IDH2 R172K", "15", 90_631_838, "C", "T"),
            ("JAK2 V617F", "9", 5_073_770, "G", "T"),
            ("NPM1 W288fs type A", "5", 170_837_543, "C", "CTCTG"),
            ("DNMT3A R882H", "2", 25_457_242, "C", "T"),
            ("DNMT3A R882C", "2", 25_457_243, "G", "A"),
            ("SF3B1 K700E", "2", 198_266_834, "T", "C"),
            ("SRSF2 P95H", "17", 74_732_959, "G", "T"),
            ("U2AF1 S34F", "21", 44_524_456, "G", "A"),
            ("U2AF1 Q157P", "21", 44_514_777, "T", "G"),
            ("MYD88 L265P", "3", 38_182_641, "T", "C"),
            ("TERT C228T", "5", 1_295_228, "G", "A"),
            ("TERT C250T", "5", 1_295_250, "G", "A"),
            ("ESR1 Y537S", "6", 152_419_923, "A", "C"),
            ("ESR1 D538G", "6", 152_419_926, "A", "G"),
        ];
        for &(label, ch, pos1, r, a) in required_37 {{
            assert!(
                contains_builtin(BuiltinAssembly::Grch37, ch, pos1, r, a),
                "missing canonical GRCh37 driver {{label}} ({{ch}}:{{pos1}} {{r}}>{{a}})"
            );
            let prefixed = format!("chr{{ch}}");
            assert!(contains_builtin(
                BuiltinAssembly::Grch37,
                &prefixed,
                pos1,
                r,
                a
            ));
        }}
        for &(ch, pos1, r, a, exp_lin) in &[
            ("7", 55_259_515u32, "T", "G", LINEAGE_SOLID),
            ("3", 178_952_085, "A", "G", LINEAGE_SOLID),
            ("17", 37_880_981, "A", "AGCATACGTGATG", LINEAGE_SOLID),
            ("2", 25_457_242, "C", "T", LINEAGE_HEME),
            ("9", 5_073_770, "G", "T", LINEAGE_HEME),
            ("20", 31_022_441, "A", "AG", LINEAGE_HEME),
            ("2", 198_266_834, "T", "C", LINEAGE_HEME),
            ("17", 74_732_959, "G", "T", LINEAGE_HEME),
            ("5", 170_837_543, "C", "CTCTG", LINEAGE_HEME),
            ("17", 7_577_538, "C", "T", LINEAGE_SOLID | LINEAGE_HEME),
            ("12", 25_398_284, "C", "T", LINEAGE_SOLID | LINEAGE_HEME),
            ("7", 140_453_136, "A", "T", LINEAGE_SOLID | LINEAGE_HEME),
            ("2", 209_113_112, "C", "T", LINEAGE_SOLID | LINEAGE_HEME),
        ] {{
            let entry = lookup_builtin(BuiltinAssembly::Grch37, ch, pos1, r, a)
                .expect("canonical GRCh37 lineage check entry");
            assert_eq!(
                entry.source_mask & LINEAGE_ALL_MASK,
                exp_lin,
                "unexpected GRCh37 lineage mask for {{ch}}:{{pos1}} {{r}}>{{a}}"
            );
        }}
    }}

    #[test]
    fn builtin_hotspot_scrubs_silent_and_common_polymorphisms() {{
        // Real-data provenance: common benign TP53 P72R polymorphism (rs1042522, AF > 0.60)
        // and silent BRAF V600V (GTG>GTA) must never appear in either assembly.
        assert!(!contains_builtin(
            BuiltinAssembly::Grch38,
            "chr17",
            7_676_154,
            "G",
            "C"
        ));
        assert!(!contains_builtin(
            BuiltinAssembly::Grch37,
            "17",
            7_579_472,
            "G",
            "C"
        ));
        assert!(!contains_builtin(
            BuiltinAssembly::Grch38,
            "chr7",
            140_753_335,
            "C",
            "T"
        ));
        assert!(!contains_builtin(
            BuiltinAssembly::Grch37,
            "7",
            140_453_135,
            "C",
            "T"
        ));
        // KRAS silent G12G (GGT>GGC: chr12:25245349 A>G on GRCh38)
        assert!(!contains_builtin(
            BuiltinAssembly::Grch38,
            "chr12",
            25_245_349,
            "A",
            "G"
        ));
        // Non-canonical contig names return None cleanly without panicking.
        assert_eq!(canonical_chrom_id("chrUn_gl000220"), None);
        assert_eq!(canonical_chrom_id("HLA-A*01:01:01:01"), None);
        assert!(!contains_builtin(
            BuiltinAssembly::Grch38,
            "chrUn_gl000220",
            100,
            "A",
            "T"
        ));
    }}

    #[test]
    fn builtin_hotspot_chrom_roundtrip() {{
        for cid in 1u8..=25u8 {{
            let u = chrom_id_to_ucsc(cid).expect("valid ucsc");
            let b = chrom_id_to_b37(cid).expect("valid b37");
            assert_eq!(canonical_chrom_id(u), Some(cid));
            assert_eq!(canonical_chrom_id(b), Some(cid));
        }}
        assert_eq!(canonical_chrom_id("M"), Some(25));
        assert_eq!(canonical_chrom_id("chrMT"), Some(25));
        assert_eq!(chrom_id_to_ucsc(0), None);
        assert_eq!(chrom_id_to_ucsc(26), None);
        assert_eq!(chrom_id_to_b37(0), None);
        assert_eq!(chrom_id_to_b37(26), None);
    }}
}}
'''


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--download", action="store_true", help="Download missing raw source datasets into --cache-dir")
    ap.add_argument("--check", action="store_true", help="Fail if --out differs from generated output")
    ap.add_argument("--cache-dir", type=Path, default=Path("scratch/g4/v120/raw/hotspots"))
    ap.add_argument("--grch38-fa", type=Path, default=Path("scratch/g4/ref/d1vd1/GRCh38.d1.vd1.fa"))
    ap.add_argument("--grch37-fa", type=Path, default=Path("scratch/g4/ref/grch37/human_g1k_v37.fasta"))
    ap.add_argument("--out", type=Path, default=Path("crates/vardictrust-core/src/hotspot_builtin.rs"))
    args = ap.parse_args()

    cache_dir = _validate_path(args.cache_dir, "--cache-dir")
    grch38_fa = _validate_path(args.grch38_fa, "--grch38-fa")
    grch38_fai = _resolve_fasta_fai(args.grch38_fa, grch38_fa, "--grch38-fa")
    grch37_fa = _validate_path(args.grch37_fa, "--grch37-fa")
    grch37_fai = _resolve_fasta_fai(args.grch37_fa, grch37_fa, "--grch37-fa")
    out_path = _validate_path(args.out, "--out")

    if args.download:
        download_missing(cache_dir)

    for fname, _ in UPSTREAM_FILES:
        p = _safe_child(cache_dir, fname)
        if not p.is_file() or p.stat().st_size == 0:
            raise FileNotFoundError(f"Missing cached input {p}; re-run with --download")

    print("[1/7] Opening GRCh38 & GRCh37 FASTA indices and UCSC LiftOver chains...")
    fa38 = FaiFasta(grch38_fa, grch38_fai)
    fa37 = FaiFasta(grch37_fa, grch37_fai)
    lift_37_to_38 = ChainLifter(_safe_child(cache_dir, "hg19ToHg38.over.chain.gz"))
    lift_38_to_37 = ChainLifter(_safe_child(cache_dir, "hg38ToHg19.over.chain.gz"))

    print("[2/7] Loading GENCODE v19 (GRCh37) & v46 (GRCh38) CDS transcript models...")
    tx37_by_id, tx37_by_gene = load_genepred_cds(_safe_child(cache_dir, "wgEncodeGencodeCompV19.txt.gz"))
    tx38_by_id, tx38_by_gene = load_genepred_cds(_safe_child(cache_dir, "wgEncodeGencodeCompV46.txt.gz"))
    lin_spans_37 = load_lineage_gene_spans(_safe_child(cache_dir, "wgEncodeGencodeCompV19.txt.gz"))
    lin_spans_38 = load_lineage_gene_spans(_safe_child(cache_dir, "wgEncodeGencodeCompV46.txt.gz"))
    print(f"      GENCODE v19: {len(tx37_by_id)} coding tx ({len(tx37_by_gene)} genes); "
          f"v46: {len(tx38_by_id)} coding tx ({len(tx38_by_gene)} genes)")

    cat37: dict[tuple[int, int, str, str], int] = defaultdict(int)
    cat38: dict[tuple[int, int, str, str], int] = defaultdict(int)
    # Track explicit curated splice/non-coding alleles that should not be flagged by coding-only synonym checks
    curated_exact_37: set[tuple[int, int, str, str]] = set()
    curated_exact_38: set[tuple[int, int, str, str]] = set()
    scrub = Counter()

    def add_37(allele: tuple[int, int, str, str] | None, mask: int, keep_exact: bool = False) -> bool:
        if allele is None:
            return False
        cat37[allele] |= mask
        if keep_exact:
            curated_exact_37.add(allele)
        return True

    def add_38(allele: tuple[int, int, str, str] | None, mask: int, keep_exact: bool = False) -> bool:
        if allele is None:
            return False
        cat38[allele] |= mask
        if keep_exact:
            curated_exact_38.add(allele)
        return True

    # ------------------------------------------------------------------
    # Source 1: MSK CancerHotspots v2 (SNV-hotspots + INDEL-hotspots)
    # ------------------------------------------------------------------
    print("[3/7] Parsing Source 1 — MSK CancerHotspots v2 & Source 2 — 3D-Hotspots...")
    ch_api = json.loads(_safe_child(cache_dir, "cancerhotspots_api_single.json").read_text(encoding="utf-8"))
    ch_gene_tx: dict[str, str] = {}
    for item in ch_api:
        g = item.get("hugoSymbol", "")
        t = (item.get("transcriptId") or "").split(".", 1)[0]
        if g and t:
            ch_gene_tx[g] = t

    wb_ch = parse_biff8_xls(_safe_child(cache_dir, "hotspots_v2.xls"))
    snv_tbl = wb_ch["SNV-hotspots"]
    snv_hdr = {str(h): idx for idx, h in enumerate(snv_tbl[0])}
    ch_snv_count = 0
    seen_ch_codon: set[tuple[str, str]] = set()
    for row in snv_tbl[1:]:
        gene = str(row[snv_hdr["Hugo_Symbol"]]).strip()
        if not gene:
            continue
        judgement = str(row[snv_hdr["judgement"]]).strip().upper()
        if judgement and judgement != "RETAIN":
            continue
        aa_pos_s = str(row[snv_hdr["Amino_Acid_Position"]]).strip()
        ref_aa_raw = str(row[snv_hdr["Reference_Amino_Acid"]]).strip().split(":", 1)[0]
        var_aa_raw = str(row[snv_hdr["Variant_Amino_Acid"]]).strip().split(":", 1)[0]
        if "splice" in aa_pos_s.lower() or "splice" in var_aa_raw.lower() or not aa_pos_s.isdigit():
            scrub["noncoding_codon_scrubbed"] += 1
            continue
        if ref_aa_raw not in STD_AA or var_aa_raw not in ALT_AA:
            scrub["noncoding_codon_scrubbed"] += 1
            continue
        if ref_aa_raw == var_aa_raw:
            scrub["silent_scrubbed"] += 1
            continue
        aa_pos = int(aa_pos_s)
        gpos_field = str(row[snv_hdr["Genomic_Position"]]).strip()
        gpos_pairs: list[tuple[int, int]] = []
        for tok in gpos_field.split("|"):
            if ":" in tok:
                c_s, p_s = tok.split("_", 1)[0].split(":", 1)
                cid = CHROM_TO_ID.get(c_s)
                if cid is not None and p_s.isdigit():
                    gpos_pairs.append((cid, int(p_s)))

        # Locate exact coding transcript matching `ref_aa_raw` (preferring official transcriptId)
        tx = tx37_by_id.get(ch_gene_tx.get(gene, ""))
        if tx is not None:
            rc = tx.ref_codon(fa37, aa_pos)
            if rc is None or CODON_TABLE.get(rc[0]) != ref_aa_raw:
                tx = None
        if tx is None:
            gp_set = set(gpos_pairs)
            for cand in tx37_by_gene.get(gene, []):
                rc = cand.ref_codon(fa37, aa_pos)
                if rc is not None and CODON_TABLE.get(rc[0]) == ref_aa_raw:
                    if not gp_set or (set(rc[1]) & gp_set):
                        tx = cand
                        break
        # 1a. Parse exact observed `Codon_Change` once per `(gene, aa_pos)` (captures MNVs too)
        if (gene, aa_pos_s) not in seen_ch_codon and gpos_pairs:
            seen_ch_codon.add((gene, aa_pos_s))
            cid0 = gpos_pairs[0][0]
            strand = tx.strand if tx is not None else (
                tx37_by_gene[gene][0].strand if gene in tx37_by_gene else "+"
            )
            for al in parse_cancerhotspots_codon_change(
                fa37, strand, cid0, [p for c, p in gpos_pairs if c == cid0],
                str(row[snv_hdr["Codon_Change"]]), is_indel=False,
            ):
                if add_37(al, SRC_CANCER_HOTSPOTS):
                    ch_snv_count += 1
        # 1b. Also emit Hamming-1 SNVs for observed `(ref_aa -> var_aa)` when transcript verified
        if tx is not None:
            for al in tx.hamming1_snvs(fa37, aa_pos, ref_aa_raw, var_aa_raw):
                norm = normalize_allele(fa37, *al)
                if add_37(norm, SRC_CANCER_HOTSPOTS):
                    ch_snv_count += 1
        else:
            scrub["ch_unmapped_tx"] += 1

    # INDEL-hotspots sheet
    ind_tbl = wb_ch["INDEL-hotspots"]
    ind_hdr = {str(h): idx for idx, h in enumerate(ind_tbl[0])}
    seen_ind_key: set[tuple[str, str]] = set()
    ch_indel_count = 0
    for row in ind_tbl[1:]:
        gene = str(row[ind_hdr["Hugo_Symbol"]]).strip()
        if not gene:
            continue
        judgement = str(row[ind_hdr["judgement"]]).strip().upper()
        if judgement and judgement != "RETAIN":
            continue
        aa_pos_s = str(row[ind_hdr["Amino_Acid_Position"]]).strip()
        if (gene, aa_pos_s) in seen_ind_key:
            continue
        seen_ind_key.add((gene, aa_pos_s))
        gpos_field = str(row[ind_hdr["Genomic_Position"]]).strip()
        gpos_pairs = []
        for tok in gpos_field.split("|"):
            if ":" in tok:
                c_s, p_s = tok.split("_", 1)[0].split(":", 1)
                cid = CHROM_TO_ID.get(c_s)
                if cid is not None and p_s.isdigit():
                    gpos_pairs.append((cid, int(p_s)))
        if not gpos_pairs:
            continue
        cid0 = gpos_pairs[0][0]
        tx = tx37_by_id.get(ch_gene_tx.get(gene, ""))
        strand = tx.strand if tx is not None else (
            tx37_by_gene[gene][0].strand if gene in tx37_by_gene else "+"
        )
        for al in parse_cancerhotspots_codon_change(
            fa37, strand, cid0, [p for c, p in gpos_pairs if c == cid0],
            str(row[ind_hdr["Codon_Change"]]), is_indel=True,
        ):
            if add_37(al, SRC_CANCER_HOTSPOTS, keep_exact=True):
                ch_indel_count += 1

    # ------------------------------------------------------------------
    # Source 2: 3D-Hotspots (`3d_hotspots.xls` Table S5 + API transcriptId)
    # ------------------------------------------------------------------
    d3_api = json.loads(_safe_child(cache_dir, "3d_hotspots_api_single.json").read_text(encoding="utf-8"))
    d3_gene_tx: dict[str, str] = {}
    for item in d3_api:
        g = item.get("hugoSymbol", "")
        t = (item.get("transcriptId") or "").split(".", 1)[0]
        if g and t:
            d3_gene_tx[g] = t
    wb_3d = parse_biff8_xls(_safe_child(cache_dir, "3d_hotspots.xls"))
    s5 = wb_3d["Table S5"]
    # Also resolve per-gene best transcript if `d3_gene_tx` misses a gene
    d3_rows: list[tuple[str, str, str, int]] = []
    d3_by_gene_checks: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for row in s5[1:]:
        gene = str(row[0]).strip()
        ref_aa = str(row[1]).strip()
        var_aa = str(row[2]).strip()
        pos_s = str(row[3]).strip()
        if not gene or not pos_s.isdigit():
            scrub["noncoding_codon_scrubbed"] += 1
            continue
        if ref_aa not in STD_AA or var_aa not in ALT_AA:
            scrub["noncoding_codon_scrubbed"] += 1
            continue
        if ref_aa == var_aa:
            scrub["silent_scrubbed"] += 1
            continue
        ap = int(pos_s)
        d3_rows.append((gene, ref_aa, var_aa, ap))
        d3_by_gene_checks[gene].append((ap, ref_aa))

    d3_resolved_tx: dict[str, TranscriptCDS] = {}
    for gene, checks in d3_by_gene_checks.items():
        pref = tx37_by_id.get(d3_gene_tx.get(gene, ""))
        if pref is not None:
            hits = sum(
                1 for ap, ra in checks[:20]
                if (rc := pref.ref_codon(fa37, ap)) is not None and CODON_TABLE.get(rc[0]) == ra
            )
            if hits == len(checks[:20]):
                d3_resolved_tx[gene] = pref
                continue
        best_tx = None
        best_hits = 0
        for cand in tx37_by_gene.get(gene, []):
            hits = sum(
                1 for ap, ra in checks[:25]
                if (rc := cand.ref_codon(fa37, ap)) is not None and CODON_TABLE.get(rc[0]) == ra
            )
            if hits > best_hits:
                best_hits = hits
                best_tx = cand
        if best_tx is not None and best_hits > 0:
            d3_resolved_tx[gene] = best_tx

    d3_added = 0
    for gene, ref_aa, var_aa, ap in d3_rows:
        tx = d3_resolved_tx.get(gene)
        if tx is None:
            scrub["d3_unmapped_tx"] += 1
            continue
        snvs = tx.hamming1_snvs(fa37, ap, ref_aa, var_aa)
        if not snvs:
            # Verify whether `ref_aa` mismatched (isoform discrepancy -> skip, never guess)
            rc = tx.ref_codon(fa37, ap)
            if rc is None or CODON_TABLE.get(rc[0]) != ref_aa:
                scrub["noncoding_codon_scrubbed"] += 1
            continue
        for al in snvs:
            if add_37(normalize_allele(fa37, *al), SRC_HOTSPOTS_3D):
                d3_added += 1
    print(f"      CancerHotspots hits: snv={ch_snv_count}, indel={ch_indel_count}; 3D-Hotspots hits={d3_added}")

    # ------------------------------------------------------------------
    # Source 3: CIViC accepted VCF (CC0, GRCh37 native)
    # ------------------------------------------------------------------
    print("[4/7] Parsing Source 3 — CIViC (CC0) & Source 5 — DoCM (CC BY 4.0)...")
    civic_added = 0
    with _safe_child(cache_dir, "civic_accepted.vcf").open("r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            cid = CHROM_TO_ID.get(p[0])
            if cid is None:
                continue
            info = p[7]
            # Scrub CIViC rows whose CSQ entries are purely synonymous or purely Benign
            csq_vals = [t[4:] for t in info.split(";") if t.startswith("CSQ=")]
            if csq_vals:
                conseqs = set()
                for rec in csq_vals[0].split(","):
                    fields = rec.split("|")
                    if len(fields) > 1 and fields[1]:
                        for c in fields[1].split("&"):
                            conseqs.add(c.strip().lower().replace(" ", "_"))
                if conseqs and conseqs <= {"synonymous_variant"}:
                    scrub["silent_scrubbed"] += 1
                    continue
            for alt in p[4].split(","):
                norm = normalize_allele(fa37, cid, int(p[1]), p[3], alt)
                if add_37(norm, SRC_CIVIC, keep_exact=True):
                    civic_added += 1

    # ------------------------------------------------------------------
    # Source 5: DoCM curated variants (CC BY 4.0, GRCh37 native)
    # ------------------------------------------------------------------
    docm_silent: set[tuple[int, int, str, str]] = set()
    with gzip.open(_safe_child(cache_dir, "docm_variants.tsv.gz"), "rt", encoding="utf-8", errors="replace") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        hmap = {k: i for i, k in enumerate(hdr)}
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) <= hmap.get("mutation_type", 8):
                continue
            mt = p[hmap["mutation_type"]].lower()
            if "silent" in mt or "synonymous" in mt:
                cid = CHROM_TO_ID.get(p[hmap["chromosome"]])
                if cid is not None and p[hmap["start"]].isdigit():
                    docm_silent.add((cid, int(p[hmap["start"]]), p[hmap["read"]].upper(), p[hmap["variant"]].upper()))
    docm_added = 0
    with gzip.open(_safe_child(cache_dir, "docm_variants.vcf.gz"), "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            cid = CHROM_TO_ID.get(p[0])
            if cid is None:
                continue
            pos1 = int(p[1])
            ref = p[3].upper()
            for alt in p[4].upper().split(","):
                if (cid, pos1, ref, alt) in docm_silent:
                    scrub["silent_scrubbed"] += 1
                    continue
                norm = normalize_allele(fa37, cid, pos1, ref, alt)
                if add_37(norm, SRC_DOCM, keep_exact=True):
                    docm_added += 1
    print(f"      CIViC hits={civic_added}; DoCM hits={docm_added}")

    # ------------------------------------------------------------------
    # Source 6: Clonal Hematopoiesis (CHIP — Jaiswal 2014 / Bick 2020 / Blood 2023)
    # ------------------------------------------------------------------
    print("[5/7] Parsing Source 6 — CHIP (Jaiswal 2014 / Bick 2020 / Vlasschaert 2023)...")
    aa_re = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY*])$")
    chip_rows: list[tuple[str, str, int, str]] = []
    chip_checks: dict[str, list[tuple[int, str]]] = defaultdict(list)
    with zipfile.ZipFile(_safe_child(cache_dir, "briansha_whitelist.zip")) as zf:
        txt = zf.read("whitelist_filter_20230531/CHIP_missense_vars_cv_08262022.txt").decode("utf-8", errors="replace")
        for ln in txt.splitlines()[1:]:
            parts = ln.strip().split("\t")
            if len(parts) < 2:
                continue
            gene, aachg = parts[0].strip(), parts[1].strip()
            m = aa_re.match(aachg)
            if not m:
                scrub["noncoding_codon_scrubbed"] += 1
                continue
            ra, ap_s, va = m.groups()
            if ra == va:
                scrub["silent_scrubbed"] += 1
                continue
            ap = int(ap_s)
            chip_rows.append((gene, ra, ap, va))
            chip_checks[gene].append((ap, ra))

    chip_tx: dict[str, TranscriptCDS] = {}
    for gene, checks in chip_checks.items():
        best_tx = None
        best_hits = 0
        for cand in tx37_by_gene.get(gene, []):
            hits = sum(
                1 for ap, ra in checks
                if (rc := cand.ref_codon(fa37, ap)) is not None and CODON_TABLE.get(rc[0]) == ra
            )
            if hits > best_hits:
                best_hits = hits
                best_tx = cand
        if best_tx is not None and best_hits > 0:
            chip_tx[gene] = best_tx

    chip_added = 0
    for gene, ra, ap, va in chip_rows:
        tx = chip_tx.get(gene)
        if tx is None:
            scrub["chip_unmapped_tx"] += 1
            continue
        snvs = tx.hamming1_snvs(fa37, ap, ra, va)
        if not snvs:
            rc = tx.ref_codon(fa37, ap)
            if rc is None or CODON_TABLE.get(rc[0]) != ra:
                scrub["noncoding_codon_scrubbed"] += 1
            continue
        for al in snvs:
            if add_37(normalize_allele(fa37, *al), SRC_CHIP):
                chip_added += 1

    # Recurrent canonical CHIP indel hotspots (Jaiswal 2014 Table S2 / Bick 2020 Table S2)
    for cid, pos1, ref, alt, label in CANONICAL_CHIP_INDELS_GRCH37:
        norm = normalize_allele(fa37, cid, pos1, ref, alt)
        if norm is None:
            raise RuntimeError(f"Canonical CHIP indel failed GRCh37 REF verify: {label} ({cid}:{pos1} {ref}>{alt})")
        add_37(norm, SRC_CHIP, keep_exact=True)
        chip_added += 1
    print(f"      CHIP hits={chip_added} (incl. {len(CANONICAL_CHIP_INDELS_GRCH37)} canonical CHIP indels)")

    # ------------------------------------------------------------------
    # Source 4: NCBI ClinVar ONC/SCI + Global Benign & AF_popmax >= 0.01 Scrubbing
    # ------------------------------------------------------------------
    # Pre-lift GRCh37 candidates to build exact 512-bp neighbor bins for fast ClinVar scrub I/O
    bins_37 = {(c, p // 512) for (c, p, _, _) in cat37}
    prelift_38: dict[tuple[int, int, str, str], tuple[int, int, str, str]] = {}
    for al37 in cat37:
        lifted = lift_37_to_38.lift_allele(fa38, *al37)
        if lifted is not None:
            prelift_38[al37] = lifted
    bins_38 = {(c, p // 512) for (c, p, _, _) in prelift_38.values()}

    print("[6/7] Streaming Source 4 — NCBI ClinVar GRCh38 & GRCh37 (ONC/SCI + Benign/AF scrub)...")
    cv38_onc, cv38_ben, cv38_af, cv38_st = parse_clinvar(
        _safe_child(cache_dir, "clinvar_GRCh38.vcf.gz"), fa38, cand_bins=bins_38
    )
    cv37_onc, cv37_ben, cv37_af, cv37_st = parse_clinvar(
        _safe_child(cache_dir, "clinvar_GRCh37.vcf.gz"), fa37, cand_bins=bins_37
    )
    scrub["silent_scrubbed"] += cv38_st["clinvar_silent_scrubbed"] + cv37_st["clinvar_silent_scrubbed"]
    for al in cv38_onc:
        add_38(al, SRC_CLINVAR, keep_exact=True)
    for al in cv37_onc:
        add_37(al, SRC_CLINVAR, keep_exact=True)
    print(f"      ClinVar GRCh38: onc/sci={len(cv38_onc)}, benign_deny={len(cv38_ben)}, af>=0.01_deny={len(cv38_af)}")
    print(f"      ClinVar GRCh37: onc/sci={len(cv37_onc)}, benign_deny={len(cv37_ben)}, af>=0.01_deny={len(cv37_af)}")

    # ------------------------------------------------------------------
    # Dual-Assembly Liftover, Cross-Scrubbing & 100% FASTA REF-Verification
    # ------------------------------------------------------------------
    print("[7/7] Liftover pairing, scrubbing (silent / Benign / AF>=0.01), & 100% FASTA REF verification...")
    # Lift all GRCh37 alleles -> GRCh38 (reusing pre-lifted map)
    for al37, mask in list(cat37.items()):
        lifted = prelift_38.get(al37)
        if lifted is None and al37 not in prelift_38:
            lifted = lift_37_to_38.lift_allele(fa38, *al37)
        if lifted is not None:
            add_38(lifted, mask, keep_exact=(al37 in curated_exact_37))
        else:
            scrub["lift_37_to_38_dropped"] += 1

    # Lift GRCh38-only alleles (e.g. ClinVar GRCh38) -> GRCh37
    for al38, mask in list(cat38.items()):
        lifted = lift_38_to_37.lift_allele(fa37, *al38)
        if lifted is not None:
            add_37(lifted, mask, keep_exact=(al38 in curated_exact_38))
        else:
            scrub["lift_38_to_37_dropped"] += 1

    # Also build cross-lifted denylists so benign/common status on either assembly scrubs both
    deny_ben_38 = set(cv38_ben)
    deny_af_38 = set(cv38_af)
    deny_ben_37 = set(cv37_ben)
    deny_af_37 = set(cv37_af)

    def scrub_catalog(
        cat: dict[tuple[int, int, str, str], int],
        curated_exact: set[tuple[int, int, str, str]],
        deny_ben: set[tuple[int, int, str, str]],
        deny_af: set[tuple[int, int, str, str]],
        other_ben: set[tuple[int, int, str, str]],
        other_af: set[tuple[int, int, str, str]],
        lifter: ChainLifter,
        other_fa: FaiFasta,
        fa: FaiFasta,
        by_gene: dict[str, list[TranscriptCDS]],
        label: str,
    ) -> list[tuple[int, int, str, str, int]]:
        snv_positions = {(c, p) for (c, p, r, a) in cat if len(r) == 1 and len(a) == 1}
        pos_idx = build_coding_pos_index(by_gene, fa, snv_positions)
        kept: list[tuple[int, int, str, str, int]] = []
        for al in sorted(cat.keys()):
            mask = cat[al]
            cid, pos1, ref, alt = al
            # 1. Common polymorphism AF_popmax >= 0.01 (unconditional)
            lifted = lifter.lift_allele(other_fa, *al)
            if al in deny_af or (lifted is not None and lifted in other_af):
                scrub["common_af_scrubbed"] += 1
                scrub[f"common_af_scrubbed_{label}"] += 1
                continue
            # 2. ClinVar Benign / Likely_benign / Tier_IV
            if al in deny_ben or (lifted is not None and lifted in other_ben):
                scrub["benign_scrubbed"] += 1
                scrub[f"benign_scrubbed_{label}"] += 1
                continue
            # 3. Silent p.X=X SNV check on codon-expanded entries (skipping explicit curated splice/promoter hits)
            if al not in curated_exact and is_purely_synonymous_snv(fa, pos_idx, cid, pos1, ref, alt):
                scrub["silent_scrubbed"] += 1
                scrub[f"silent_scrubbed_{label}"] += 1
                continue
            # 4. Final strict 100% FASTA REF verification (paranoia invariant)
            obs_ref = fa.fetch(cid, pos1, len(ref))
            if obs_ref != ref:
                raise RuntimeError(
                    f"{label} REF verification failed at {cid}:{pos1}: expected {ref}, got {obs_ref}"
                )
            kept.append((cid, pos1, ref, alt, mask))
        return kept

    entries_38 = attach_lineage_bits(
        scrub_catalog(
            cat38, curated_exact_38, deny_ben_38, deny_af_38, deny_ben_37, deny_af_37,
            lift_38_to_37, fa37, fa38, tx38_by_gene, "GRCh38",
        ),
        lin_spans_38,
    )
    entries_37 = attach_lineage_bits(
        scrub_catalog(
            cat37, curated_exact_37, deny_ben_37, deny_af_37, deny_ben_38, deny_af_38,
            lift_37_to_38, fa38, fa37, tx37_by_gene, "GRCh37",
        ),
        lin_spans_37,
    )

    fa38.close()
    fa37.close()

    # Verify required canonical drivers on GRCh38
    set38 = {(c, p, r, a) for c, p, r, a, _ in entries_38}
    missing = [
        f"{lbl} (chr{c}:{p} {r}>{a})"
        for lbl, c, p, r, a in REQUIRED_CANONICAL_DRIVERS_GRCH38
        if (c, p, r, a) not in set38
    ]
    if missing:
        print("ERROR: Missing required canonical GRCh38 drivers:", file=sys.stderr)
        for m in missing:
            print(f"  - {m}", file=sys.stderr)
        return 1

    all_bits = (
        SRC_CANCER_HOTSPOTS,
        SRC_HOTSPOTS_3D,
        SRC_CIVIC,
        SRC_CLINVAR,
        SRC_DOCM,
        SRC_CHIP,
        LINEAGE_SOLID,
        LINEAGE_HEME,
    )
    src_counts_38 = {b: sum(1 for *_, m in entries_38 if m & b) for b in all_bits}
    src_counts_37 = {b: sum(1 for *_, m in entries_37 if m & b) for b in all_bits}
    input_digests = [(fn, sha256_file(_safe_child(cache_dir, fn))) for fn, _ in UPSTREAM_FILES]

    rust_src = format_rust_catalog(
        entries_38, entries_37, src_counts_38, src_counts_37, scrub, input_digests
    )

    print(f"Summary:")
    print(f"  GRCh38 unique REF-verified alleles: {len(entries_38)}  per-source={src_counts_38}")
    print(f"  GRCh37 unique REF-verified alleles: {len(entries_37)}  per-source={src_counts_37}")
    print(f"  Scrub stats: {dict(sorted(scrub.items()))}")
    print(f"  Generated Rust size: {len(rust_src):,} bytes ({rust_src.count(chr(10)):,} lines)")

    if args.check:
        existing = out_path.read_text(encoding="utf-8") if out_path.is_file() else ""
        if existing != rust_src:
            print(f"ERROR: {out_path} is out of sync with build_builtin_hotspots.py output", file=sys.stderr)
            return 1
        print(f"OK: {out_path} matches regenerated catalog byte-for-byte.")
        return 0

    out_dir = out_path.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    final_out = _safe_child(out_dir, out_path.name)
    tmp = _safe_child(out_dir, out_path.with_suffix(".rs.tmp").name)
    tmp.write_text(rust_src, encoding="utf-8")
    os.replace(tmp, final_out)
    print(f"Wrote {final_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
