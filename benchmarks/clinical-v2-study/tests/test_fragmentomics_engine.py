#!/usr/bin/env python3
"""
Red-Green TDD suite for lib/fragmentomics_engine.py (Task A4):
- TierD1Geometry(ufec, fmed_alt_x2, fmed_ref_x2, alt_n, ref_n):
  * Mirrors 16-byte packed Rust summary; ZERO Tier D2 fields.
  * Properties fmed_alt, fmed_ref -> float | None.
- compute_locus_fragmentomics(bam_path, chrom, pos1, ref, alt, single_primer=False):
  * UFEC keys (start_5p, end_3p, consensus_mol_id[MI/UG]).
  * single_primer=True scores unprimed 3' end only (invariant to primed 5'-end jitter).
  * Grounded strictly on real VarDictJava testdata BAMs (172T_S8, MRE11a, HardClipInSV).
"""

from __future__ import annotations

import dataclasses
import pathlib
import uuid

import pysam
import pytest

STUDY_DIR = pathlib.Path(__file__).resolve().parent.parent
REPO_ROOT = STUDY_DIR.parent.parent
STUDY_CACHE_DIR = pathlib.Path("/mnt/media_backups/vardictrust-clinical-v2-study-cache")
VJ_BAMS_DIR = (
    REPO_ROOT
    / "VarDictJava"
    / "src"
    / "test"
    / "resources"
    / "com"
    / "astrazeneca"
    / "vardict"
    / "integrationtests"
)

BAM_172T_S8 = VJ_BAMS_DIR / "172T_S8.final.chr1_sliced_SOOBE.bam"
BAM_HARDCLIP_SV = VJ_BAMS_DIR / "HardClipInSV.S2.clipped.bam"
BAM_MRE11A = VJ_BAMS_DIR / "MRE11a.bam"
BAM_STRONGLOH_T = VJ_BAMS_DIR / "TumorA.StrongLOH.chr21.bam"

# Targets under test (Red phase fails before lib/fragmentomics_engine.py exists)
from lib.fragmentomics_engine import (  # noqa: E402
    TierD1Geometry,
    compute_locus_fragmentomics,
)


@pytest.fixture
def media_tmp_dir(tmp_path: pathlib.Path) -> pathlib.Path:
    resolved = tmp_path.resolve()
    if str(resolved).startswith("/mnt/media_backups/"):
        d = resolved / "work"
        d.mkdir(parents=True, exist_ok=True)
        return d
    fallback = STUDY_CACHE_DIR / "tmp" / f"pytest_a4_frag_{uuid.uuid4().hex[:10]}"
    fallback.mkdir(parents=True, exist_ok=True)
    return fallback


def test_tier_d1_geometry_schema_16b_and_zero_tier_d2_fields() -> None:
    field_names = tuple(f.name for f in dataclasses.fields(TierD1Geometry))
    assert field_names == ("ufec", "fmed_alt_x2", "fmed_ref_x2", "alt_n", "ref_n")

    # Zero Tier D2 fields (end-motif, nucleosome WPS, periodicity, DELFI ratios)
    forbidden_tier_d2 = (
        "end_motif",
        "motif_4mer",
        "mds",
        "wps",
        "fft_10bp",
        "delfi_ratio",
        "tss_coverage",
        "frag_histogram",
    )
    for bad_name in forbidden_tier_d2:
        assert not hasattr(TierD1Geometry, bad_name), f"Forbidden Tier D2 attribute {bad_name!r}"

    # 16-byte packed summary parity and exact half-integer median decoding
    g = TierD1Geometry(ufec=3, fmed_alt_x2=275, fmed_ref_x2=332, alt_n=4, ref_n=120)
    assert g.fmed_alt == pytest.approx(137.5)
    assert g.fmed_ref == pytest.approx(166.0)
    assert TierD1Geometry.STRUCT_SIZE_BYTES == 16
    raw = g.pack_16b()
    assert isinstance(raw, (bytes, bytearray))
    assert len(raw) == 16
    assert TierD1Geometry.unpack_16b(raw) == g

    # Zero-count sentinels decode to None
    g_empty = TierD1Geometry(ufec=0, fmed_alt_x2=0, fmed_ref_x2=0, alt_n=0, ref_n=0)
    assert g_empty.fmed_alt is None
    assert g_empty.fmed_ref is None


def test_172t_s8_real_mi_consensus_preserves_distinct_molecules() -> None:
    """
    On real 172T_S8.final.chr1_sliced_SOOBE.bam at 1:11182181 A>G:
    3 real paired consensus molecules (MI=9147, 9148, 9154) support ALT G;
    9147 and 9148 share identical fragment span (11182058..11182195, len=137),
    while 9154 has span (11182060..11182195, len=135).
    With MI in the UFEC key, all 3 molecules remain distinct (ufec == 3),
    while R1+R2 mate pairs of each molecule collapse cleanly (alt_n == 3).
    """
    assert BAM_172T_S8.is_file()
    res = compute_locus_fragmentomics(BAM_172T_S8, "1", 11182181, "A", "G", single_primer=False)
    assert isinstance(res, TierD1Geometry)
    assert res.alt_n == 3
    assert res.ufec == 3
    assert res.fmed_alt_x2 == 274
    assert res.fmed_alt == pytest.approx(137.0)
    assert res.ref_n >= 180
    assert res.fmed_ref is not None
    assert res.fmed_ref > 80.0


def test_172t_s8_cloned_ug_int_tag_and_untagged_collapse(media_tmp_dir: pathlib.Path) -> None:
    # Real-data provenance: verbatim reads cloned from VarDictJava/src/test/resources/
    # com/astrazeneca/vardict/integrationtests/172T_S8.final.chr1_sliced_SOOBE.bam
    # with MI:Z translated to UMI-tools UG:i (or stripped) to verify consensus_mol_id keying.
    ug_bam = media_tmp_dir / "172T_S8_ug_tag.bam"
    untagged_bam = media_tmp_dir / "172T_S8_untagged.bam"

    with pysam.AlignmentFile(BAM_172T_S8, "rb") as src:
        with (
            pysam.AlignmentFile(ug_bam, "wb", header=src.header) as dst_ug,
            pysam.AlignmentFile(untagged_bam, "wb", header=src.header) as dst_un,
        ):
            for rec in src.fetch(until_eof=True):
                rec_ug = pysam.AlignedSegment.fromstring(rec.to_string(), src.header)
                rec_un = pysam.AlignedSegment.fromstring(rec.to_string(), src.header)
                if rec_ug.has_tag("MI"):
                    mi_int = int(str(rec_ug.get_tag("MI")).split("/")[0])
                    rec_ug.set_tag("MI", None)
                    rec_ug.set_tag("UG", mi_int, value_type="i")
                if rec_un.has_tag("MI"):
                    rec_un.set_tag("MI", None)
                if rec_un.has_tag("UG"):
                    rec_un.set_tag("UG", None)
                dst_ug.write(rec_ug)
                dst_un.write(rec_un)

    pysam.index(str(ug_bam))
    pysam.index(str(untagged_bam))

    res_mi = compute_locus_fragmentomics(BAM_172T_S8, "1", 11182181, "A", "G")
    res_ug = compute_locus_fragmentomics(ug_bam, "1", 11182181, "A", "G")
    res_un = compute_locus_fragmentomics(untagged_bam, "1", 11182181, "A", "G")

    # UG:i reproduces MI:Z molecule resolution identically (ufec == 3)
    assert res_ug == res_mi
    assert res_ug.ufec == 3

    # Stripping MI/UG collapses 9147 and 9148 (identical 11182058..11182195) to 1 endpoint key -> ufec == 2
    assert res_un.alt_n == 3
    assert res_un.ufec == 2
    assert res_un.fmed_alt_x2 == 274


def test_single_primer_spe_scores_unprimed_3p_end_only(media_tmp_dir: pathlib.Path) -> None:
    # Real-data provenance: verbatim reads cloned from VarDictJava/src/test/resources/
    # com/astrazeneca/vardict/integrationtests/172T_S8.final.chr1_sliced_SOOBE.bam
    # (real SPE library where R1 reverse reads are primer-anchored at 11182195 and
    # unprimed 3' shear ends vary across 11182058, 11182060, ...).
    # Simulate 1-bp primed-end trimming jitter on untagged 9148 (primed end 11182195 -> 11182194)
    # while keeping its unprimed 3' end identical to 9147 (11182058).
    jitter_bam = media_tmp_dir / "172T_S8_spe_primed_jitter.bam"
    with pysam.AlignmentFile(BAM_172T_S8, "rb") as src:
        rows = []
        for rec in src.fetch(until_eof=True):
            c = pysam.AlignedSegment.fromstring(rec.to_string(), src.header)
            if c.has_tag("MI"):
                c.set_tag("MI", None)
            # On untagged molecule 9148 only, soft-clip 1 extra bp of the reverse-primed 5' end
            # (115M36S -> 114M37S, reference_end 11182195 -> 11182194) while keeping the verbatim
            # real sequence and unprimed 3' shear coordinate 11182058 fixed.
            if c.query_name == "molecular_consensus:9148":
                if c.is_reverse:
                    cig = list(c.cigartuples)
                    assert cig[0][0] == 0 and cig[-1][0] == 4
                    cig[0] = (0, cig[0][1] - 1)
                    cig[-1] = (4, cig[-1][1] + 1)
                    c.cigartuples = cig
                    c.template_length = -136
                else:
                    c.template_length = 136
            rows.append(c)

        rows.sort(key=lambda r: (r.reference_id, r.reference_start, r.query_name))
        with pysam.AlignmentFile(jitter_bam, "wb", header=src.header) as dst:
            for r in rows:
                dst.write(r)
    pysam.index(str(jitter_bam))

    # Standard paired-end mode sees primed-end jitter as a 3rd distinct (start_5p, end_3p) pair
    res_paired = compute_locus_fragmentomics(jitter_bam, "1", 11182181, "A", "G", single_primer=False)
    assert res_paired.alt_n == 3
    assert res_paired.ufec == 3

    # SPE single_primer=True scores unprimed 3' end ONLY (11182058 vs 11182060) -> ufec == 2
    res_spe = compute_locus_fragmentomics(jitter_bam, "1", 11182181, "A", "G", single_primer=True)
    assert res_spe.alt_n == 3
    assert res_spe.ufec == 2


def test_mre11a_two_primer_amplicon_collapse_and_indel_support() -> None:
    assert BAM_MRE11A.is_file()
    # Real amplicon SNV 11:94153295 C>A: 2 mate-concordant Q36/Q36 ALT fragments
    # (3 discordant single-mate Q14 errors are reconciled to Q32-Q36 REF mates),
    # sharing identical two-primer span (94153227..94153388, len=161) -> ufec == 1.
    res_snv = compute_locus_fragmentomics(BAM_MRE11A, "11", 94153295, "C", "A")
    assert res_snv.alt_n == 2
    assert res_snv.ufec == 1
    assert res_snv.fmed_alt_x2 == 322
    assert res_snv.fmed_alt == pytest.approx(161.0)
    assert res_snv.ref_n >= 350
    assert res_snv.fmed_ref == pytest.approx(161.0)

    # Real amplicon deletion 11:94153242 AT>A
    res_del = compute_locus_fragmentomics(BAM_MRE11A, "11", 94153242, "AT", "A")
    assert res_del.alt_n >= 5
    assert res_del.ufec >= 1
    assert res_del.ref_n >= 350
    assert res_del.fmed_alt is not None


def test_hardclip_insv_real_duplex_mi_and_zero_alt_sentinel() -> None:
    assert BAM_HARDCLIP_SV.is_file()
    # Real SNV chr7:1856273 C>T with duplex MI consensus tags
    res = compute_locus_fragmentomics(BAM_HARDCLIP_SV, "chr7", 1856273, "C", "T")
    assert res.alt_n >= 30
    assert res.ref_n >= 15
    assert res.ufec == res.alt_n
    assert res.fmed_alt is not None and res.fmed_alt > 100.0
    assert res.fmed_ref is not None and res.fmed_ref > 100.0

    # Zero-ALT allele at same real site must return fmed_alt=None, ufec=0, alt_n=0
    res_zero = compute_locus_fragmentomics(BAM_HARDCLIP_SV, "chr7", 1856273, "C", "G")
    assert res_zero.alt_n == 0
    assert res_zero.ufec == 0
    assert res_zero.fmed_alt_x2 == 0
    assert res_zero.fmed_alt is None
    assert res_zero.ref_n >= 15
    assert res_zero.fmed_ref is not None

    # Real insertion 21:11026644 C>CATAAG on TumorA.StrongLOH.chr21.bam
    res_ins = compute_locus_fragmentomics(BAM_STRONGLOH_T, "21", 11026644, "C", "CATAAG")
    assert res_ins.alt_n >= 2
    assert res_ins.ufec >= 2
    assert res_ins.fmed_alt is not None and res_ins.fmed_alt > 100.0
