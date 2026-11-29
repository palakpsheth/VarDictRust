# v1.2.0 Real-Data Sequencing Fixtures (`fixtures/v120/`)

Verbatim public-data reference windows (`REF`) and alignment records (`SAM`) extracted for deterministic integration testing of `Switch 42` (`consensus_bam_compat`), `--orientation-bias[=MAX_AF:MIN_SOB:MAX_OBP|annotate]`, and `--preset hifi|ont` (`AGENTS.md §0c`).

## Contents (`v120_real_loci.tsv.gz`)

1. **Modality 13 — Duplex & Simplex UMI Consensus (`SRR6109255` & `SRR13224675`, `fgumi 0.9.0` on `GRCh38.d1.vd1`):**
   - `tp53_r248q` (`chr17:7673791-7674433`): `tp53_r248q_tumor` (`PF1`, `20` duplex reads at `chr17:7674109 G>A` including `'N'`-masked consensus alignments with `NM > 8` due solely to low-depth consensus `'N'` bases) and `tp53_r248q_normal` (`B7`, `6` matched normal duplex reads including `B7:68641` with sub-3-bp leading `'N'` at local `62`).
   - `tp53_7669304` (`chr17:7669244-7669844`): `20` canonicalized `flag=99`/`147` duplex consensus reads (`aD:i >= 1`, `bD:i >= 1`) at `chr17:7669304 A>T`.
   - `srr13224675_pten` (`chr10:89010405-89010697`): `16` verbatim `SRR13224675_QGN1` `MI`-tagged simplex QIAseq SPE consensus reads sharing `5'` GSP start `chr10:89010465` across distinct `MI:Z:` molecular families (`56395`–`56402`).
2. **Modality 14 — Formalin-Fixed (24h FFPE) WES (`FDA SEQC2 HCC1395 / HCC1395BL` on `GRCh38.d1.vd1` `chr12`):**
   - `seqc2_ffpe_6983641` (`chr12:6983350-6983820`): `126` verbatim `FFX_IL_T_24h_1` reads spanning `chr12:6983641 G>A` (`F1R2`-skewed cytosine deamination artifact).
   - `seqc2_som_7081700` (`chr12:7081490-7082150`): `52` `FFX_IL_T_24h_1` tumor reads + `65` `FFX_IL_N_24h_2` normal reads spanning balanced true somatic SNV `chr12:7081700 C>T`.
3. **Modalities 15 & 16 — Long-Read PacBio HiFi & Oxford Nanopore (`NIST GIAB HG002` & `HG008-T` on `GRCh38_GIABv3` `chr20`):**
   - `hg002_hifi` (`chr20:9996363-10014383`): `2` verbatim PacBio HiFi Revio `--eqx` CCS reads (`HG002.hifi.chr20_10_11p5M.bam`), plus `hg002_hifi_sclip2885` (`1` verbatim read `m84039_230928_213653_s3/150738165/ccs` at `chr20:10000650` carrying a `2,885-bp` Q20+ 3' soft-clip exercising `MAX_LONG_READ_SCLIP_BASES = 2,048`).
   - `hg008_ont` (`chr20:10279131-10305249`): `2` verbatim `HG008-T` ONT R10.4.1 Dorado v0.3.4 reads (`37S..11S` and `35S..21S` dual-soft-clipped reads spanning somatic truth `chr20:10302797 A>T`).
   - `hg002_ont_ul` (`chr20:9996000-10120000`): `3` verbatim `HG002` PromethION ONT-UL ultra-long reads (`61.9 kbp`–`107.3 kbp`) exercising quantized `>= 64 KiB` interval-subtracted overhang FASTA loading and `Tiled == Untiled` parity.
