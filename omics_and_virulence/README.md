# omics_and_virulence — genome, RNA-seq and infection-assay panels

Genome architecture and effector transcriptional landscape of PiNSL-19, the potato leaf
infection assay and the *N. benthamiana* transgenic-line assay. `../SSR_populations/`
covers the population-genetics figures.

| Result | Built by | Written to |
|---|---|---|
| Genome and effector-expression panels (Figure 3, Supplementary Figure S3) | notebook | `outputs/fig3/`, `outputs/fig_sup3/`, `outputs/fig_sup4/` |
| AVR read-depth profiles (Figure 3, panel D) and potato-assay panels (Figure 4) | notebook | `outputs/fig4/` |
| *N. benthamiana* assay (Figure 5, panel C) | notebook | `outputs/fig5/` |
| AVR-blb2 paralog family (Figure 5) | `avrblb2_family/` (own README) | `avrblb2_family/outputs/` |
| RT-qPCR vs RNA-seq regression (Supplementary Figure S4) | `qPCR_validation/` (own README) | `qPCR_validation/` |
| Supplementary Table S5 | `make_table_s5.py` | `../Sup_material/TableS5_gene_expression_PiNSL19.xlsx` |

Every panel is written on its own. How panels are arranged into the figures of the manuscript
is a presentation choice and is not part of this repository.

The notebook reads its read-mapping QC from CSVs in `inputs/`. Those are produced on the compute
cluster, from the BAM files, by `effector_mapping_qc/` and `avrblb2_pipeline/`, which need the
alignments and are not part of this repository; the sections below name their scripts so the
workflow can be followed, and every cell that uses them says what it does when the CSV is
absent.

Figure 3: **A** heterozygous allele-frequency histogram; **B** curated effector panel,
mean log2(TPM + 1), rows clustered (PITG_15278 and AVR-cap1b are not shown; AVR-smira2,
PITG_07558, is labeled AVR8); **C** WGS read depth over AVR1, AVR2
(PITG_08943 and PITG_22870, one panel, told apart by line style), AVR3a and AVR3b
(shared y axis, 0 to 1.1x the deepest position, 78x here); **D** gene copy number by
effector family.
(The panels were relettered at the revision; see the Panel D entry below.)

Figure 4: **A** potato leaf infection assay (Spunta / Innovator photos and % leaf area
affected); **B** map of the Argentine isolates and their phenotype on Innovator
(`../SSR_populations/outputs/s2/mapa_argentina_innovator.png`, drawn by the last section of
`../SSR_populations/haplotype_network_v4.R`); **C** AVR1/AVR2/AVR3a/AVR3b mean log2(TPM + 1).

## Layout

```
omics_and_virulence/
├── omics_and_virulence.ipynb   # the notebook -- run top to bottom
├── README.md
├── inputs/                     # all data the notebook reads
├── qPCR_validation/            # Supplementary Figure S4 (R script + data, own README)
└── outputs/                    # one file per panel, plus PNG/SVG previews
    ├── fig3/  fig4/  fig5/
    ├── fig_sup3/               # Supplementary Figure S3: volcano plots, expression modes
    └── fig_sup4/               # the copy-number bar chart and the mapping-QC panels
```

## Run

```
jupyter nbconvert --to notebook --execute --inplace omics_and_virulence.ipynb   # ~4 min
```

from this folder (the notebook uses paths relative to it). It refreshes `outputs/`. Run
`../SSR_populations/haplotype_network_v4.R` first if the Argentina map has to be regenerated.

## Notebook sections (details)

The notes below describe each analysis section. Panel letters in them refer to the figures of
the manuscript, for orientation only: the notebook writes each panel on its own.


- **Panel A** — heterozygous SNP allele-frequency distribution (ploidy
  evidence). Reads nQuire (`lrdmodel`) output and plots the bimodal
  allele-frequency histogram with reference lines at 1/3 and 2/3
  (triploid signature). Plotted in vertical/portrait format (allele
  frequency on the Y axis, number of sites on the X axis).
- **Panel D** — gene copy number by effector family (RxLR, Crinkler,
  apoplastic, ubiquitin, plus a genome-wide total).

  In the section "Gene copy number per effector family (Figure 3, panel D)"
  the notebook reads
  `inputs/gene_ploidy_v2_filtered.csv` and writes
  `outputs/fig_sup4/gene_ploidy_barplot.png`. That input is
  `inputs/gene_ploidy_v2.csv` cross-checked against the per-base coverage of the
  same whole-genome alignment, by
  `filter_cnv_calls.py`, in this folder. The
  allele-balance method of Knaus et al. (2020) infers copy number from the ratio
  of reference to alternate reads at heterozygous sites, so a gene without
  adequately covered sites gives it no input and the value it emits is not a
  measurement. Two classes are separated out:

  - **0** — no aligned read covers a single base of the CDS (`breadth_1x == 0`):
    **79 genes**, 72 of which had carried a call. AVR1 (PITG_16663) lands here,
    as do the AVRblb2 paralogs PITG_20301, PITG_20303 and PITG_09632 that the
    Figure 5A analysis independently calls absent.
  - **NA** — the CDS is covered but reaches 10x at no base: **153 genes**, 122 of
    which had carried a call. No estimate, but no evidence of absence either.

  `0` is defined by the observation, not the inference: zero aligned reads in a
  37–50x alignment is what absence looks like, but a copy diverged beyond the
  aligner's reach would appear the same and leaves no read whose mapping quality
  could separate the two.

  The file in `inputs/` is a copy of the filter's output, written in the same
  format as the unfiltered one, so setting `FILEPATH_C` back to
  `inputs/gene_ploidy_v2.csv` reproduces the unfiltered panel. Resulting
  three-copy share: RxLR 70.0%, Crinkler 33.6%, apoplastic 71.6%, ubiquitin
  76.5%, total 76.2%; 0 is 2.2% of RxLR and 0.4% genome-wide, NA 4.6% overall.

  **Panel order.** Figure 3 is lettered A histogram, B effector heatmap,
  C read depth, D copy number. This panel and the read-depth panel are built
  from the same alignment.

  **Class name.** The lowest class is labelled **no reads** in the figure and the
  manuscript; it is stored as `0` in `gene_ploidy_v2_filtered.csv` so the file
  stays a drop-in replacement for the unfiltered one.
- **Panel C** — the curated effector panel: mean log2(TPM + 1) of 27 named
  RXLR effectors with known or candidate relevance to late-blight resistance
  breeding, as a heatmap over the four conditions (mycelium, 24, 48 and 72
  hpi). The gene list is curated, not selected by a threshold: it is every
  named-AVR RXLR gene in `tabla_efectores.xlsx`, hard-coded as `CURATED_GENES`
  in the section, so the panel is reproducible as a list rather than as the
  output of a filter. The reason is in the notebook's own markdown: a
  differential-expression criterion silently drops genes that are genuinely
  transcribed in planta without being induced relative to axenic mycelium, and
  *AVR-amr1* is the clear case -- its TPM is comparable in mycelium and during
  infection, yet *Rpi-amr1* confers real resistance in the *N. benthamiana*
  assay, because recognition needs the effector present, not upregulated.
  (For scale: 167 annotated effectors do clear |log2FC| > 2 with adjusted
  p < 0.05 at one or more timepoints -- 112 RXLR, 55 apoplastic, 0 Crinkler --
  which is too many for any one gene to stand out in a single heatmap.)

  Rows are hierarchically clustered (average linkage, Euclidean distance on the
  log2(TPM + 1) profile) with a dependency-free implementation, scipy not being
  available in this environment -- the same constraint as the AVR-blb2 NJ tree.
  Clustering on the raw profile rather than a z-scored one groups by level and
  shape together, which is what separates the always-off genes (AVR1, AVR3b)
  from the strongly time-varying ones (AVR2, AVR-blb2). Columns are fixed in
  temporal order; the colour scale is a continuous viridis map over the data
  range. Row labels carry the gene name without its PITG id, with an asterisk
  and bold on the genes also evaluated experimentally in Figures 4 and 5.
- **Gene category composition: total genome vs. expressed vs. upregulated
  (exploratory — not part of any manuscript figure)** — a 100%-stacked
  horizontal bar chart (RXLR / Crinkler / Apoplastic / Other), same
  category breakdown across three increasingly restrictive gene sets, to
  contrast the whole transcriptome against the genes that actually matter
  during infection: **(1) Total genome** — every gene in
  `tabla_LFC_pvalor.tsv`, regardless of expression. **(2) Expressed** —
  genes with complete (non-missing) log2FC/p-value at all three in-planta
  timepoints (a gene only gets a value if DESeq2 could test it — used as a
  practical proxy for "expressed enough to analyze," not a TPM-based
  cutoff). **(3) Upregulated during infection** — Panel C's criterion
  (log2FC > 2, adjusted p < 0.05, at ≥1 timepoint). Unlike the
  effector-clustering section above, Crinkler is included here (no
  reliability concern — this is composition, not kinetic clustering).

  **Stacked bars rather than three separate pies:** all three gene sets
  share a common 0–100% baseline, so a category's share and how it shifts
  across gene sets are direct length comparisons rather than angle
  judgments across three circles, and the fold enrichment is annotated
  directly on the plot instead of being left to the result text. Built by
  `plot_category_composition_bars()`, defined once in the load cell and
  reused both by this section's own standalone plot and its embedding in
  the Figure 3 wrap-up layout below, so both stay visually identical.
  Segments below 8% of their bar don't get an inline label (RXLR/Crinkler/
  Apoplastic are all single digits in the Total genome/Expressed rows —
  their smallness next to the Upregulated row *is* the point, and a label
  that size either overflows its own segment or gets clipped by the axis).

  **Result (real data):** total genome (n=18,179): RXLR 3.06% (557),
  Crinkler 0.70% (128), Apoplastic 1.67% (303), Other 94.57% (17,191).
  Upregulated (n=496): RXLR 21.17% (105, a ~6.9x enrichment), Apoplastic
  11.09% (55, ~6.6x), Crinkler 0.00% (0/128, complete depletion, consistent
  with "0/128 Crinkler genes ever induced"), Other 67.74% (336, still the
  majority by raw count but only ~0.72x its genome share). The "expressed"
  bar (n=10,213) is a useful middle step: RXLR actually *drops* to 1.45%
  there (roughly half its genome share) while Apoplastic stays close to
  flat and Crinkler ticks up slightly — so the enrichment is specific to
  the upregulation step, not a byproduct of which genes happen to be
  expressed at all. `PIE_LFC_THRESHOLD`/`PIE_PVAL_THRESHOLD` and
  `PIE_CATEGORY_COLORS` are exposed as config at the top of the section (the
  `PIE_*`/`pie_*` prefix is just that section's namespace; the plot is a
  stacked bar, not a pie chart). Self-contained. Saved as
  `outputs/fig3/gene_category_composition_total_expressed_upregulated.png`.
- **Supplementary Figure S3, panels A-C — volcano plots and expression modes** —
  the differential-expression overview and the expression-mode clustering of the
  non-Crinkler effectors. Crinkler is left out of the pool for the
  mapping-quality reason set out below.
  - **Panel A** — volcano plots, one per timepoint (24/48/72 hpi): every
    non-effector gene in grey, the effector families overlaid in the same colour
    code as Figure 3 (RXLR = red, Crinkler = blue, apoplastic = gold), with
    reference lines at |log2FC| = 2 and adjusted p = 0.05. Self-contained
    (reloads its own copies of `tabla_LFC_pvalor.tsv` and
    `tabla_efectores.xlsx`, independent of Panel C of Figure 3, the heatmap).
  - **Panels B and C** — the five expression modes: mean log2FC per mode
    (**B**) and the number of genes per mode by effector family (**C**), over
    the 173 non-Crinkler effectors with a significant change at one or more
    timepoints.

  **The p values of the source table are raw.** `tabla_LFC_pvalor.tsv` carries
  one raw p value per gene and contrast, about 18,000 tests each. Everything the
  manuscript reports is Benjamini-Hochberg adjusted, and the notebook applies
  the correction itself (`bh_adjust()`), over all genes of a contrast rather
  than over the selected subset. Genes DESeq2 never tested are NaN and stay NaN:
  they are excluded from the correction, not counted as non-significant. After
  the correction the pool is 173 genes, 155 induced and 18 repressed.
  Saved as `outputs/fig_sup3/`.
- **Supplementary Figure — Crinkler mapping-quality diagnostics** —
  companion figure to the one above: that figure shows *what* Crinkler's
  copy-number and expression pattern looks like; this one shows the direct
  evidence for *why* those specific numbers need a caveat. RxLR and
  apoplastic are not subject to this concern.
  - **Panels A-B** — genome architecture, the manuscript's original,
    indirect technical-artifact check: contig GC content vs. length (A)
    and "two-speed genome" intergenic distances (B), both for RxLR
    (left column) and Crinkler (right column), colored by each gene's own
    copy number (NA / 2 / 3 / 4 / >=5). These are proxies for
    repetitiveness/mappability, not a direct measurement, and by
    themselves don't distinguish Crinkler from RxLR/apoplastic.
  - **Panels C-D** — direct RNA-seq mapping QC by effector category: mean
    MAPQ (C) and fraction of reads with MAPQ = 0 (D). Requires
    `inputs/effector_mapping_qc_per_gene.csv`, produced by running
    `effector_mapping_qc.py` on the cluster (see
    `effector_mapping_qc/README.md` for the full workflow and
    `run_effector_qc.sh` to launch it); shows "not available" in these two
    panels if the file isn't there yet. **Result: Crinkler maps substantially worse** — median MAPQ
    29.4 vs. 60 for RXLR/apoplastic, median fraction multi-mapped (NH > 1)
    51.5% vs. ~0% (both p < 0.001, this second metric not plotted as its
    own panel here but reported in Methods/Results) — while coverage
    breadth/depth is as high or higher, meaning that coverage is built
    from ambiguously-mapped reads shared across paralogs rather than
    uniquely assigned ones. The "0/128 Crinkler genes ever induced"
    result (Figure 3, Panel C) should be read with this caveat.
  - **Panels E-F** — the same two metrics (mean MAPQ, fraction MAPQ = 0)
    for the whole-genome sequencing (WGS) reads that the copy-number calls
    (Figure 3, Panel D; `gene_ploidy_v2.csv`,
    Knaus et al. 2020 method) are built from. Requires
    `inputs/effector_mapping_qc_wgs_per_gene.csv` (same script, run with
    `--only pinsl.bam` — `run_effector_qc_wgs.sh`). **Result: same pattern as RNA-seq, if anything stronger** —
    median MAPQ 16.3 for Crinkler vs. 58.8 (RXLR) / 60.0 (apoplastic),
    median fraction of MAPQ = 0 reads 48.75% vs. 0% for both others (all
    p < 1e-30); coverage breadth ~1.0 across all three, so Crinkler isn't
    under-covered, that coverage is just built from ambiguous reads. Note:
    the WGS BAM was aligned with BWA-MEM, which doesn't set the NH:i tag
    by default (unlike the STAR/HISAT2 RNA-seq BAMs), so
    `frac_NH1`/`frac_NHgt1` are undefined for this run — `frac_mapq0`
    plays the equivalent multi-mapping-signature role here, and
    `plot_qc_panel()` shows "not available" instead of crashing on the
    undefined NH columns (a real bug hit and fixed during this analysis).
  - **Panels G-H** — within the WGS run, each gene's own mapping quality
    (mean MAPQ, G; fraction of MAPQ = 0 reads, H) plotted against its
    assigned copy number, points colored by category
    (`correlate_with_copy_number()` / `plot_copy_number_scatter()`).
    **Result: within Crinkler specifically, genes with better mapping
    quality tend to be assigned higher copy number** (mean MAPQ vs. copy
    number, Spearman rho = 0.20, p = 0.024; fraction of MAPQ = 0 reads vs.
    copy number, rho = -0.19, p = 0.036) — a dose-response relationship
    not seen in RxLR or apoplastic (p > 0.07 for the same comparisons).
    Modest effect sizes that don't survive strict correction for the
    number of metrics tested, but directionally consistent with the much
    stronger between-family differences in panels C-F.

  Reuses `compare_categories()`/`plot_qc_panel()`/`correlate_with_copy_number()`/
  `plot_copy_number_scatter()` from the standalone
  `effector_mapping_qc_compare.py` script, so this notebook section and
  that script stay in sync; each optional panel shows "not available" if
  its required cluster-side CSV hasn't been generated/copied into
  `inputs/` yet, so this section is safe to leave in the notebook before
  that's been done. Saved as `outputs/fig_sup3/fig_sup3_final.pdf`/`.svg`.
- **AVR1/AVR2/AVR3a/AVR3b mean TPM across timepoints (exploratory, for
  Figure 4)** — line plot of mean log2(TPM + 1) (Myc, 24, 48, 72 hpi) for
  the four effectors tied to the R1/R2/R3a/R3b specificities tested on
  Innovator, one color per gene (viridis), styled to match the
  potato-assay boxplot. Each replicate is log2(TPM + 1)-transformed
  individually (pseudocount = 1) before averaging, so the shaded ± 1 SD
  band is computed in log2 space rather than log-transforming a raw-TPM
  mean/SD. `TPM_efectores.tsv` has two distinct PITG loci both annotated
  "AVR2" (PITG_08943 and PITG_22870); both are plotted separately rather
  than merged, since which one is the "real" AVR2 is an open question
  flagged elsewhere in the manuscript. Lines that are flat at 0 (AVR1 and
  AVR3b — TPM = 0 at every timepoint, so log2(TPM + 1) = 0 for both) are
  nudged apart by a small fixed +0.3 (log2 units) offset purely so they
  don't visually overlap — noted directly on the plot.
- **Figure 4 — potato leaf infection assay (Spunta / Innovator)** —
  boxplot of % leaf area affected per isolate x variety, with
  representative leaf photos placed above (Spunta) and below
  (Innovator) each isolate column. Row labels include the R genes each
  variety expresses ("Spunta / R1", "Innovator / R1 R2 R3a R3b"). Points
  below a 5%-lesion threshold in Innovator are flagged with a red X as a
  hypersensitive response rather than a compatible lesion. Only the
  plotting step is reproduced here: the upstream VIA/pliman
  image-annotation pipeline that produces `areas_por_hoja_total.csv` from
  the raw leaf photos and VGG Image Annotator JSON files is not included.
- **Figure 5 — *N. benthamiana* infiltration assay** — reads `WL_Nb.tsv`
  (one row per infiltrated leaf: `variedad` = transgenic line, `aislamiento`
  = *P. infestans* isolate, `healthy`/`disease` = percent leaf area,
  `HR` = hypersensitive response Y/N), drops the `GS4` line (not part of
  this figure), and plots percent leaf area affected (`disease`) as
  boxplots grouped by transgenic line (X axis, labeled "Transgenic line":
  EV, R1, R3a, Rpi-blb2, Rpi-amr1, Rpi-amr3 — the raw `blb2`/`amr1`/`amr3`
  values are relabeled with the `Rpi-` prefix for display, matching the
  labeling already used in `Nbs.png`), stacked one row per isolate
  (PiNSL-19, Cba2, Ar20079, Tafi). Unlike Figure 4, color here doesn't
  encode the categorical grouping variable (transgenic line) — each
  isolate's row gets a single color from `ISOLATE_COLOR_GROUP_5`, which
  groups isolates by virulence phenotype on Innovator rather than
  alternating row to row: PiNSL-19 and Cba2 share one color, Ar20079 and
  Tafi the other. Points are colored dots where `HR = NO`, red crosses
  where `HR = YES` (a real
  per-leaf HR call, unlike Figure 4's distance-based 5% proxy). Saved as
  `outputs/fig5/fig5_lesion_boxplot.pdf`/`.svg`.
- **AVR1/AVR3a/AVR-blb2/AVR-amr1/AVR-amr3 mean log2(TPM + 1) across
  timepoints (exploratory; not a panel of the published Figure 5, whose
  expression data are in Figure 3C)** — same source and log2(TPM + 1) transform as
  the Figure 4 TPM panel (per-replicate transform, then averaged), for the
  five effectors that correspond to the transgenic lines tested in
  Figure 5 (*AVR1*↔R1, *AVR3a*↔R3a, *AVR-blb2*↔blb2, *AVR-amr1*↔amr1,
  *AVR-amr3*↔amr3). *AVR-blb2* here is represented solely by its paralog
  PITG_04090 (annotated "Avrblb2 family, secreted RxLR effector peptide,
  putative" in `tabla_efectores.xlsx`) rather than PITG_20300, since
  full paralog-level detail for the whole AVR-blb2 family (all 19
  members, including PITG_20300 and PITG_04090) is shown separately in
  the AVR-blb2 family analysis. PITG_04090 is not in `TPM_efectores.tsv`,
  so it's pulled from the full genome-wide `TPM_matrix.tsv` instead (see
  Input data below) and reshaped to match. Only *AVR1* is flat at 0
  across all timepoints here, so no visual offset or on-plot note is
  needed. Saved as `outputs/fig5/AVR1_AVR3a_blb2_amr1_amr3_TPM.png`.
- Panel B's standalone plot cell uses a section-local name for its tick
  labels (`fcnv_tick_labels`) rather than the bare `tick_labels` set by
  Panel A, so running the notebook top to bottom cannot clobber it.
