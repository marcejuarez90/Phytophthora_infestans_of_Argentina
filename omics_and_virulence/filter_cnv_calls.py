#!/usr/bin/env python3
"""
filter_cnv_calls.py
Withholds gene-level copy-number calls for genes whose whole-genome alignment cannot
support one, and reports what the filter removes.

Why this is needed
------------------
Copy number is called with the allele-balance method of Knaus et al. (2020): the number
of copies is inferred from the ratio of reference to alternate reads at heterozygous
sites inside the gene. The method therefore consumes heterozygous sites, not depth. A
gene with no covered site has no input, so whatever value the pipeline emits for it is
not a measurement. The pipeline already has a no-call state -- 714 of 18,179 genes are
NA in gene_ploidy_v2.csv -- but that state is not triggered by absence of coverage, so
70 genes with literally zero overlapping reads still carry a call. AVR1 (PITG_16663) is
the conspicuous case: zero reads, zero breadth, zero depth, called 4 copies, in a
manuscript that reports the gene as lost.

The filter
----------
Genes whose alignment cannot support a call are separated into TWO outcomes, because
they are two different statements about the data:

  0   no aligned read covers a single base of the coding sequence (breadth_1x == 0).
      The alignment carries positive evidence that the sequence is not there. This is
      reported as zero copies and plotted as its own class.

  NA  the coding sequence is covered somewhere, but no base reaches 10x
      (breadth_10x == 0 and breadth_1x > 0). The method has no site it could read the
      allele ratio at, so there is no estimate -- but neither is there evidence of
      absence. This is a statement about the data, not about the genome.

The 10x threshold is the method's own precondition rather than a coverage cutoff chosen
for convenience. Distinguishing an allele balance of 1/3 or 2/3 (three copies) from 1/2
(two copies) requires enough reads at the site to separate those ratios; ~10x is the
conventional minimum for calling a heterozygous genotype at all.

WHAT "0" DOES AND DOES NOT CLAIM. Zero aligned reads over the whole CDS, in a 37-50x
whole-genome alignment, is what absence of the locus looks like. It is not proof of
deletion: a copy diverged far enough that no read maps would look identical, and
frac_mapq0 cannot be used to rule that out here because there are no reads to carry a
mapping quality. The class is therefore defined by the observation (no aligned reads)
and read as absence only where the manuscript argues it separately, as it does for AVR1.
The figure legend and Methods state it in those terms.

NOTE ON A BETTER CRITERION. The quantity the method actually consumes is the number of
heterozygous sites per gene. That count is not in this repository -- PiNSL19_freqs.txt
carries allele counts without coordinates -- so breadth at 10x is used as the available
proxy. If the per-site VCF is at hand, recompute the filter as a minimum number of
heterozygous sites per gene and set MIN_HET_SITES below; the conclusion is not expected
to change, but the criterion becomes exact rather than proxied.

What it does NOT fix
--------------------
AVR4 (PITG_07387) keeps its call of 3 copies and is unaffected: breadth_10x = 0.512, so
the method ran on real data. Its coding sequence is nonetheless covered over only
714 of 864 bp (breadth_1x = 0.826, frac_mapq0 = 0.000, so the gap is not a mapping
artifact), and the covered part sits at 11.5x against a genome-wide median gene depth of
41x. That pattern is consistent with the gene being present in one of three haplotypes
with the 3' 150 bp absent from all of them, which the copy-number call does not reflect.
This filter does not detect that class of disagreement, because the allele-balance method
is not a depth method; it is noted here so the filter is not mistaken for a general fix.

Usage
-----
    python filter_cnv_calls.py

Inputs (read-only):
    inputs/gene_ploidy_v2.csv
    inputs/effector_mapping_qc_wgs_per_gene_ext.csv

Outputs:
    inputs/gene_ploidy_v2_filtered.csv    same columns as the input, with allele set to
                                          NA for genes that fail the filter and to 0 for
                                          genes with no aligned read, plus
                                          no_call_reason. It is written into inputs/
                                          because it is what the notebook's copy-number
                                          panel (Figure 3, panel D) reads.
    outputs/cnv_filter_report.txt         counts per family, the affected named AVRs,
                                          and the before/after copy-number distribution
    outputs/cnv_no_call_genes.csv         the withheld genes with their coverage metrics

Requires pandas.
"""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OMICS = os.path.join(HERE, "inputs")
OUT = os.path.join(HERE, "outputs")
# The filtered table is an input of the notebook, not a side output, so it is written
# where the notebook reads it.
FILTERED_CSV = os.path.join(OMICS, "gene_ploidy_v2_filtered.csv")

PLOIDY_CSV = os.path.join(OMICS, "gene_ploidy_v2.csv")
QC_CSV = os.path.join(OMICS, "effector_mapping_qc_wgs_per_gene_ext.csv")

# The filter. A gene keeps its call only if some base of its CDS reaches MIN_DEPTH.
MIN_DEPTH_COLUMN = "breadth_10x"   # fraction of CDS at >= 10x
MIN_DEPTH_LABEL = "10x"

# Genes with no aligned read at all are reported as zero copies instead of NA.
ZERO_COVERAGE_COLUMN = "breadth_1x"   # fraction of CDS at >= 1x

# If the per-site VCF becomes available, set this to the minimum number of heterozygous
# sites a gene must carry and switch USE_HET_SITES to True. HET_SITES_CSV must then
# provide columns: gene, n_het_sites.
USE_HET_SITES = False
MIN_HET_SITES = 3
HET_SITES_CSV = os.path.join(OMICS, "gene_het_sites.csv")

FAMILIES = ["RxLR", "CRN", "apoplastic", "ubiquitin", "other"]


def load():
    for path in (PLOIDY_CSV, QC_CSV):
        if not os.path.exists(path):
            sys.exit("missing input: %s" % path)
    ploidy = pd.read_csv(PLOIDY_CSV)
    qc = pd.read_csv(QC_CSV)
    merged = ploidy.merge(qc, left_on="gene", right_on="Gene_ID", how="left",
                          indicator=True)
    unmatched = (merged["_merge"] != "both").sum()
    if unmatched:
        print("warning: %d genes have no coverage metrics and keep their call" % unmatched)
    return merged.drop(columns="_merge")


def no_call_mask(df):
    """True where the alignment cannot support a copy-number call.

    This is the union of the two outcomes: zero coverage and insufficient depth.
    Genes with no coverage metrics (NaN) are left alone rather than withheld.
    """
    if USE_HET_SITES:
        if not os.path.exists(HET_SITES_CSV):
            sys.exit("USE_HET_SITES is True but %s is missing" % HET_SITES_CSV)
        het = pd.read_csv(HET_SITES_CSV)[["gene", "n_het_sites"]]
        df = df.merge(het, on="gene", how="left")
        return df["n_het_sites"].fillna(0) < MIN_HET_SITES
    return df[MIN_DEPTH_COLUMN] == 0


def zero_coverage_mask(df):
    """True where no aligned read covers a single base of the coding sequence.

    A subset of no_call_mask: breadth_1x == 0 implies breadth_10x == 0. These genes
    are reported as zero copies rather than NA, because the alignment carries positive
    evidence of absence rather than merely failing to support an estimate.
    """
    return df[ZERO_COVERAGE_COLUMN] == 0


def main():
    os.makedirs(OUT, exist_ok=True)
    df = load()
    n_total = len(df)
    had_call = df["allele"].notna()
    fails = no_call_mask(df)

    # The two outcomes. uncovered is a subset of fails; insufficient is the remainder.
    # Both are applied regardless of whether the pipeline had emitted a call, so the
    # class a gene lands in is decided by the alignment, not by what the caller said.
    uncovered = zero_coverage_mask(df)
    insufficient = fails & ~uncovered
    withheld = fails & had_call          # calls this filter overrides, for reporting

    out = df[["gene", "allele", "class", "type"]].copy()
    out["no_call_reason"] = ""
    out.loc[insufficient, "no_call_reason"] = (
        "no base of the CDS reaches %s" % MIN_DEPTH_LABEL
        if not USE_HET_SITES else
        "fewer than %d heterozygous sites" % MIN_HET_SITES
    )
    out.loc[uncovered, "no_call_reason"] = "no aligned read over the CDS"
    out.loc[insufficient, "allele"] = pd.NA
    out.loc[uncovered, "allele"] = 0
    # Nullable Int64, so the column is written as "2" and "" rather than "2.0":
    # the file is a drop-in replacement for gene_ploidy_v2.csv.
    out["allele"] = out["allele"].astype("Int64")
    out.to_csv(FILTERED_CSV, index=False)

    cols = ["gene", "type", "class", "exon_len_bp", "n_reads_overlapping",
            "frac_mapq0", "mean_depth", "breadth_1x", "breadth_10x"]
    cols = [c for c in cols if c in df.columns]
    nc = df.loc[fails, cols].copy()
    nc.insert(1, "assigned", ["0" if u else "NA" for u in uncovered[fails]])
    nc.insert(2, "allele_overridden", df.loc[fails, "allele"].values)
    nc.sort_values(["assigned", "type", "gene"]).to_csv(
        os.path.join(OUT, "cnv_no_call_genes.csv"), index=False)

    os.makedirs(OUT, exist_ok=True)
    lines = []
    w = lines.append
    w("Copy-number no-call filter")
    w("=" * 64)
    w("rule: a gene keeps its call only if some base of its CDS reaches %s" % MIN_DEPTH_LABEL
      if not USE_HET_SITES else
      "rule: a gene keeps its call only with >= %d heterozygous sites" % MIN_HET_SITES)
    w("")
    na_after = ((~had_call) | fails) & ~uncovered
    w("genes total                          %6d" % n_total)
    w("NA in the input (pipeline no-call)   %6d  (%.1f%%)"
      % ((~had_call).sum(), 100 * (~had_call).sum() / n_total))
    w("calls overridden by this filter      %6d  (%.1f%%)"
      % (withheld.sum(), 100 * withheld.sum() / n_total))
    w("")
    w("After the filter, genes fall into three states:")
    w("  zero copies (no aligned read)      %6d  (%.1f%%)   of which had a call: %d"
      % (uncovered.sum(), 100 * uncovered.sum() / n_total,
         int((uncovered & had_call).sum())))
    w("  NA (covered, but never at %-3s)      %6d  (%.1f%%)   of which had a call: %d"
      % (MIN_DEPTH_LABEL, na_after.sum(), 100 * na_after.sum() / n_total,
         int((insufficient & had_call).sum())))
    w("  retains a copy-number call         %6d  (%.1f%%)"
      % ((~fails & had_call).sum(), 100 * (~fails & had_call).sum() / n_total))
    w("")
    w("cross-check: zero-coverage genes with literally zero overlapping reads: %d of %d"
      % (int((df.loc[uncovered, "n_reads_overlapping"] == 0).sum()), int(uncovered.sum())))
    w("")
    w("Per family")
    w("-" * 64)
    w("%-11s %7s %9s %9s %9s" % ("family", "n", "NA before", "zero cov", "NA after"))
    for fam in FAMILIES:
        f = df["type"] == fam
        if not f.any():
            continue
        w("%-11s %7d %9d %9d %9d  (%.1f%%)"
          % (fam, int(f.sum()), int((~had_call & f).sum()),
             int((uncovered & f).sum()), int((na_after & f).sum()),
             100 * int((na_after & f).sum()) / int(f.sum())))
    w("%-11s %7d %9d %9d %9d  (%.1f%%)"
      % ("TOTAL", n_total, int((~had_call).sum()), int(uncovered.sum()),
         int(na_after.sum()), 100 * int(na_after.sum()) / n_total))
    w("")
    w("Copy-number distribution among genes that retain a call")
    w("-" * 64)
    before_d = df.loc[had_call, "allele"].value_counts(normalize=True).sort_index()
    after_d = df.loc[had_call & ~fails, "allele"].value_counts(normalize=True).sort_index()
    w("%-8s %8s %8s" % ("copies", "before", "after"))
    for k in sorted(set(before_d.index) | set(after_d.index)):
        w("%-8s %7.1f%% %7.1f%%"
          % (int(k), 100 * before_d.get(k, 0), 100 * after_d.get(k, 0)))
    w("")
    w("Overridden calls among RxLR effectors")
    w("-" * 64)
    sel = withheld & (df["type"] == "RxLR")
    rx = df.loc[sel, ["gene", "allele", "exon_len_bp", "n_reads_overlapping",
                      "breadth_1x", "breadth_10x"]].copy()
    rx["assigned"] = ["0" if u else "NA" for u in uncovered[sel]]
    if rx.empty:
        w("none")
    else:
        w("%-12s %7s %9s %9s %8s %10s"
          % ("gene", "called", "assigned", "exon_bp", "reads", "breadth1x"))
        for _, r in rx.sort_values(["assigned", "gene"]).iterrows():
            w("%-12s %7s %9s %9s %8s %10s"
              % (r["gene"], int(r["allele"]), r["assigned"], int(r["exon_len_bp"]),
                 int(r["n_reads_overlapping"]), r["breadth_1x"]))
    w("")
    w("Named genes the manuscript discusses")
    w("-" * 64)
    named = {
        "PITG_16663": "AVR1",
        "PITG_18215": "AVR3b",
        "PITG_07387": "AVR4",
        "PITG_14371": "AVR3a",
        "PITG_20300": "AVRblb2 family",
        "PITG_20301": "AVRblb2 family",
        "PITG_20303": "AVRblb2 family",
        "PITG_09632": "AVRblb2 family / PexRD45",
    }
    w("%-12s %-26s %7s %9s %8s %10s %9s"
      % ("gene", "name", "called", "assigned", "reads", "breadth1x", "depth"))
    for gid, name in named.items():
        r = df[df["gene"] == gid]
        if r.empty:
            continue
        r = r.iloc[0]
        called = "NA" if pd.isna(r["allele"]) else str(int(r["allele"]))
        if uncovered[r.name]:
            assigned = "0"
        elif insufficient[r.name]:
            assigned = "NA"
        else:
            assigned = called
        w("%-12s %-26s %7s %9s %8s %10s %9s"
          % (gid, name, called, assigned, int(r["n_reads_overlapping"]),
             r["breadth_1x"], r["mean_depth"]))
    w("")
    w("Not addressed by this filter: AVR4 (PITG_07387) retains a call of 3 copies")
    w("because breadth_10x = 0.512, yet its CDS is covered over only 714 of 864 bp")
    w("(frac_mapq0 = 0.000) and the covered part sits at 11.5x against a genome-wide")
    w("median gene depth of 41x. The allele-balance method is not a depth method, so")
    w("this disagreement is of a different kind and is reported in the text instead.")

    report = "\n".join(lines) + "\n"
    with open(os.path.join(OUT, "cnv_filter_report.txt"), "w") as fh:
        fh.write(report)
    print(report)
    print("wrote %s" % FILTERED_CSV)
    print("wrote %s" % os.path.join(OUT, "cnv_no_call_genes.csv"))
    print("wrote %s" % os.path.join(OUT, "cnv_filter_report.txt"))


if __name__ == "__main__":
    main()
