#!/usr/bin/env python3
"""
coverage_report_final.py - per-gene coverage report from sambamba output.

Run it like this:
    python coverage_report_final.py \
        --input  NGS148_34_139558_CB_CMCMD_S33_R1_001_sambamba_output.txt \
        --genelist panel_genes.txt \
        --threshold 30 \
        --output report.txt

The report (one text file) is saved under the name given with --output.

The script works in 6 simple steps (each step is one function):
    Step 1: read the list of panel genes
    Step 2: read the sambamba file into a pandas table (DataFrame)
    Step 3: clean the table (split gene names, drop bad rows)
    Step 4: summarise exons into one row per gene
    Step 5: add the panel genes that are missing from the data
    Step 6: write the report
"""
# -----------------------------------------------------------------------------
# WHY WE USE THE *MINIMUM* PERCENTAGE PER GENE (and not an average)
# -----------------------------------------------------------------------------
# The test needs EVERY coding base of EVERY gene at >= 30x. So for each gene we
# ask: "is there ANY exon that is not at 100%?" The minimum answers exactly that.

# A length-weighted mean can hide a problem. Example from this sample: BIN1 has
# one short exon at 99.9%. Averaged over the whole gene this is ~99.99%, which
# looks like a pass, but a few bases are below 30x and could hide a disease
# variant. In diagnostics a false "pass" is much worse than a false "fail".
# A weighted mean is fine for tracking overall quality over time, but it is the
# wrong tool for a "every base must pass" rule.
# -----------------------------------------------------------------------------


import argparse
import os
import sys

import numpy as np
import pandas as pd

# A region passes only if 100% of its bases are covered at the threshold depth.
REQUIRED_PCT = 100.0


def warn(message):
    """Print a warning to the screen (stderr) without stopping the program."""
    print("WARNING: " + message, file=sys.stderr)


# ---------------------------------------------------------------------------
# Step 1: read the list of panel genes
# ---------------------------------------------------------------------------
def read_panel_genes(path):
    """Read the gene list file (one gene per line) into a Python list."""
    genes = []
    with open(path) as file:
        for line in file:
            gene = line.strip()      # remove spaces and the newline
            if gene != "":           # ignore empty lines
                genes.append(gene)
    return genes


# ---------------------------------------------------------------------------
# Step 2: read the sambamba file into a pandas table
# ---------------------------------------------------------------------------
def read_sambamba(path, threshold):
    """Read the sambamba file and keep only the columns we need.

    Returns a table with these columns (all still text at this point):
        Chrom, Start, End, GeneField, Pct
    """
    # The header line is slightly broken: 'StartPosition EndPosition' and 
    # 'FullPosition NotUsed' has a SPACE between the names instead of a TAB,
    # so the header has 10 names while every data row has 12 columns. 
    # Replacing spaces with tabs fixes it.
    with open(path) as file:
        header = file.readline()
    header = header.lstrip("#").strip().replace(" ", "\t") # Remove # at the start and replaces SPACE with TAB
    column_names = header.split("\t")

    # sambamba names the column after the depth, e.g. 'percentage30'.
    pct_name = "percentage" + str(threshold)
    if pct_name not in column_names:
        sys.exit("ERROR: column '%s' not found in the file header. "
                 "Was sambamba run with threshold %s?" % (pct_name, threshold))
    pct_position = column_names.index(pct_name)

    # header=None  -> the file has no usable header for pandas, so use numbers
    # skiprows=1   -> skip the header line (header already read above)
    # dtype=str    -> read everything as text so bad values like 'NA' do not
    #                 crash anything;  convert to numbers carefully in Step 3
    # keep_default_na=False -> do not let pandas silently turn 'NA' into NaN,
    #                 so warnings can show the original text
    table = pd.read_csv(path, sep="\t", header=None, skiprows=1, dtype=str,
                        keep_default_na=False)

    # Keep only the columns we need. Positions start at 0:
    #   0 = chromosome, 1 = start, 2 = end, 6 = 'GeneSymbol;Accession'
    table = table[[0, 1, 2, 6, pct_position]]
    table.columns = ["Chrom", "Start", "End", "GeneField", "Pct"]
    return table


# ---------------------------------------------------------------------------
# Step 3: clean the table
# ---------------------------------------------------------------------------
def clean_data(raw):
    """Split gene names, convert numbers, and drop (with a warning) bad rows."""
    table = raw.copy()

    # 'TTN;NM_001267550.2' -> split at ';' -> take the first part -> 'TTN'
    table["Gene"] = table["GeneField"].str.split(";").str[0].str.strip()

    # Convert text to numbers. errors="coerce" turns anything that is not a
    # valid number (like 'NA') into NaN ("not a number") instead of crashing.
    table["Start"] = pd.to_numeric(table["Start"], errors="coerce")
    table["End"] = pd.to_numeric(table["End"], errors="coerce")
    table["Pct"] = pd.to_numeric(table["Pct"], errors="coerce")

    # True/False for each row: is it bad?
    bad_gene = table["Gene"].isna() | table["Gene"].isin(["", "."])
    bad_pct = ~table["Pct"].between(0, 100)   # NaN is also "not between"
    bad_coords = table["Start"].isna() | table["End"].isna()

    # Warn about each bad row. The row number is the line number in the
    # input file (line 1 is the header, so the first data row is line 2).
    for i in table.index[bad_gene | bad_pct | bad_coords]:
        if bad_gene[i]:
            reason = "missing gene symbol"
        elif bad_pct[i]:
            reason = "invalid coverage value '%s'" % raw.loc[i, "Pct"]
        else:
            reason = "invalid start/end position"
        warn("line %d skipped: %s" % (i + 2, reason))

    # Keep only the good rows ('~' means "not").
    table = table[~(bad_gene | bad_pct | bad_coords)].copy()

    # Start/End are whole numbers; then build a label like '2:100-200'.
    table["Start"] = table["Start"].astype(int)
    table["End"] = table["End"].astype(int)
    table["Region"] = (table["Chrom"] + ":" + table["Start"].astype(str)
                       + "-" + table["End"].astype(str))
    return table


# ---------------------------------------------------------------------------
# Step 4 and 5: one row per gene, then add the missing panel genes
# ---------------------------------------------------------------------------
def summarise_genes(exons, panel_genes):
    """Turn the exon table into a table with ONE row per panel gene.

    Returns (summary, exons) where exons has duplicate regions removed.
    """
    # Step 4a: a region that appears twice (e.g. an exon shared by two TTN
    # transcripts) must only be counted once. If the two copies disagree we
    # keep the LOWER value, the safer choice.
    exons = exons.groupby(["Gene", "Chrom", "Start", "End", "Region"],
                          as_index=False)["Pct"].min()

    # Step 4b: mark every exon as failing (True) or passing (False).
    exons["Failing"] = exons["Pct"] < REQUIRED_PCT

    # Step 4c: one row per gene. Grouping by gene SYMBOL means genes with
    # several transcripts (like TTN) are automatically combined.
    by_gene = exons.groupby("Gene")
    summary = by_gene.agg(
        TotalExons=("Pct", "size"),       # how many exons
        FailingExons=("Failing", "sum"),  # how many are below 100%
        MinCoverage=("Pct", "min"),       # the lowest percentage (our rule)
    )

    # Step 4d: find the worst exon of each gene (the row with the lowest Pct).
    worst_rows = exons.loc[by_gene["Pct"].idxmin()].set_index("Gene")
    summary["WorstExon"] = worst_rows["Region"]

    # Genes in the data that are not in the panel are ignored (with a warning).
    extra_genes = sorted(set(summary.index) - set(panel_genes))
    if extra_genes:
        warn("genes in the data but not in the panel list (ignored): "
             + ", ".join(extra_genes))

    # Step 5: reindex() makes the table match the panel list exactly. Panel
    # genes with no data get a row full of NaN. This is how we find MISSING
    # genes (they must never silently disappear).
    summary = summary.reindex(sorted(panel_genes))
    summary.index.name = "GeneSymbol"
    summary["TotalExons"] = summary["TotalExons"].fillna(0).astype(int)
    summary["FailingExons"] = summary["FailingExons"].fillna(0).astype(int)
    summary["MinCoverage"] = np.round(summary["MinCoverage"], 2)

    # Status for each gene using numpy's np.where(condition, if_true, if_false)
    summary["Status"] = np.where(
        summary["TotalExons"] == 0, "MISSING",           # no rows at all
        np.where(summary["FailingExons"] > 0, "FAIL",    # any exon below 100%
                 "PASS"))
    return summary, exons


# ---------------------------------------------------------------------------
# Step 6: write the report
# ---------------------------------------------------------------------------
def make_report(summary, exons, sample_name, threshold):
    """Build the report. Returns (summary_line, full_report_text)."""
    problems = summary[summary["Status"] != "PASS"]  # FAIL and MISSING only

    n_fail = (problems["Status"] == "FAIL").sum()
    n_missing = (problems["Status"] == "MISSING").sum()
    summary_line = "Sample %s: %d/%d genes below %sx threshold (%d failing, %d missing)" % (
        sample_name, len(problems), len(summary), threshold, n_fail, n_missing)

    # Main table, with the column names requested in the README.
    main_table = problems.reset_index().rename(columns={
        "MinCoverage": "MinCoverage%",
        "WorstExon": "WorstExon(chr:start-end)"})
    main_table = main_table[["GeneSymbol", "TotalExons", "FailingExons",
                             "MinCoverage%", "WorstExon(chr:start-end)", "Status"]]

    # Part B: every individual failing exon, so a scientist knows exactly
    # which regions to follow up.
    failing_exons = exons[exons["Failing"]].sort_values(["Gene", "Start"]).copy()
    failing_exons["Pct"] = np.round(failing_exons["Pct"], 2)
    detail_table = failing_exons[["Gene", "Region", "Pct"]].rename(columns={
        "Gene": "GeneSymbol", "Region": "Exon(chr:start-end)", "Pct": "Coverage%"})

    full_report = (summary_line + "\n\n"
                   + main_table.to_string(index=False, na_rep="NA") + "\n\n"
                   + "Failing exon detail (regions needing follow-up)\n"
                   + detail_table.to_string(index=False) + "\n")
    return summary_line, full_report


def get_sample_name(path):
    """'NGS148_34_139558_..._output.txt' -> 'NGS148_34' (first two parts)."""
    parts = os.path.basename(path).split("_")
    return "_".join(parts[:2])


# ---------------------------------------------------------------------------
# Main: run the steps in order
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Per-gene coverage report.")
    parser.add_argument("--input", required=True, help="sambamba output file")
    parser.add_argument("--genelist", required=True, help="panel gene list file")
    parser.add_argument("--threshold", type=int, default=30,
                        help="depth threshold, selects 'percentage<N>' (default 30)")
    parser.add_argument("--output", required=True,
                        help="name of the report file to write, e.g. report.txt")
    args = parser.parse_args()

    panel_genes = read_panel_genes(args.genelist)                 # Step 1
    raw = read_sambamba(args.input, args.threshold)               # Step 2
    exons = clean_data(raw)                                       # Step 3
    summary, exons = summarise_genes(exons, panel_genes)          # Steps 4 + 5
    sample_name = get_sample_name(args.input)
    summary_line, report = make_report(summary, exons,            # Step 6
                                       sample_name, args.threshold)

    # Save the full report in the file name given with --output.
    with open(args.output, "w") as file:
        file.write(report)

    # On the terminal show the one-line summary (also the first line of the
    # report file) and where the report was saved.
    print(summary_line)
    print("Full report saved to: " + args.output)


if __name__ == "__main__":
    main()
