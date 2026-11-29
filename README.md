# NGS Coverage Report

`coverage_report_final.py` reads per-exon coverage from **sambamba** and reports every gene of the
84-gene congenital myopathy / muscular dystrophy panel that does not have **100% of bases covered
at 30x or more**. Genes with no data at all are reported as `MISSING`.

Requires Python 3 with `pandas` and `numpy`.

## Usage

```bash
python coverage_report_final.py \
    --input  NGS148_34_139558_CB_CMCMD_S33_R1_001_sambamba_output.txt \
    --genelist panel_genes.txt \
    --threshold 30 \
    --output report.txt
```

| Option | Meaning |
|---|---|
| `--input` | sambamba output file for one sample |
| `--genelist` | panel gene list, one gene symbol per line |
| `--threshold` | depth threshold; selects the `percentage<N>` column (default 30) |
| `--output` | name of the report file to write |

## What the script does

1. **Read the panel genes.** `panel_genes.txt` is loaded into a list (84 genes).
2. **Read the sambamba file.** The header is slightly broken (a space instead of a tab between two
   column names), so it is repaired first. The file is read as a pandas table, keeping only the
   chromosome, start, end, `GeneSymbol;Accession` and `percentage30` columns.
3. **Clean the data.**
   - The gene symbol is taken from before the `;`, so genes with several transcripts (e.g. TTN)
     become one gene.
   - Rows with a missing gene symbol, a non-numeric or impossible coverage value, or bad
     coordinates are skipped with a warning instead of crashing the script.
4. **Summarise per gene.**
   - Exons that appear twice (shared by two transcripts) are counted once, keeping the lower value.
   - Each gene gets: total exons, failing exons, **minimum** coverage, and its worst exon.
5. **Compare with the panel.** Panel genes with no rows in the data are marked `MISSING`
   (possible capture failure). Genes in the data but not in the panel are ignored with a warning.
   Each gene is labelled `PASS`, `FAIL` or `MISSING`.
6. **Write the report.** The report is saved to the `--output` file, and its first line (the
   run summary) is also printed on the terminal.

## Output

The report file contains:

- **Summary line**, for example:
  `Sample NGS148_34: 8/84 genes below 30x threshold (7 failing, 1 missing)`
- **Table of failing and missing genes** with the columns
  `GeneSymbol  TotalExons  FailingExons  MinCoverage%  WorstExon(chr:start-end)  Status`
- **Failing exon detail**: every exon below 100%, with its `chr:start-end` coordinates, for
  follow-up (manual review, orthogonal assay or Sanger sequencing).

## Design notes

- **Minimum, not average.** The test requires *every* base to be covered, so a gene fails if any
  single exon is below 100%. A length-weighted mean can hide one short bad exon (for example, BIN1
  has one exon at 99.9% that an average would round to a pass). In diagnostics a false pass is
  worse than a false fail.
- **The `Size` column is not used.** It is the same value for every exon of a gene and is not the
  exon length.
- **Missing genes are never dropped silently.** They always appear in the report.
