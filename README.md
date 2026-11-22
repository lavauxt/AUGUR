# AUGUR — Assessment of Unmatched Genomic Units vs Reference

AUGUR compares **one or several sample VCFs to ONE comparator** (a truth /
reference VCF) with pure-R concordance statistics (TP / FN / FP, precision,
recall, F1, specificity, MCC, AUPRC, Ti/Tv, genotype concordance and an
optional VAF comparison). **No YAML is needed**, and the BED is optional too.

```r
# a list of VCFs vs one comparator -- nothing else required
augur(vcfs = c(deepvariant = "dv.vcf.gz", gatk = "gatk.vcf.gz"),
      reference = "truth.vcf.gz")

# every optional argument at once
augur(vcfs = "calls/*.vcf.gz",          # paths, globs, or name = path pairs
      reference = "truth.vcf.gz",
      genes = "targets.bed",             # optional: restrict + defines the negative class
      build = "GRC38", fasta = "hg38.fa",# optional: bcftools norm of indels
      results_dir = "out", sample = "NA12878")
```

or from the shell:

```bash
Rscript -e 'AUGUR::cqi_cli()' -- \
  --vcf dv=dv.vcf.gz,gatk=gatk.vcf.gz --ref truth.vcf.gz --bed targets.bed --out out
```

For larger projects (several samples and references, caller file patterns) a
YAML config still describes a run directory; in both modes the YAML only
supplies *defaults* and every explicit argument overrides it:

* `defaults`  — genome build, FASTA path, bcftools path, release label,
  `run_dir`, `genes`, `combine_callers`, `compare_vaf`, `vaf_field`
* `genomes`   — per-build FASTA map (GRC37 → hg19.fa, GRC38 → hg38.fa)
* `references`— per-tag reference VCFs (optionally with a per-tag build)
* `callers`   — per-caller sample VCF patterns (`{sample}.final.vcf`, ...)

This mirrors the [ECHO](https://github.com/lavauxt/ECHO) R package. The HTML
report is a **Quarto** document (interactive Plotly charts, searchable DT
tables, native tabsets, one self-contained file). **JSON is no longer
supported.**

Without a BED all variants are compared and the metrics that need a negative
class (specificity, NPV, FPR, MCC, balanced accuracy) are reported as NA;
precision, recall, F1, Jaccard, AUPRC, Ti/Tv, genotype and VAF metrics do not
need one.

GRC37 (hg19) and GRC38 (hg38) are both supported — a single install can
validate against either reference.

## Quick start (as an R package with devtools)

```r
devtools::load_all()
augur(config_path = "config.yaml")     # or simply augur()
```

That's it. `config_path = "config.yaml"` uses `./config.yaml` when it exists
and otherwise the **default config shipped with the package,
`inst/config.yaml`**, so it works from any directory. That default points at
`data/` (sample VCFs), `data/REF/` (reference VCF + minimal hg19 FASTA) and
`data/genes.bed` (target intervals), relative to the working directory. The Quarto HTML report and comprehensive PDF report
are generated from the same run metrics. The HTML report includes dark
dashboard styling, interactive diagnostic panels, chromosome distribution
plots and DT tables.

### Install dependencies (conda-forge + bioconda)

```bash
micromamba create -y -n renv -c conda-forge -c bioconda \
  r-base=4.3 r-vcfR r-yaml r-data.table r-htmltools \
  r-rmarkdown r-knitr r-plotly r-dt r-magrittr r-devtools r-roxygen2 \
  bcftools tabix htslib samtools quarto
```

**Quarto** (>= 1.3, [quarto.org](https://quarto.org)) is only needed for the
HTML report: if the CLI is not found (`QUARTO_PATH`, `PATH`, or the `quarto`
R package) AUGUR logs a warning and still writes the TSV tables and the PDF
report.

### Run the bundled example

```bash
micromamba run -n renv Rscript run_example.R
```

Or interactively in R:

```r
devtools::load_all()
res <- augur(config_path = "config.yaml")
print(res)
# <AUGUR result>
#   (sample, tag, caller) tuples processed: 2
#   samples:
#     NA12878  tag=SNV_high_stringency  callers=[default, gatk]
```

### The `augur()` function

```r
augur(config_path = "config.yaml",
      run_dir = NULL,            # defaults to defaults$run_dir in YAML
      genes   = NULL,            # defaults to defaults$genes in YAML
      build   = NULL,            # GRC37 or GRC38 override
      combine_callers = NULL)    # merge callers into one view (see below)
```

Returns an `augur_result` object with a `print` method. Lower-level
entry points (`run_cqi()`, `cqi_cli()`) are also exported for
programmatic / CLI use.

## The HTML report

A single self-contained Quarto file with a **fixed 1280 px layout** (it never
reflows; a narrow window scrolls horizontally). Tabs: **Overview**,
**QC & metrics**, **Per-caller**, **Variants**, **Graphs**, **Methods**, **Run**.

* Every table is a searchable / sortable / exportable **DataTable** styled for
  the dark theme, and each one has a collapsible **"How to read this table"**
  guide (what the columns mean and how to judge the numbers).
* **Variants** lists, per caller (and per combined group), two VCF-layout
  tables (`Type`, `CHROM POS ID REF ALT QUAL FILTER INFO`, plus `FORMAT` and
  the sample column when present):
  * **Missing (FN)** — variants of the comparator absent from your VCF;
  * **Found (TP + FP)** — every variant of your VCF, with `Status` = TP (also
    in the comparator) or FP (not in the comparator).

  Use the column filters (chromosome, type, status, filter, QUAL…). The HTML
  tables are capped (`max_variant_rows`, default 5000) and shorten long INFO
  strings; the **complete lists are always written** next to the metrics as
  `missing_variants.<caller>.tsv` and `found_variants.<caller>.tsv`.
* **Graphs** no longer shows the precision-recall chart by default (the AUPRC
  metric is still reported in *Call quality and genotype*). Set
  `pr_curve: true` in the YAML, or `augur(..., pr_curve = TRUE)`, to bring it
  back.

## Metrics

Every (caller, variant type) block — and the pooled **SNV + INDEL** view — gets
the same panel. Variants are matched on `CHROM:POS:REF:ALT`. TP = shared,
FN = reference only, FP = sample only. The negative class used for TN is a
**proxy**: BED length minus the number of reference variants.

| Family | Metrics |
|:--|:--|
| Counts | EXPECTED, FOUND, TP, FN, FP, TN (proxy) |
| Classic rates | Precision (PPV), Recall (Sensitivity / TPR), F1, Specificity (TNR), NPV |
| Error rates | FDR = 1 − PPV, FNR = 1 − TPR, FPR = 1 − TNR, FOR = 1 − NPV |
| Balanced | **MCC** (−1…1), **balanced accuracy**, **Jaccard / CSI** = TP / (TP + FP + FN), DOR |
| Threshold-independent | **AUPRC** — average precision of the sample-QUAL sweep (ties never split). NA when some variants have no QUAL or QUAL is constant |
| Call quality | **Ti/Tv** of the sample, the reference, the TP calls and the FP calls (SNVs only). FP Ti/Tv drifting towards 0.5 points to random artefacts |
| Genotype | **GT concordance** and **GT error rate** on shared variants where both VCFs have a GT (phase ignored: `1|0` = `0/1`) |
| VAF (optional) | n pairs, Pearson r, Spearman ρ, Lin's CCC, MAE, RMSE, mean bias (sample − ref), plus a scatter plot |

Columns that are entirely NA (e.g. Ti/Tv for the INDEL view, GT without genotype
columns) are not displayed.

**No ROC curve.** A ROC needs a well-defined negative class; when one VCF is
compared to another, the "negatives" are just uncalled genome positions, so
FPR is dominated by an arbitrary denominator. The Precision-Recall curve and
AUPRC replace it.

**No Mendelian violation rate.** It needs a trio (mother / father / child), which a
one-VCF-vs-one-reference comparison does not have.

### Optional VAF comparison

Runs automatically **only if a VAF-like field exists in both the sample and the
reference VCF**; otherwise nothing is shown and the log says why. It compares
the shared (TP) variants that carry a VAF on both sides. With
`vaf_field: auto` (default) each VCF is scanned independently, in this order:
`FORMAT:VAF`, `FORMAT:AF`, `FORMAT:FREQ` (VarScan, `45%` accepted),
`INFO:VAF`, `FORMAT:AD` (alt / total depth), `INFO:AF`. The field actually
used on each side is printed in the report, so a sample VAF taken from `AD` and
a reference VAF taken from `INFO:AF` cannot be mistaken for each other.

```yaml
defaults:
  compare_vaf: true          # false = never compute it
  vaf_field: auto            # or: AF | INFO:AF | [VAF, AF] | {sample: AF, reference: VAF}
```

Notes: values written as percentages are rescaled to 0–1; for multi-allelic
records only the first value / first ALT is used; the first sample column is
read; `INFO:AF` is last in the auto order because in cohort VCFs it can be a
population frequency rather than the sample's VAF.

## CLI usage

```bash
# direct mode: a list of VCFs vs ONE comparator (no YAML, BED optional)
Rscript -e 'AUGUR::cqi_cli()' -- \
  --vcf dv=dv.vcf.gz,gatk=gatk.vcf.gz \   # comma-separated or repeated; name=path names a caller
  --ref truth.vcf.gz \
  --bed targets.bed \                     # optional (alias of --genes)
  --out results \                         # optional
  --no-vaf                                 # optional: skip the VAF comparison

# directory mode: a YAML describes references and callers
Rscript -e 'AUGUR::cqi_cli()' -- \
  --run     ./data \
  --genes   ./data/genes.bed \
  --json    ./config.yaml \
  --build   GRC37            # or GRC38; optional override
  --combine default,gatk     # optional: merge callers into ONE view
```

`--help` prints every option; `--release` prints the version banner.

## YAML schema

See [`inst/config.yaml`](inst/config.yaml) (the packaged default, ready to run) or
[`inst/extdata/REF.yaml`](inst/extdata/REF.yaml) (template with full
schema docs). The four top-level blocks are:

```yaml
defaults:  { genome_build, genome_fasta, bcftools_path, release, run_dir, genes,
             results_dir, compare_vaf, vaf_field, pr_curve, max_variant_rows,
             combine_callers }
genomes:   { GRC37: {label, fasta}, GRC38: {label, fasta} }
references:
  - { name, VCF, build?, description? }
callers:
  - { name, pattern, description? }   # {sample} is expanded
```

The previous hard-coded constants `DEFAULT_GENOME <- "/data/REF/hg19.fa"`
and `DEFAULT_JSON <- "/inst/extdata/REF.yaml"` are gone — both now live
under `defaults:` in the YAML itself.

## Report design

The HTML report mirrors ECHO's tabbed layout:

1. **Overview** — key figures (build, callers, variants, **best PPV / NPV / PPN
   / Sensitivity / Specificity / F1**) as cards
2. **QC & metrics** — a `View` drop-down menu: **All callers** plus one
   entry per caller — except the legacy **`default`** fallback caller, which
   never gets its own view (its results stay in the All-callers aggregate).
   The All-callers view puts every caller in one chart and one horizontal
   table (one row per caller); each caller view holds subtabs — **SNV +
   INDEL** (COMPUTED over the pooled variants: EXPECTED / FOUND / TP / FN /
   FP summed, the negative class recomputed from the shared BED, every rate
   / F1 / DOR recomputed, and a single diagnostic dashboard computed over
   the pooled variants — never a side-by-side of the two types), **SNV** and
   **INDEL** — each with the diagnostic dashboard and the metric tables in
   horizontal format (one column per metric, a single value row, horizontally
   scrollable)
3. **Per-caller** — interactive **Plotly** bar chart of
   PPV / NPV (PPN) / Sensitivity / Specificity / F1 per caller, plus the
   detailed comparison table
4. **Graphs** — the same `View` drop-down (All callers or one entry per
   caller). Each view holds subtabs — **SNV + INDEL** (Venn, Precision-Recall,
   VAF scatter and QUAL-histogram charts COMPUTED over the pooled variants), **SNV**,
   **INDEL** and **Sample overview** (length / DP / AF histograms + genome
   plot) — with interactive **Plotly** widgets (hover, zoom, legend toggle).
   The All-callers view shows every caller's charts side by side in shared
   subtabs (`default` included, since it aggregates every caller).
5. **Methods** — YAML registry echo + resolved defaults
6. **Run** — pipeline log

The PDF report (built via `rmarkdown` + `tectonic`) has the same content
in a printable layout: cover, TOC, run summary, per-caller tables,
cross-caller comparison, embedded static graphs, methods, run log.

### Combining callers (`combine_callers`)

The `combine_callers` option merges specific callers into ONE computed
view — via the `augur()` / `run_cqi()` argument, the
`defaults: combine_callers:` YAML entry, or the CLI `--combine` flag
(one group only). The members' variant sets are pooled per variant type —
union semantics, variants shared by the member callers count once — and
every metric, chart and table is recomputed over the pooled variants, so
the group behaves exactly like a single caller in the View menu:

```r
devtools::load_all()
# one group, labelled "default + gatk":
augur(config_path = "config.yaml",
      combine_callers = c("default", "gatk"))
# several groups, one with an explicit label:
augur(config_path = "config.yaml",
      combine_callers = list(
        c("default", "gatk"),
        list(name = "deepvariant + gatk",
             callers = c("deepvariant", "gatk"))))
```

or in the YAML:

```yaml
defaults:
  combine_callers:
    - [default, gatk]              # label becomes "default + gatk"
    - name: deepvariant + gatk     # or with an explicit label
      callers: [deepvariant, gatk]
```

Members of a group no longer get their own separate views; a caller may
belong to at most one group (the first group wins).

### Plotly dependencies

The HTML report uses `plotly` for interactive graphs. `save_html_selfcontained()`
writes the report via `htmltools::save_html` and then inlines every widget
script and stylesheet (plotly, jQuery, crosstalk, htmlwidgets, DataTables)
into the `.html` file itself, so the result is a **single self-contained
HTML file** — no `lib/` folder needs to be kept alongside it.

## Multi-caller support

A sample may have several VCFs from different callers. Each caller is
declared in the YAML `callers:` block and is compared to the same
reference independently:

```yaml
callers:
  - name: deepvariant
    pattern: "{sample}.deepvariant.vcf.gz"
  - name: gatk
    pattern: "{sample}.gatk.vcf.gz"
  - name: default
    pattern: "{sample}.final.vcf.gz"
```

`{sample}` is expanded to the sample folder name. Missing caller VCFs are
skipped with a warning rather than failing the whole run.

## Package layout

```
AUGUR/
├── DESCRIPTION                       ← package metadata (Package: AUGUR; Imports: vcfR, yaml, data.table, htmltools, rmarkdown, knitr, plotly, DT, magrittr; SystemRequirements: Quarto CLI)
├── NAMESPACE                         ← exports: augur, run_cqi, cqi_cli, print.augur_result
├── LICENSE
├── README.md                         ← this file
├── REVIEW.md                         ← code review + refactor notes
├── run_example.R                     ← devtools::load_all() + augur() runner
├── R/
│   ├── augur.R                       ← augur(vcfs, reference, ...) top-level entry point + print.augur_result
│   ├── direct.R                      ← direct mode: list of VCFs vs ONE comparator, no YAML
│   ├── utils.R                       ← YAML registry, caller discovery, GRC37/38
│   ├── vcf_ops.R                     ← VCF read/write, bcftools index, caller detect
│   ├── metrics.R                     ← per-(type, caller) metrics + aggregate + NPV/PPV/FPR/FNR/DOR
│   ├── extra_metrics.R               ← MCC / Jaccard, AUPRC, Ti/Tv, GT concordance, optional VAF comparison
│   ├── graphs.R                      ← native R PDF graphs + Plotly widgets (Venn/PR/VAF/histograms)
│   ├── cqi.R                         ← run_cqi() / cqi_cli() engine
│   ├── variant_tables.R              ← missing / found variant lists (VCF layout) + TSV export
│   ├── report_quarto.R               ← report content (spec tree) + Quarto rendering
│   └── report.R                      ← shared tables/charts + rmarkdown / native PDF
├── inst/config.yaml                  ← DEFAULT config (augur(config_path = "config.yaml") falls back to it)
├── inst/quarto/
│   ├── report.qmd                    ← Quarto template of the HTML report
│   ├── head.html                     ← dark theme CSS
│   └── tabs.html                     ← resize hook for widgets in hidden tabs
├── inst/extdata/
│   └── REF.yaml                      ← YAML schema template
└── data/
    ├── NA12878/
    │   ├── NA12878.tag
    │   ├── NA12878.final.vcf          ← default caller (provided)
    │   └── NA12878.gatk.vcf           ← synthetic 2nd caller
    ├── REF/
    │   ├── reference_control.vcf      ← provided
    │   ├── hg19.fa                    ← minimal bgzipped GRC37 FASTA
    │   ├── hg19.fa.fai
    │   └── hg19.fa.gzi
    └── genes.bed
```
