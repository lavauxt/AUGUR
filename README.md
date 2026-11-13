# AUGUR — Assessment of Unmatched Genomic Units vs Reference

AUGUR validates a sample VCF against a reference callset using pure-R
concordance statistics (TP / FN / FP, precision, recall, F1, specificity).
The pipeline is driven by a single YAML config holding:

* `defaults`  — genome build, FASTA path, bcftools path, release label,
  `run_dir`, `genes`, `combine_callers`
* `genomes`   — per-build FASTA map (GRC37 → hg19.fa, GRC38 → hg38.fa)
* `references`— per-tag reference VCFs (optionally with a per-tag build)
* `callers`   — per-caller sample VCF patterns (`{sample}.final.vcf`, ...)

This mirrors the [ECHO](https://github.com/lavauxt/ECHO) R package, which is
also driven by a single YAML config. The HTML report uses interactive Plotly
charts and DT tables for searchable, sortable QC summaries.
**JSON is no longer supported.**

GRC37 (hg19) and GRC38 (hg38) are both supported — a single install can
validate against either reference.

## Quick start (as an R package with devtools)

```r
devtools::load_all()
augur(config_path = "config.yaml")
```

That's it. The root-level `config.yaml` points at `data/` (sample VCFs),
`data/REF/` (reference VCF + minimal hg19 FASTA), and `data/genes.bed`
(target intervals). The ECHO-style HTML report and comprehensive PDF report
are generated from the same run metrics. The HTML report includes dark
dashboard styling, interactive diagnostic panels, chromosome distribution
plots and DT tables.

### Install dependencies (conda-forge + bioconda)

```bash
micromamba create -y -n renv -c conda-forge -c bioconda \
  r-base=4.3 r-vcfR r-yaml r-data.table r-htmltools r-base64enc \
  r-rmarkdown r-knitr r-plotly r-dt r-magrittr r-devtools r-roxygen2 \
  bcftools tabix htslib samtools
```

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

## CLI usage

```bash
Rscript -e 'AUGUR::cqi_cli()' -- \
  --run     ./data \
  --genes   ./data/genes.bed \
  --json    ./config.yaml \
  --build   GRC37            # or GRC38; optional override
  --combine default,gatk     # optional: merge callers into ONE view
```

`--help` prints every option; `--release` prints the version banner.

## YAML schema

See [`config.yaml`](config.yaml) (root, ready to run) or
[`inst/extdata/REF.yaml`](inst/extdata/REF.yaml) (template with full
schema docs). The four top-level blocks are:

```yaml
defaults:  { genome_build, genome_fasta, bcftools_path, release, run_dir, genes }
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
   caller). Each view holds subtabs — **SNV + INDEL** (Venn, ROC, PR and
   QUAL-histogram charts COMPUTED over the pooled variants), **SNV**,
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
├── DESCRIPTION                       ← package metadata (Package: AUGUR; Imports: vcfR, yaml, data.table, htmltools, base64enc, rmarkdown, knitr, plotly, magrittr)
├── NAMESPACE                         ← exports: augur, run_cqi, cqi_cli, print.augur_result
├── LICENSE
├── README.md                         ← this file
├── REVIEW.md                         ← code review + refactor notes
├── config.yaml                       ← root-level user config (run_dir + genes)
├── run_example.R                     ← devtools::load_all() + augur() runner
├── R/
│   ├── augur.R                       ← augur(config_path) top-level entry point + print.augur_result
│   ├── utils.R                       ← YAML registry, caller discovery, GRC37/38
│   ├── vcf_ops.R                     ← VCF read/write, bcftools index, caller detect
│   ├── metrics.R                     ← per-(type, caller) metrics + aggregate + NPV/PPV/FPR/FNR/DOR
│   ├── graphs.R                      ← native R PDF graphs + Plotly widgets (Venn/ROC/PR/histograms)
│   ├── cqi.R                         ← run_cqi() / cqi_cli() engine
│   └── report.R                      ← ECHO-style HTML (Plotly) + rmarkdown PDF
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
