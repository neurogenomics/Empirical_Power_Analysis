# Reference bundle

Cluster compute nodes have no internet, so all external annotation is shipped
into the work directory as `WORK/reference/`, built once with

```bash
pipeline/reference/fetch_reference.sh WORK/reference
```

| File | Source | Used by |
|---|---|---|
| `biomart/gene_audit_biomart_cache.csv` | frozen biomaRt query (Ensembl gene -> chromosome, biotype, band), vendored in `static/` | gene-universe audit (Supp. Data 1), Supp. Table 2 |
| `biomart/gene_biotype_cache.csv` | frozen biomaRt query (gene -> biotype, chromosome), vendored in `static/` | DEG chromosome grid (Supp. Fig.) |
| `nature.csl` | Citation Style Language project, `zotero.org/styles/nature` (CC BY-SA 3.0), vendored in `static/` | knitting |
| `donor_counts/cx_datasets.json.gz`, `donor_counts/cx_collections.json.gz` | CZ CELLxGENE Discover curation API, `/curation/v1/{datasets,collections}`, retrieved 2026-11-18, vendored in `static/` | donors per published study (Supp. Table, panel b) |
| `donor_counts/hca_azul_projects.json.gz` | Human Cell Atlas Data Portal, Azul project index (catalog `dcp60`), retrieved 2026-11-18, vendored in `static/` | same |
| `donor_counts/svensson.tsv.gz` | Svensson/Pachter Single Cell Studies Database, live sheet export, retrieved 2026-11-18, vendored in `static/` | same |
| `donor_counts/nakatsuka_arms.csv.gz` | Per-arm donor counts transcribed from Nakatsuka et al. 2025 *Nat Commun* 16:7436, Supplementary Data 1 | same (cases and controls counted separately) |
| `donor_counts/nakatsuka_sd1.xlsx` | That paper's Supplementary Data 1 as the publisher distributes it | not read by the pipeline; released so the transcription above can be checked against its source |
| `donor_counts/luecken_papers_info.csv.gz` | Lueckenlab's documented re-release of the donor-count curation behind the Svensson column | not read by the pipeline; released as the provenance of that column |
| `hgnc_complete_set_2026-09-04.txt` | HGNC monthly archive | Figure 6 (gene symbols, PANTHER join) |
| `PTHR19.0_human` | PANTHER 19.0 sequence classification | Figure 6 (protein classes) |
| `DatabaseExtract_v_1.01.csv` | Lambert et al. 2018, humantfs.ccbr.utoronto.ca, v1.01 | Figure 6 (TF families) |
| `gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz` | gnomAD v2.1.1 constraint | Figure 6 (LoF-intolerant genes) |

`MANIFEST.sha256` pins every file; `run.sh` refuses to run if the bundle does
not match. The two biomaRt caches are the exact annotation the paper was built
with (a live query would return a newer Ensembl release), so the R code is run
with `BIOMART_OFFLINE=true` and never queries Ensembl.
