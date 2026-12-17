# Synovial expression in osteoarthritis and rheumatoid arthritis

These files cover two GEO cohorts, the archived ComBat matrix, sample groups, RA co-expression analysis and differential expression with sensitivity analyses. OA denotes osteoarthritis and RA denotes rheumatoid arthritis.

## Files

| Item | Relative path | Contents |
| --- | --- | --- |
| Input matrices | [GSE55235](01_data/GSE55235.tsv) and [GSE55457](01_data/GSE55457.tsv) | Gene-level microarray intensities before study-specific log transformation, normalization and batch correction |
| Corrected matrix | [expression_combat.tsv](01_data/expression_combat.tsv) | 12,548 genes by 63 samples, in the archived ComBat column order |
| Sample key | [samples.tsv](01_data/samples.tsv) | Public GEO accession, diagnostic group and source dataset, in the same order as the matrix columns |
| RA network | [02_wgcna](02_wgcna/README.md) | R script and archived blue module for verification |
| Differential expression | [03_differential_expression](03_differential_expression/README.md) | R script for limma and sensitivity analyses, plus the aging gene list |

All tables use tabs. The first field in each expression matrix is `gene_symbol`. The remaining headers are public GSM accessions. Keep gene symbols as case-sensitive text to prevent automatic date conversion. The sample table intentionally retains only `sample_id`, `group` and `dataset`. Original sample titles, local patient codes, demographic fields and investigator details are excluded. GSM accessions permit linkage to the public source records.

| Dataset | Control | OA | RA | Total |
| --- | ---: | ---: | ---: | ---: |
| [GSE55235](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55235) | 10 | 10 | 10 | 30 |
| [GSE55457](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55457) | 10 | 10 | 13 | 33 |
| Combined | 20 | 20 | 23 | 63 |

## Run the analyses

Extract the archive and open a terminal in the directory containing this README. The scripts read local files and write tables under `results/`. Repeat runs overwrite those output tables. No downloads or package installation occur during analysis.

```sh
Rscript --vanilla run_all.R --check-only
Rscript --vanilla run_all.R
```

The first command checks dependencies, sample counts, IDs, gene order and matrix contents. The second runs the same checks, recomputes the RA network and verifies the blue gene set before running limma and the sensitivity analyses. Network construction needs several GB of memory. For differential expression alone, run `Rscript --vanilla 03_differential_expression/run.R` with limma installed. This uses the archived blue gene list and skips network reconstruction.

The tested environment used R 4.5.2 with limma 3.66.0, WGCNA 1.73, dynamicTreeCut 1.63-1 and fastcluster 1.3.0. Each module README describes its methods and output files. SHA256SUMS.txt records checksums for the distributed files.

## Data provenance and checks

Both inputs use the GPL96 platform and contain 12,548 distinct gene symbols each. The archived processing applied log2(x + 1) and quantile normalization separately to each input, retained complete common genes, and concatenated GSE55235 followed by GSE55457. It used parametric ComBat with dataset as the batch and no additional covariates. Recomputing these steps with limma 3.66.0 and sva 3.58.0 reproduced the archived values to within 5 x 10^-14. The shared matrix preserves the original numeric strings. The analysis scripts start from this matrix.

The RA network uses 23 RA samples and 18 controls after its own outlier check. The differential expression models keep all 20 controls. In the exploratory OA screen, 1,500 genes pass the cutoffs, 477 belong to the RA blue module and 29 also occur in the aging list. With BH adjustment for OA, the corresponding counts are 1,255, 366 and 26. The supplemental sensitivity code was reconstructed from the revised methods and tables. See the [analysis notes](03_differential_expression/README.md) for the distinct two-disease criteria.

