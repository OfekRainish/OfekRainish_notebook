# Downstream RNA-seq analysis: differential expression, ordination, GO enrichment and functional annotation

*Paenibacillus dendritiformis* C454, with and without surfactin, 20 h and 44 h, three biological replicates per group (12 samples).

This post documents everything done **after** read processing, that is, starting from the gene × sample counts table. Read alignment and counting are documented separately. Everything here is reproducible from a single R script plus four input files.

**Status:** this is the final analysis. It supersedes the earlier DESeq2 post from April 2025, which used a different model and included rRNA and tRNA genes.

---

## 1. What this analysis produces

| Output | Where it is used |
|---|---|
| DEG lists for 20 h, 44 h and the interaction | Results tables |
| Annotated volcano plots | Figure 4.6 A/B |
| Prophage volcano plot | Supplementary Figure S2 |
| NMDS ordination + PERMANOVA | Figure 4.4 |
| PCA | paper only |
| Directional GO enrichment figure | Figure 4.5 |
| Growth-confound Fisher test | Discussion |
| antiSMASH cluster response figure | Figure 4.7 |
| Candidate degrading enzymes | Table 4.2 |

---

## 2. Input files

Four files, all in the `deseq2/input` folder:

| File | Contents |
|---|---|
| `Counts.csv` | 5,690 genes × 12 samples. Row names are the full GTF attribute strings, which carry `gene_biotype` and `locus_tag`. |
| `metadata.csv` | Sample table: `TimePoint` (20, 44) and `Treatment` (control, treatment1). |
| `goTerms.xlsx` | Gene-to-GO mapping, built from UniProt GO IDs. |
| `volcano_gene_groups.csv` | The gene groups coloured on the volcano plots: `GeneID, group, panels, Annotation`. |

Samples are matched to the metadata **by name, not by position** — `read.csv` prefixes an `X` to column names that start with a digit, so positional matching silently mislabels the design.

---

## 3. The script

`RNAseq_pipeline_full.R`, about 800 lines in 20 sections. **The whole script is reproduced in §12 at the end of this post**, so the analysis can be re-run from this page alone. It sets its own working directory, creates a dated output folder (`results_YYYYMMDD`) and writes 31 files.

```
 0   Packages (incl. a base-R hypergeometric fallback for clusterProfiler)
 1   Settings
 2   Load counts and metadata
 3   Sample information
 4   Filter low-count genes
 5   Full model:  ~ TimePoint * Treatment
 6   Per-time-point models (for comparison only)
 7   Tables, DEG lists, plain volcano plots
 7b  Annotated volcano plots (20 h, 44 h, prophage)
 8   PCA
 8b  NMDS ordination + PERMANOVA (Bray-Curtis)
 8c  PERMANOVA on Euclidean distances + betadisper
 9   Gene sets and GO mapping
10   GO enrichment
11   GO figure
11b  Directional GO figure (down left / up right, counts on bars)
12   Growth-related gene definition by GO, with all descendant terms
13   Fisher's exact test per gene list
14   sessionInfo() for the Methods
```

### 3.1 Filtering

Two filters, in this order:

```r
keep <- rowSums(counts1 > 5) >= 3 & rowSums(counts1) > 100
remove_rRNA_tRNA <- TRUE    # protein-coding genes only
```

The expression filter keeps genes with more than 5 counts in at least 3 samples and more than 100 counts in total. The biotype filter then removes 30 non-coding genes: 29 tRNA genes and **one** rRNA gene.

That single rRNA gene matters more than its count suggests. `PDENDC454_r25833` alone carries **20,428,769 reads, 23% of the entire library**, and its share swings from 12.5% in one sample to 39.8% in another — a threefold difference between samples that reflects how well rRNA was depleted during library preparation, not biology. It was included in the earlier analysis and was what held the old ordination together. The 29 tRNA genes are the opposite case: together they account for about 27,000 reads, 0.03% of the library, and most would fail the expression filter anyway.

After both filters: **5,356 protein-coding genes tested**.

### 3.2 The model

One DESeq2 run on all 12 samples:

```r
design = ~ TimePoint * Treatment
```

Three contrasts are extracted:

- **20 h** — treated vs control at 20 h
- **44 h** — treated vs control at 44 h
- **interaction** — `TimePoint44.Treatmenttreatment1`, which equals log2FC(44 h) − log2FC(20 h), i.e. how much the response *changed* between the two time points

The interaction coefficient is **not** the 44 h result. In the earlier analysis these two were conflated, and a column labelled "44h" actually held the interaction. Section 7 names the output files explicitly to prevent this.

Per-time-point models (section 6) are run only to show that the fold changes agree; all reported numbers come from the full model.

Thresholds: `padj < 0.05` and `|log2FC| > 1`, strictly greater.

### 3.3 Results

| Contrast | DEGs | up | down |
|---|---|---|---|
| 20 h | **434** | 219 | 215 |
| 44 h | **196** | 22 | 174 |
| interaction | **285** | 119 | 166 |

646 unique genes appear in at least one list.

Two things stand out. The response is **much larger at 20 h than at 44 h** (434 vs 196), and at 44 h it is **overwhelmingly repressive** (174 of 196 genes down).

---

## 4. Ordination

![NMDS ordination of the VST-transformed counts, Bray-Curtis](../images/rnaseq-final/nmds-bray.png)

`metaMDS` on Bray-Curtis distances of VST-transformed counts, 100 random starts, `set.seed(1)`. PERMANOVA with `adonis2(..., by = "terms")`, 999 permutations, plus `betadisper` to check dispersion homogeneity.

| Term | R² | p |
|---|---|---|
| TimePoint | 0.582 | 0.001 |
| Treatment | 0.086 | 0.084 |
| TimePoint:Treatment | 0.068 | 0.104 |
| Residual | 0.264 | |

Time point dominates. Treatment and the interaction are not significant on their own.

**Two cautions worth recording.**

First, `adonis2` returns R² per term, and `adonis_res$R2[1]` is *not* the whole-model R² — it is the first term only. In the earlier analysis the three terms summed to 0.741, which was reported as a single whole-model value.

Second, PERMANOVA **cannot** be used to compare separation between the two time points. Within one time point there are 3 vs 3 samples, so there are only `choose(6,3)/2 = 10` distinct partitions and the smallest attainable p-value is 0.1. Any claim that separation is clearer at one time point than the other has to rest on the DEG counts (434 vs 196), not on a p-value.

**A third point, and the one worth having ready.** Section 8c of the script runs the
same PERMANOVA on **Euclidean** distances of the VST matrix, which is the standard
choice for RNA-seq counts and is exactly the geometry the PCA below displays, so that
test and that figure describe the same thing. It adds `betadisper` to check whether the
groups differ in scatter rather than in location, and it reports the Euclidean distance
between the treated and control centroids at each time point — a descriptive measure of
separation that does not depend on a p-value, and therefore does not run into the
ten-partition limit above.

Bray-Curtis is kept only for comparison with the thesis version. On these samples it
compresses the dissimilarities into a range of a few per cent and gives a degenerate
NMDS. The Bray-Curtis ordination is the one in the thesis (Fig. 4.4), so it stays, but
the Euclidean test is the better description of the same data and the centroid distances
are the better answer to "is the separation clearer at one time point than the other".

Outputs: `PERMANOVA_euclidean.csv`, `PERMANOVA_within_timepoint.csv`,
`centroid_distance_by_timepoint.csv`.

PCA on the same matrix is written out as well:

![PCA of the VST-transformed counts](../images/rnaseq-final/pca-vst.png)

The script can reproduce the earlier ordination exactly by setting `remove_rRNA_tRNA <- FALSE` and `vst(dds, blind = FALSE)`. Doing so returns a stress of 0.0354 and the term R² values that sum to 0.741 — confirming that the difference between the old and new ordinations comes from those two settings and from the rRNA gene, not from the corrected gene lists.

---

## 5. Volcano plots

Section 7b. Gene groups are read from `volcano_gene_groups.csv`; only significant genes are highlighted; labels are off and are added by hand afterwards.

### 20 h

![Volcano plot, 20 h, treated vs control, with gene groups coloured](../images/rnaseq-final/volcano-20h.png)

| Colour | Group | n |
|---|---|---|
| red | candidate surfactin-degrading enzymes | 9 |
| orange | chemotaxis | 6 |
| green | arginine biosynthesis | 8 |
| blue | genes inside antiSMASH clusters | 57 |

Two of the eight green genes (ArgF and a class III aminotransferase) were identified through the KEGG pathway and carry no `GO:0006526` annotation, which is why the GO enrichment bar shows 6 genes and the volcano shows 8. Argininosuccinate lyase (*argH*) is down-regulated, so the pathway is not uniformly induced.

### 44 h

![Volcano plot, 44 h, treated vs control](../images/rnaseq-final/volcano-44h.png)

Two further groups appear only in this panel: brown = transferase activity (13 genes), lavender = DNA topological change (4 genes, all small acid-soluble spore proteins).

### Prophage

![Volcano plot, 20 h, prophage genes highlighted](../images/rnaseq-final/volcano-prophage-20h.png)

**All 49 differentially expressed prophage genes are up-regulated at 20 h. None is down.** The set includes tail and baseplate proteins, two minor capsid proteins, a phage-like PBSX protein, a prophage antirepressor and two toxin secretion / phage lysis holins. The unanimity is the finding; the individual fold changes are modest (+1.0 to +1.7).

No gene belongs to two groups.

---

## 6. GO enrichment

`clusterProfiler::enricher` with a custom `TERM2GENE` built from `goTerms.xlsx`, hypergeometric test, Benjamini-Hochberg correction, `minGSSize = 10`, `maxGSSize = 500`. A base-R implementation using `phyper` is included as a fallback and was verified to reproduce clusterProfiler exactly.

![Directional GO enrichment, 20 h and 44 h](../images/rnaseq-final/go-enrichment.png)

Down-regulated genes extend left of a central axis, up-regulated right; bars carry gene counts; adjusted p-values are in a right-hand column; 44 h terms are grouped at the bottom below a grey separator.

| Term | Time | up | down | adj. p |
|---|---|---|---|---|
| phosphopantetheine binding | 20 h | 0 | 12 | 8.5 × 10⁻⁵ |
| amino acid activation for NRP biosynthesis | 20 h | 0 | 8 | 0.0055 |
| L-arginine biosynthetic process | 20 h | 5 | 1 | 0.0055 |
| chemotaxis | 20 h | 6 | 0 | 0.0055 |
| secondary metabolite biosynthetic process | 20 h | 0 | 8 | 0.014 |
| antibiotic biosynthetic process | 20 h | 0 | 7 | 0.016 |
| 3-oxoacyl-[ACP] synthase activity | 20 h | 0 | 5 | 0.044 |
| transferase activity | 44 h | 0 | 13 | 7.8 × 10⁻⁷ |
| DNA topological change | 44 h | 0 | 4 | 0.016 |

The repeated values at 0.0055 and 0.016 are genuine Benjamini-Hochberg behaviour, not an error.

### The background set

**This is the single most important detail in the enrichment.** The effective background is **4,061 genes, not 5,356** — only genes that carry at least one GO annotation can be tested. The proof is in the `BgRatio` column of the clusterProfiler output, which reads `30/4061`.

Any targeted test added later must use the same 4,061-gene background, or it is not comparable with this figure.

---

## 7. Growth confound test

Sections 12–13. The question: the treated cultures were at a somewhat lower density at 20 h, so is the 20 h transcriptional response mostly a growth-stage artefact?

Growth-related genes are defined from three GO roots **plus all their descendant terms**, expanded with `GO.db`:

```r
growth_roots <- c("GO:0006412",   # translation
                  "GO:0006260",   # DNA replication
                  "GO:0051301")   # cell division
```

This expands to **511 GO terms** covering **188 genes** of the 4,061 annotated ones (4.63%). The script computes the expansion itself rather than reading a precomputed file, so it has no external dependency.

Fisher's exact test, both numerator and denominator restricted to annotated genes:

| Contrast | annotated DEGs | growth-related | % | odds ratio | p |
|---|---|---|---|---|---|
| 20 h | 310 | 2 | 0.65 | 0.124 | **5.9 × 10⁻⁵** |
| interaction | 223 | 2 | 0.90 | — | 0.0027 |
| 44 h | 129 | 2 | 1.55 | — | 0.13 |

Growth-related genes are **significantly depleted** among the 20 h DEGs — 0.65% against a 4.63% background. The transcriptional response at 20 h is therefore not driven by the growth-stage difference. At 44 h the test is not significant, and since the two groups are matched for density at that time point the test is not needed there; only the 20 h result is reported.

`growth_test()` is written as a generic function taking a gene list, so any further targeted set can be tested against the same background by swapping the GO roots.

---

## 8. Functional annotation (run outside the R script)

These produced the content of the gene table and are **not** part of the pipeline. Each needs to be recorded in the Methods with its version.

| Tool | Version | Purpose | Output |
|---|---|---|---|
| NCBI `.gbff` / GTF | GCF_000245555.1 | product annotations, locus tags, biotypes | `Annotation` column |
| **InterProScan** | — | domain architecture | `InterPro prediction` column |
| **SignalP** | 6.0 | secretion signals, classified SP / LIPO / OTHER | `Prediction (SignalP-6.0)` column |
| **antiSMASH** | 6.0 | biosynthetic gene clusters | region GenBank files, 17 cluster columns |
| **UniProt** | — | source of the GO IDs | `goTerms.xlsx` |
| **KEGG mapper** | — | arginine pathway membership | Supplementary Figure 3 |
| BLASTp / Smith-Waterman | — | homology searches against reference enzymes | — |

Two gaps worth flagging:

- InterProScan was run in two batches and **not every gene in the final table is covered by either output file**. At least one gene of interest has an InterPro annotation in the table with no corresponding record in the TSVs. Any gene carrying an argument in the paper needs its annotation re-verified.
- SignalP was run only on the protein set available at the time; genes added by the corrected analysis need re-checking.

### antiSMASH clusters

![antiSMASH clusters and their transcriptional response](../images/rnaseq-final/antismash-clusters.png)

antiSMASH v6 found 15 regions with differentially expressed genes. The base images come from the antiSMASH output pages; the arrows marking differentially expressed genes were added.

Two points on the bookkeeping. antiSMASH **does not rename genes** — the region GenBank files use the original `PDENDC454_` locus tags, so cluster membership can be checked directly. 282 of the 292 annotated cluster genes are among the 5,356 tested; the rest are antiSMASH-predicted ORFs with no NCBI annotation, or genes below the expression filter.

The cluster assignments in the earlier analysis were unreliable in both directions: eleven differentially expressed genes that do sit inside a region were absent from the old cluster sheet, and 55 of the 111 genes listed there belong to no v6 region at all. The seven antiSMASH columns in the current table — region, gene order along the region, `gene_kind`, product, start, end, strand — were rebuilt from the region GenBank files and supersede all of it.

---

## 9. What is not reproducible from the script

Recorded so it is not forgotten:

1. **Read alignment and counting.** featureCounts parameters were recovered from the output file header (`v2.0.8 -T 4 -t gene -g gene_id -F GTF`, single-end, unstranded). The **Bowtie2 command line and overall alignment rate have not been located** and need to be recovered from a run log.
2. **Cluster response categories** (Table 4.1). Computed from the antiSMASH region GenBank files with a separate script, not in the pipeline. This is the one that produces numbers quoted in the text, so it is the one most in need of deposited code.
3. **Candidate enzyme filter** (Table 4.2). The SignalP + InterPro + product-annotation filter, applied by hand.
4. **Supplementary Figure 3** (KEGG), the arrows on the cluster figure, and the conceptual model figure — all made in external tools.

---

## 10. Files

```
deseq2/
├── input/
│   ├── Counts.csv
│   ├── metadata.csv
│   ├── goTerms.xlsx
│   ├── volcano_gene_groups.csv
│   └── results_YYYYMMDD/          <- created by the script, 31 files
│       ├── dds_fullModel.rds
│       ├── DEG_summary.csv
│       ├── DEGs_{20h,44h,interaction}_fullModel.csv
│       ├── DESeq2_all_genes_*.csv
│       ├── NMDS_coordinates.csv, PERMANOVA_bray.csv, NMDS_vst_bray.png/pdf
│       ├── PCA_coordinates.csv, PCA_vst.png
│       ├── volcano_annotated_{20h,44h}.png/pdf
│       ├── volcano_prophage_20h.png/pdf
│       ├── volcano_highlighted_genes.csv
│       ├── GO_{significant,all_terms,genes_per_term}_*.csv
│       ├── GO_enrichment_directional.png/pdf
│       ├── growth_related_test.csv
│       ├── size_factors.csv
│       └── sessionInfo.txt
└── output/claud_adj_final_table/
    ├── RNAseq_pipeline_full.R
    ├── DEG_table_final_proteinCoding_fullModel_v3.xlsx   <- 18 sheets
    ├── DEGs_interpro_output.tsv
    └── interpro 77 new genes.tsv
```

---

## 11. Still open

- Bowtie2 command line and alignment rate
- `Counts.txt.summary` from featureCounts (not in the output folder; assigned-read totals were recovered from the counts file instead: 5.71–10.85 M per sample, 88.87 M total)
- InterProScan coverage of every gene in the final table
- Code for Table 4.1 and Table 4.2
- Data deposition: SRA/GEO accession, and a Zenodo DOI for this notebook

---

## 12. The full script

`RNAseq_pipeline_full.R`, reproduced in full. It consolidates the four scripts used earlier (`deseq2_reanalysis_Dec2026.R`, `GO_enrichment_final.R`, `GO_names_lookup.R`, `GO_offspring_lookup.R`).

Three things to change before running it elsewhere:

- `base_dir` in section 1 is a local path on the machine it was written on.
- The install block in section 0 is commented out; uncomment it on a new machine.
- `nmds_try` is 100 here; the note in section 8b says to raise it to 1000 for a final figure.

Both `clusterProfiler` and `vegan` are optional: the script falls back to a base-R hypergeometric test if the first is missing, and skips NMDS/PERMANOVA if the second is. The notes at the end of the script cover the Windows Smart App Control problem that caused this.

```r
## =============================================================================
##  P. dendritiformis C454 + surfactin — full RNA-seq analysis pipeline
##  One script: DESeq2 -> DEG lists -> volcanoes -> PCA/NMDS+PERMANOVA
##              -> GO enrichment -> growth-confound test
##
##  Consolidates the four scripts used so far:
##    deseq2_reanalysis_Dec2026.R, GO_enrichment_final.R,
##    GO_names_lookup.R, GO_offspring_lookup.R
##
##  INPUTS (put all three in one folder, set base_dir below):
##    Counts.csv     featureCounts output, gene IDs as row names
##    metadata.csv   12 rows; columns Treatment (control/treatment1) and TimePoint (20/44)
##    goTerms.xlsx   two columns: gene ID, GO ID  (UniProt -> Galaxy -> python cleaning)
##
##  OUTPUT: everything is written to <base_dir>/results_<date>/
##
##  NOTE ON WINDOWS: loading DESeq2 previously failed on this computer with
##  "An Application Control policy has blocked this file" (Smart App Control).
##  If that happens again, section 0 will stop with an error. See the notes at
##  the end of this file.
## =============================================================================


## ---- 0. Packages -----------------------------------------------------------
## Run ONCE on a new computer, then comment the install block out again.

# install.packages(c("BiocManager", "ggplot2", "readxl", "dplyr", "stringr"))
# BiocManager::install(c("DESeq2", "clusterProfiler", "GO.db"), ask = FALSE, update = FALSE)

library(DESeq2)
library(ggplot2)
library(readxl)
library(dplyr)
library(stringr)
library(GO.db)
library(AnnotationDbi)   # provides keys(), Term(), Ontology(); GO.db does not always attach it

## clusterProfiler is optional. On some Windows machines it cannot be loaded
## (Smart App Control blocks gdtools.dll). If it is unavailable the script uses
## the built-in hypergeometric test in section 10, which gives the same result.
have_cp <- suppressWarnings(tryCatch({ library(clusterProfiler); TRUE },
                                     error = function(e) FALSE))
cat("clusterProfiler available:", have_cp, "\n")

## Base-R equivalent of clusterProfiler::enricher (hypergeometric test + BH).
enrich_hyper <- function(gene, universe, TERM2GENE, TERM2NAME,
                         minGSSize = 10, maxGSSize = 500) {
  t2g <- unique(as.data.frame(TERM2GENE)); names(t2g) <- c("term", "gene")
  t2g <- t2g[t2g$gene %in% universe, ]
  sz  <- table(t2g$term)
  t2g <- t2g[t2g$term %in% names(sz)[sz >= minGSSize & sz <= maxGSSize], ]
  N <- length(unique(t2g$gene))                 # annotated background
  q <- intersect(unique(gene), unique(t2g$gene))
  n <- length(q)
  rows <- lapply(unique(t2g$term), function(tm) {
    g_in <- unique(t2g$gene[t2g$term == tm]); hit <- intersect(q, g_in)
    if (length(hit) == 0) return(NULL)
    data.frame(ID = tm, Description = NA_character_,
               GeneRatio = paste0(length(hit), "/", n),
               BgRatio   = paste0(length(g_in), "/", N),
               pvalue = phyper(length(hit) - 1, length(g_in), N - length(g_in),
                               n, lower.tail = FALSE),
               Count = length(hit), geneID = paste(hit, collapse = "/"),
               stringsAsFactors = FALSE)
  })
  res <- do.call(rbind, rows)
  if (is.null(res)) return(data.frame())
  res$p.adjust    <- p.adjust(res$pvalue, method = "BH")
  res$Description <- TERM2NAME$name[match(res$ID, TERM2NAME$go_term)]
  res$Description[is.na(res$Description)] <- res$ID[is.na(res$Description)]
  res[order(res$pvalue),
      c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count", "geneID")]
}


## ---- 1. Settings -----------------------------------------------------------
## Use forward slashes in Windows paths.
base_dir <- "C:/Users/ofekr/OneDrive/Documents/Claude/Projects/Reasearch/MA/RNA seq/Data Analyzing/deseq2/input"
setwd(base_dir)

out_dir <- file.path(base_dir, paste0("results_", format(Sys.Date(), "%Y%m%d")))
dir.create(out_dir, showWarnings = FALSE)

padj_cut <- 0.05        # adjusted p-value cutoff
lfc_cut  <- 1           # |log2 fold change| > 1  (strictly greater)
remove_rRNA_tRNA <- TRUE   # TRUE = protein-coding genes only (the final analysis)

col_20h <- "firebrick1"   # red  = 20 h, as in the thesis figure
col_44h <- "#00B2EE"      # blue = 44 h
n_top   <- 10             # GO terms shown per time point in the figure


## =============================================================================
##  PART A — DIFFERENTIAL EXPRESSION
## =============================================================================

## ---- 2. Load data ----------------------------------------------------------
counts1 <- read.csv("Counts.csv", header = TRUE, row.names = 1,
                    check.names = FALSE, stringsAsFactors = FALSE)
design1 <- read.csv("metadata.csv", header = TRUE, row.names = 1,
                    stringsAsFactors = FALSE)

cat("Counts table:", nrow(counts1), "genes x", ncol(counts1), "columns\n")
print(colnames(counts1)); print(design1)

stopifnot(all(sapply(counts1, is.numeric)))   # no stray text columns

# Match samples by NAME, not position (read.csv prefixes "X" to names starting with a digit)
colnames(counts1) <- sub("^X", "", colnames(counts1))
if (!setequal(colnames(counts1), rownames(design1)))
  stop("Sample names in Counts.csv and metadata.csv do not match.")
counts1 <- counts1[, rownames(design1)]
stopifnot(identical(colnames(counts1), rownames(design1)))


## ---- 3. Sample information -------------------------------------------------
colData <- design1
colData$Treatment <- factor(colData$Treatment)
colData$TimePoint <- factor(colData$TimePoint)

if (!"control" %in% levels(colData$Treatment))
  stop("No level called 'control' in Treatment. Levels: ",
       paste(levels(colData$Treatment), collapse = ", "))
colData$Treatment <- relevel(colData$Treatment, ref = "control")
# TimePoint reference stays the first level (20), so the full model's
# "Treatment_..." coefficient is the treatment effect AT 20 h.

cat("\nTreatment levels:", levels(colData$Treatment), "\n")
cat("TimePoint levels:", levels(colData$TimePoint), "\n")
print(table(colData$TimePoint, colData$Treatment))   # 3 in every cell


## ---- 4. Filter low-count genes ---------------------------------------------
# Row names are full GTF attribute strings; use them to spot rRNA/tRNA,
# then shorten to the locus tag (PDENDC454_12640) for readable output.
rna_genes  <- grepl('gene_biotype "(rRNA|tRNA)"', rownames(counts1))
short_ids  <- sub('.*gene_id "([^"]+)".*', "\\1", rownames(counts1))
cat("\nrRNA/tRNA genes in Counts.csv:", sum(rna_genes), "\n")
if (!anyDuplicated(short_ids)) rownames(counts1) <- short_ids

keep <- rowSums(counts1 > 5) >= 3 & rowSums(counts1) > 100
if (remove_rRNA_tRNA) keep <- keep & !rna_genes
counts3 <- counts1[keep, ]
cat("Genes after filtering:", nrow(counts3), "\n")   # expect 5356


## ---- 5. Full model: ~ TimePoint * Treatment --------------------------------
## One model on all 12 samples (DESeq2 vignette recommendation); the three
## comparisons are pulled out as contrasts.
dds <- DESeqDataSetFromMatrix(countData = as.matrix(counts3),
                              colData   = colData,
                              design    = ~ TimePoint * Treatment)
dds <- DESeq(dds)
print(resultsNames(dds))

trt_name <- grep("^Treatment_",  resultsNames(dds), value = TRUE)  # effect at 20 h
int_name <- grep("\\.Treatment", resultsNames(dds), value = TRUE)  # interaction
stopifnot(length(trt_name) == 1, length(int_name) == 1)

res_20h_full <- results(dds, name = trt_name)
res_int_full <- results(dds, name = int_name)
res_44h_full <- results(dds, contrast = list(c(trt_name, int_name)))  # effect at 44 h

saveRDS(dds, file.path(out_dir, "dds_fullModel.rds"))
write.csv(data.frame(sample = colnames(dds), sizeFactor = sizeFactors(dds)),
          file.path(out_dir, "size_factors.csv"), row.names = FALSE)


## ---- 6. Per-time-point models (for comparison only) ------------------------
run_subset <- function(tp) {
  idx <- colData$TimePoint == tp
  d <- DESeqDataSetFromMatrix(countData = as.matrix(counts3[, idx]),
                              colData   = droplevels(colData[idx, ]),
                              design    = ~ Treatment)
  d <- DESeq(d)
  results(d, name = grep("^Treatment_", resultsNames(d), value = TRUE))
}
tps <- levels(colData$TimePoint)
res_20h_sub <- run_subset(tps[1])
res_44h_sub <- run_subset(tps[2])


## ---- 7. Tables, DEG lists, volcano plots -----------------------------------
make_table <- function(res) {
  df <- as.data.frame(res)
  df$GeneID      <- rownames(df)
  df$significant <- as.integer(!is.na(df$padj) & df$padj < padj_cut &
                                 abs(df$log2FoldChange) > lfc_cut)
  df$direction   <- ifelse(df$significant == 1,
                           ifelse(df$log2FoldChange > 0, "up", "down"), "ns")
  df[, c("GeneID", setdiff(names(df), "GeneID"))]
}

analyses <- list("20h_fullModel"         = res_20h_full,
                 "44h_fullModel"         = res_44h_full,
                 "interaction_fullModel" = res_int_full,
                 "20h_subsetModel"       = res_20h_sub,
                 "44h_subsetModel"       = res_44h_sub)

summary_tab <- data.frame(); deg_sets <- list(); tables <- list()

for (nm in names(analyses)) {
  df <- make_table(analyses[[nm]])
  tables[[nm]]  <- df
  deg_sets[[nm]] <- df$GeneID[df$significant == 1]

  write.csv(df, file.path(out_dir, paste0("DESeq2_all_genes_", nm, ".csv")), row.names = FALSE)
  write.csv(df[df$significant == 1, ],
            file.path(out_dir, paste0("DEGs_", nm, ".csv")), row.names = FALSE)

  summary_tab <- rbind(summary_tab, data.frame(
    analysis = nm, genes_tested = nrow(df), padj_NA = sum(is.na(df$padj)),
    DEGs = sum(df$significant),
    up = sum(df$direction == "up"), down = sum(df$direction == "down")))

  p <- ggplot(df[!is.na(df$padj), ],
              aes(x = log2FoldChange, y = -log10(padj), colour = direction)) +
    geom_point(size = 1, alpha = 0.7) +
    scale_colour_manual(values = c(up = "#D55E00", down = "#0072B2", ns = "grey70")) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(padj_cut),     linetype = "dashed", colour = "grey40") +
    labs(title = nm, x = "log2 fold change", y = "-log10 adjusted p-value", colour = NULL) +
    theme_classic()
  ggsave(file.path(out_dir, paste0("volcano_", nm, ".png")), p, width = 6, height = 5, dpi = 300)
}

cat("\n===== DEG counts (padj <", padj_cut, ", |log2FC| >", lfc_cut, ") =====\n")
print(summary_tab)   # expect 434 / 196 / 285 for the three full-model rows
write.csv(summary_tab, file.path(out_dir, "DEG_summary.csv"), row.names = FALSE)

cat("\nDE at both 20 h and 44 h (full model):",
    length(intersect(deg_sets[["20h_fullModel"]], deg_sets[["44h_fullModel"]])), "\n")


## ---- 7b. Thesis-style annotated volcano plots (20 h and 44 h) --------------
##  Two panels, treated vs control within each time point (no interaction).
##  Highlighted groups and colours:
##    red       candidate surfactin-degrading enzymes (9, thesis Table 4.2)  both panels
##    orange    chemotaxis (GO:0006935)                                      both panels
##    green     arginine biosynthesis (GO:0006526 + 2 KEGG-pathway genes)    both panels
##    blue      genes inside antiSMASH biosynthetic gene clusters            both panels
##    brown     transferase activity (GO:0016740, enriched at 44 h)          44 h only
##    lavender  DNA topological change (GO:0006265, enriched at 44 h)        44 h only
##    black     prophage-related genes                                       Fig. S2 only
##  The last group carries panels = "S2" in the CSV, so it is drawn only in the
##  supplementary prophage figure and never in Figure 4.6.
##  No text labels are drawn (label_groups is empty): the points are colour-coded
##  and the labels are added by hand afterwards. volcano_highlighted_genes.csv
##  lists every highlighted gene per panel with its gbff annotation, log2FC and
##  adjusted p, so the labels can be placed from that file.
##  Group membership, the panel each group belongs to and the gbff annotation
##  all come from one plain CSV, so the script never opens the .xlsx
##  (no readxl, no compiled-package risk). Keep volcano_gene_groups.csv in base_dir.

grp_file <- file.path(base_dir, "volcano_gene_groups.csv")

grp_cols <- c(candidate       = "#E31A1C",   # red
              chemotaxis      = "#FF8C00",   # yellow-orange
              arginine        = "#33A02C",   # green
              antiSMASH       = "#1F78B4",   # blue
              transferase     = "#8B5E3C",   # brown      (44 h only)
              DNA_topological = "#8E7CC3",   # lavender   (44 h only)
              prophage        = "#000000")   # black      (supplementary figure only)
grp_labs <- c(candidate       = "Candidate surfactin-degrading enzymes",
              chemotaxis      = "Chemotaxis",
              arginine        = "Arginine biosynthesis",
              antiSMASH       = "antiSMASH BGC genes",
              transferase     = "Transferase activity",
              DNA_topological = "DNA topological change",
              prophage        = "Prophage-related genes")

## --- knobs you may want to change ---
highlight_only_significant <- TRUE          # colour a group gene only if it is a DEG in that panel
label_groups  <- character(0)               # no labels: they are added by hand in the
                                            #   figure editor. Put group names here to
                                            #   switch them back on, e.g. c("candidate").
                                            #   volcano_highlighted_genes.csv lists every
                                            #   coloured gene with its annotation.
label_locus   <- FALSE                      # TRUE prints "locus_tag: annotation"
label_size    <- 2.9
label_gutter  <- 0.45                       # blank strip on the right, as a fraction of the
                                            #   x range, that all labels are pushed into
fig_w <- 8.5; fig_h <- 6                    # inches (no label gutter needed)
col_ns   <- "grey75"                        # not significant
col_sig  <- "#A6CEE3"                       # light blue: DEG, not in a highlighted group

have_repel <- suppressWarnings(tryCatch({ library(ggrepel); TRUE },
                                        error = function(e) FALSE))
if (!have_repel)
  cat("\nNOTE: ggrepel not installed - labels drawn with geom_text and may overlap.",
      "\n      install.packages('ggrepel') for non-overlapping labels.\n")

volcano_annotated <- function(nm, panel_title, panel_key, grp) {
  g <- grp[grepl(panel_key, grp$panels, fixed = TRUE), ]
  keep_lv <- names(grp_cols)[names(grp_cols) %in% unique(as.character(g$group))]
  g$group <- factor(as.character(g$group), levels = keep_lv)

  df <- tables[[nm]]
  df <- df[!is.na(df$padj), ]
  df$group <- g$group[match(df$GeneID, g$GeneID)]
  df$ann   <- g$Annotation[match(df$GeneID, g$GeneID)]
  if (highlight_only_significant) df$group[df$significant == 0] <- NA

  bg <- df[is.na(df$group), ]
  hi <- df[!is.na(df$group), ]
  hi <- hi[order(hi$group, decreasing = TRUE), ]    # candidates drawn last, on top

  ## keep only groups that actually have a point in this panel, so the legend
  ## of the 44 h panel does not list chemotaxis and arginine with nothing shown
  keep_lv  <- keep_lv[keep_lv %in% unique(as.character(hi$group))]
  hi$group <- factor(as.character(hi$group), levels = keep_lv)

  lab <- hi[as.character(hi$group) %in% label_groups, ]
  if (nrow(lab) > 0) {
    lab$txt <- if (label_locus) paste0(lab$GeneID, ": ", lab$ann) else lab$ann
    empty   <- is.na(lab$txt) | trimws(lab$txt) == ""
    lab$txt[empty] <- lab$GeneID[empty]             # never leave a point unlabelled
  }

  ## reserve a blank strip on the right and keep the axis ticks over the data
  xr    <- range(df$log2FoldChange, na.rm = TRUE)
  pad   <- if (nrow(lab) > 0) diff(xr) * label_gutter else diff(xr) * 0.03
  x_lim <- c(xr[1] - diff(xr) * 0.03, xr[2] + pad)
  brk   <- pretty(xr); brk <- brk[brk >= xr[1] & brk <= xr[2]]
  x_lab_start <- xr[2] + pad * 0.12        # labels start here and never go left of it

  p <- ggplot() +
    geom_point(data = bg[bg$significant == 0, ], aes(log2FoldChange, -log10(padj)),
               colour = col_ns,  size = 1.1, alpha = 0.65) +
    geom_point(data = bg[bg$significant == 1, ], aes(log2FoldChange, -log10(padj)),
               colour = col_sig, size = 1.1, alpha = 0.85) +
    geom_point(data = hi, aes(log2FoldChange, -log10(padj), colour = group), size = 2.2) +
    scale_colour_manual(values = grp_cols[keep_lv], labels = grp_labs[keep_lv],
                        drop = FALSE, name = NULL) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed",
               colour = "grey50", linewidth = 0.3) +
    ## cut-off line and x axis stop at the data; they do not run under the labels
    annotate("segment", x = x_lim[1], xend = xr[2],
             y = -log10(padj_cut), yend = -log10(padj_cut),
             linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    annotate("segment", x = x_lim[1], xend = xr[2], y = -Inf, yend = -Inf,
             colour = "black", linewidth = 0.5) +
    scale_x_continuous(limits = x_lim, breaks = brk, expand = c(0, 0)) +
    labs(title = panel_title,
         x = expression(log[2]~fold~change),
         y = expression(-log[10]~adjusted~italic(p))) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 12) +
    theme(legend.position = "right", plot.title = element_text(face = "bold"),
          axis.line.x = element_blank(),   # drawn by the annotate() segment above
          plot.margin = margin(10, 14, 10, 10))

  if (nrow(lab) > 0) {
    p <- p + if (have_repel) {
      ggrepel::geom_text_repel(data = lab,
        aes(log2FoldChange, -log10(padj), label = txt, colour = group),
        size = label_size, show.legend = FALSE, max.overlaps = Inf,
        xlim = c(x_lab_start, NA),      # all labels live in the right-hand strip
        direction = "y", hjust = 0,     # stack vertically, left-aligned
        box.padding = 0.25, point.padding = 0.3, min.segment.length = 0,
        force = 2, force_pull = 0.05, max.iter = 20000,
        segment.size = 0.25, segment.colour = "grey55",
        segment.alpha = 0.9, seed = 1)
    } else {
      ## no ggrepel: stack the labels evenly in the right-hand strip by hand
      l2 <- lab[order(-lab$padj), ]
      yr <- range(-log10(df$padj), na.rm = TRUE)
      l2$ly <- if (nrow(l2) > 1) seq(yr[1], yr[2] * 0.95, length.out = nrow(l2)) else yr[2] * 0.6
      l2$lx <- x_lab_start
      list(
        geom_segment(data = l2,
          aes(x = log2FoldChange, y = -log10(padj), xend = lx, yend = ly),
          colour = "grey55", linewidth = 0.25),
        geom_text(data = l2, aes(lx, ly, label = txt, colour = group),
          size = label_size, hjust = 0, show.legend = FALSE))
    }
  }
  p
}

if (!file.exists(grp_file)) {
  cat("\nNOTE: ", grp_file, " not found - annotated volcanoes skipped.\n", sep = "")
} else {
  grp <- read.csv(grp_file, stringsAsFactors = FALSE)
  grp$group <- factor(grp$group, levels = names(grp_cols))
  cat("\nHighlight groups read from volcano_gene_groups.csv:\n")
  print(table(grp$group, grp$panels))

  p20 <- volcano_annotated("20h_fullModel", "A   20 h, surfactin vs control", "20h", grp)
  p44 <- volcano_annotated("44h_fullModel", "B   44 h, surfactin vs control", "44h", grp)

  for (x in list(list(p = p20, f = "volcano_annotated_20h"),
                 list(p = p44, f = "volcano_annotated_44h"))) {
    ggsave(file.path(out_dir, paste0(x$f, ".png")), x$p, width = fig_w, height = fig_h, dpi = 300)
    ggsave(file.path(out_dir, paste0(x$f, ".pdf")), x$p, width = fig_w, height = fig_h)
  }
  print(p20); print(p44)

  ## every highlighted gene in each panel, with annotation - supplementary table
  hl_report <- do.call(rbind, lapply(list(c("20h_fullModel", "20h"),
                                          c("44h_fullModel", "44h")), function(z) {
    nm <- z[1]; pk <- z[2]
    g  <- grp[grepl(pk, grp$panels, fixed = TRUE), ]
    d  <- tables[[nm]]
    d$group <- g$group[match(d$GeneID, g$GeneID)]
    d <- d[!is.na(d$group) & d$significant == 1, ]
    if (nrow(d) == 0) return(NULL)
    data.frame(analysis = nm, GeneID = d$GeneID, group = d$group,
               log2FoldChange = round(d$log2FoldChange, 3), padj = signif(d$padj, 3),
               Annotation = g$Annotation[match(d$GeneID, g$GeneID)])
  }))
  write.csv(hl_report, file.path(out_dir, "volcano_highlighted_genes.csv"), row.names = FALSE)
  cat("\nHighlighted genes shown per panel:\n")
  print(table(hl_report$analysis, hl_report$group))

  ## -- Supplementary Figure S2: prophage-related genes at 20 h ---------------
  ## Same 20 h data, prophage genes alone in black. These rows carry
  ## panels = "S2" in the CSV, so they never appear in Figure 4.6.
  pS2 <- volcano_annotated("20h_fullModel",
                           "Prophage-related genes, 20 h, surfactin vs control",
                           "S2", grp)
  ggsave(file.path(out_dir, "volcano_prophage_20h.png"), pS2,
         width = fig_w, height = fig_h, dpi = 300)
  ggsave(file.path(out_dir, "volcano_prophage_20h.pdf"), pS2,
         width = fig_w, height = fig_h)
  print(pS2)

  gS2 <- grp[grp$panels == "S2", ]
  dS2 <- tables[["20h_fullModel"]]
  dS2 <- dS2[dS2$GeneID %in% gS2$GeneID & dS2$significant == 1, ]
  write.csv(data.frame(GeneID = dS2$GeneID,
                       log2FoldChange = round(dS2$log2FoldChange, 3),
                       padj = signif(dS2$padj, 3),
                       Annotation = gS2$Annotation[match(dS2$GeneID, gS2$GeneID)]),
            file.path(out_dir, "volcano_prophage_genes.csv"), row.names = FALSE)
  cat("\nProphage genes in Fig. S2: ", nrow(dS2),
      "  (up ", sum(dS2$log2FoldChange > 0),
      ", down ", sum(dS2$log2FoldChange < 0), ")\n", sep = "")
}


## ---- 8. PCA ----------------------------------------------------------------
vsd <- vst(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = c("TimePoint", "Treatment"), returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"))
p_pca <- ggplot(pca, aes(PC1, PC2, colour = Treatment, shape = TimePoint)) +
  geom_point(size = 3) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) +
  theme_classic()
ggsave(file.path(out_dir, "PCA_vst.png"), p_pca, width = 6, height = 5, dpi = 300)
write.csv(pca, file.path(out_dir, "PCA_coordinates.csv"), row.names = FALSE)


## ---- 8b. NMDS ordination + PERMANOVA ---------------------------------------
##  Bray-Curtis NMDS on the VST matrix, as in the thesis (Fig. 4.4), with
##  PERMANOVA (adonis2) on the same distance matrix.
##  vegan is a compiled package, so it is optional here: if it cannot be loaded
##  the section is skipped and the PCA above still stands as the ordination.

set.seed(1)                       # metaMDS starts from random configurations
nmds_dist  <- "bray"
nmds_try   <- 100                 # random starts; raise to 1000 for the final figure
nmds_perm  <- 999                 # PERMANOVA permutations

have_vegan <- suppressWarnings(tryCatch({ library(vegan); TRUE },
                                        error = function(e) FALSE))

if (!have_vegan) {
  cat("\nNOTE: vegan not available - NMDS and PERMANOVA skipped.",
      "\n      install.packages('vegan'); the PCA in section 8 is unaffected.\n")
} else {
  vst_counts <- assay(vsd)

  ## Bray-Curtis assumes non-negative values. VST output is normally >= 0,
  ## but check rather than assume - a negative entry would silently distort it.
  if (min(vst_counts) < 0) {
    cat("\nWARNING: the VST matrix contains negative values (min = ",
        round(min(vst_counts), 3), ").\n",
        "         Bray-Curtis is not defined for negative data; values were\n",
        "         floored at 0 for the ordination. Consider Euclidean distance\n",
        "         (which is what the PCA in section 8 already shows) instead.\n", sep = "")
    vst_counts[vst_counts < 0] <- 0
  }

  nmds1 <- metaMDS(t(vst_counts), k = 2, distance = nmds_dist,
                   try = nmds_try, trymax = nmds_try, trace = 0)
  cat("\nNMDS stress =", round(nmds1$stress, 4),
      " converged:", nmds1$converged >= 1, "\n")
  if (nmds1$stress > 0.2)
    cat("NOTE: stress > 0.2 - the two-dimensional layout is a poor summary.\n")

  ## PERMANOVA on the same distances. by = "terms" is set explicitly so the
  ## table does not change with the vegan version.
  bray_dist  <- vegdist(t(vst_counts), method = nmds_dist)
  adonis_res <- adonis2(bray_dist ~ TimePoint * Treatment,
                        data = as.data.frame(colData),
                        permutations = nmds_perm, by = "terms")
  cat("\nPERMANOVA (", nmds_perm, " permutations):\n", sep = "")
  print(adonis_res)
  write.csv(cbind(term = rownames(adonis_res), as.data.frame(adonis_res)),
            file.path(out_dir, "PERMANOVA_bray.csv"), row.names = FALSE)

  ## pull each term separately - do not quote R2[1] as if it were the whole model
  get_term <- function(tm) {
    i <- match(tm, rownames(adonis_res))
    if (is.na(i)) return(c(NA, NA))
    c(round(adonis_res$R2[i], 3), adonis_res$`Pr(>F)`[i])
  }
  a_time <- get_term("TimePoint")
  a_trt  <- get_term("Treatment")
  a_int  <- get_term("TimePoint:Treatment")

  df_nmds <- as.data.frame(nmds1$points)
  df_nmds$sample    <- rownames(nmds1$points)
  df_nmds$TimePoint <- colData$TimePoint
  df_nmds$Treatment <- colData$Treatment
  write.csv(df_nmds, file.path(out_dir, "NMDS_coordinates.csv"), row.names = FALSE)

  sub <- sprintf(
    "Bray-Curtis on VST, stress = %.3f  |  PERMANOVA: time point R\u00b2 = %.3f, p = %.3f; treatment R\u00b2 = %.3f, p = %.3f; interaction R\u00b2 = %.3f, p = %.3f",
    nmds1$stress, a_time[1], a_time[2], a_trt[1], a_trt[2], a_int[1], a_int[2])

  p_nmds <- ggplot(df_nmds, aes(MDS1, MDS2, colour = Treatment, shape = TimePoint)) +
    geom_point(size = 4) +
    labs(title = "NMDS ordination of the 12 samples", subtitle = sub,
         x = "NMDS1", y = "NMDS2") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 8, colour = "grey30"))

  ggsave(file.path(out_dir, "NMDS_vst_bray.png"), p_nmds, width = 7, height = 5.5, dpi = 300)
  ggsave(file.path(out_dir, "NMDS_vst_bray.pdf"), p_nmds, width = 7, height = 5.5)
  print(p_nmds)
}



## ---- 8c. PERMANOVA on Euclidean distances (matches the PCA) -----------------
##  Euclidean distance on the VST matrix is the standard choice for RNA-seq
##  counts and is exactly the geometry the PCA in section 8 displays, so this
##  test and that figure describe the same thing.
##  Bray-Curtis (section 8b) compresses these samples into a dissimilarity range
##  of a few per cent and gives a degenerate NMDS, so it is kept only for
##  comparison with the thesis version.

if (!have_vegan) {
  cat("\nNOTE: vegan not available - Euclidean PERMANOVA skipped.\n")
} else {
  euc_dist <- dist(t(assay(vsd)), method = "euclidean")

  ad_euc <- adonis2(euc_dist ~ TimePoint * Treatment,
                    data = as.data.frame(colData),
                    permutations = nmds_perm, by = "terms")
  cat("\nPERMANOVA on Euclidean distances of the VST matrix (",
      nmds_perm, " permutations):\n", sep = "")
  print(ad_euc)
  write.csv(cbind(term = rownames(ad_euc), as.data.frame(ad_euc)),
            file.path(out_dir, "PERMANOVA_euclidean.csv"), row.names = FALSE)

  ## Dispersion check: PERMANOVA can be driven by unequal spread rather than by
  ## a shift in location. A significant betadisper means the groups differ in
  ## scatter, which changes how the PERMANOVA result should be read.
  bd <- betadisper(euc_dist, colData$TimePoint)
  cat("\nHomogeneity of dispersion across time points (betadisper):\n")
  print(anova(bd))

  ## Within each time point, treatment alone. NOTE the hard limit: with 3 vs 3
  ## there are only choose(6,3)/2 = 10 distinct partitions, so the smallest
  ## attainable p-value is 0.1. These tests CANNOT reach p < 0.05 whatever the
  ## data show - report them as descriptive, or use the DEG counts instead.
  cat("\nWithin-time-point PERMANOVA (treatment only).",
      "\n  Minimum attainable p with 3 vs 3 is 0.1 - these cannot be significant.\n")
  within_tab <- do.call(rbind, lapply(levels(colData$TimePoint), function(tp) {
    idx <- colData$TimePoint == tp
    d   <- dist(t(assay(vsd)[, idx]), method = "euclidean")
    cd  <- droplevels(as.data.frame(colData)[idx, , drop = FALSE])
    a   <- adonis2(d ~ Treatment, data = cd, permutations = 999, by = "terms")
    data.frame(TimePoint = tp, R2 = round(a$R2[1], 3),
               F_value = round(a$F[1], 3), p = a$`Pr(>F)`[1],
               n_permutations_possible = 10)
  }))
  print(within_tab)
  write.csv(within_tab, file.path(out_dir, "PERMANOVA_within_timepoint.csv"),
            row.names = FALSE)

  ## Distance between group centroids at each time point - a descriptive measure
  ## of separation that does not depend on a p-value.
  cent <- do.call(rbind, lapply(levels(colData$TimePoint), function(tp) {
    m <- t(assay(vsd))[colData$TimePoint == tp, , drop = FALSE]
    g <- droplevels(colData$Treatment[colData$TimePoint == tp])
    c1 <- colMeans(m[g == levels(g)[1], , drop = FALSE])
    c2 <- colMeans(m[g == levels(g)[2], , drop = FALSE])
    data.frame(TimePoint = tp,
               centroid_distance = round(sqrt(sum((c1 - c2)^2)), 3))
  }))
  cat("\nEuclidean distance between treated and control centroids:\n")
  print(cent)
  write.csv(cent, file.path(out_dir, "centroid_distance_by_timepoint.csv"),
            row.names = FALSE)
}



## =============================================================================
##  PART B — GO ENRICHMENT
## =============================================================================

## ---- 9. Gene sets and GO mapping -------------------------------------------
res20 <- tables[["20h_fullModel"]]
res44 <- tables[["44h_fullModel"]]
universe <- res20$GeneID                       # all tested genes (background)
cat("\nGenes tested (GO universe):", length(universe), "\n")

sets <- list(
  "20h_all"  = res20$GeneID[res20$significant == 1],
  "20h_up"   = res20$GeneID[res20$significant == 1 & res20$log2FoldChange > 0],
  "20h_down" = res20$GeneID[res20$significant == 1 & res20$log2FoldChange < 0],
  "44h_all"  = res44$GeneID[res44$significant == 1],
  "44h_up"   = res44$GeneID[res44$significant == 1 & res44$log2FoldChange > 0],
  "44h_down" = res44$GeneID[res44$significant == 1 & res44$log2FoldChange < 0])
print(sapply(sets, length))    # expect 434 219 215 196 22 174

go_map <- read_excel(file.path(base_dir, "goTerms.xlsx"))
colnames(go_map) <- c("gene_id", "go_term")
go_map <- go_map[go_map$gene_id %in% universe, ]
cat("Genes with at least one GO term:", length(unique(go_map$gene_id)), "\n")  # expect 4061

valid    <- unique(go_map$go_term)[unique(go_map$go_term) %in% AnnotationDbi::keys(GO.db)]
go_names <- data.frame(go_term = valid, name = unname(AnnotationDbi::Term(GOTERM[valid])),
                       stringsAsFactors = FALSE)
write.csv(go_names, file.path(out_dir, "GO_id_to_name.csv"), row.names = FALSE)


## ---- 10. Enrichment --------------------------------------------------------
## enricher() defaults: hypergeometric test, BH adjustment, terms of 10-500 genes.
all_sig <- list()
for (nm in names(sets)) {
  res <- if (have_cp) {
    ego <- clusterProfiler::enricher(gene      = sets[[nm]],
                                     universe  = universe,
                                     TERM2GENE = go_map[, c("go_term", "gene_id")],
                                     TERM2NAME = go_names,
                                     minGSSize = 10, maxGSSize = 500)
    if (is.null(ego)) data.frame() else ego@result
  } else {
    enrich_hyper(sets[[nm]], universe, go_map[, c("go_term", "gene_id")], go_names)
  }
  sig <- res %>% filter(p.adjust < 0.05) %>% arrange(p.adjust)

  write.csv(res, file.path(out_dir, paste0("GO_all_terms_",    nm, ".csv")), row.names = FALSE)
  write.csv(sig, file.path(out_dir, paste0("GO_significant_", nm, ".csv")), row.names = FALSE)

  # one row per gene per significant term (feeds the "GO enriched genes" tabs)
  if (nrow(sig) > 0) {
    long <- do.call(rbind, lapply(seq_len(nrow(sig)), function(i)
      data.frame(GO_ID = sig$ID[i], GO_term = sig$Description[i],
                 p.adjust = sig$p.adjust[i],
                 gene_id = strsplit(sig$geneID[i], "/")[[1]])))
    write.csv(long, file.path(out_dir, paste0("GO_genes_per_term_", nm, ".csv")), row.names = FALSE)
  }
  cat(nm, ":", length(sets[[nm]]), "genes,", nrow(sig), "significant GO terms\n")
  all_sig[[nm]] <- sig
}


## ---- 11. GO figure (thesis style: 20 h red, 44 h blue) ---------------------
top20 <- head(all_sig[["20h_all"]], n_top)
top44 <- head(all_sig[["44h_all"]], n_top)
plot_df <- rbind(
  if (nrow(top20) > 0) data.frame(term = top20$Description, padj = top20$p.adjust, time = "20 h"),
  if (nrow(top44) > 0) data.frame(term = top44$Description, padj = top44$p.adjust, time = "44 h"))
plot_df$score <- -log10(plot_df$padj)
plot_df$time  <- factor(plot_df$time, levels = c("20 h", "44 h"))
plot_df <- plot_df %>% arrange(desc(time), score)
plot_df$label <- factor(paste(plot_df$term, plot_df$time, sep = "__"),
                        levels = paste(plot_df$term, plot_df$time, sep = "__"))

p <- ggplot(plot_df, aes(x = label, y = score, fill = time)) +
  geom_col(width = 0.75) + coord_flip() +
  scale_x_discrete(labels = function(x) sub("__.*$", "", x), position = "top") +
  scale_fill_manual(values = c("20 h" = col_20h, "44 h" = col_44h)) +
  labs(x = NULL, y = expression(-log[10]~"(adjusted p-value)"), fill = NULL,
       title = "GO term over-representation after surfactin exposure") +
  theme_classic(base_size = 12) + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "GO_enrichment_20h_44h.png"), p, width = 8, height = 6, dpi = 300)
ggsave(file.path(out_dir, "GO_enrichment_20h_44h.pdf"), p, width = 8, height = 6)
print(p)


## ---- 11b. Directional GO figure: gene counts, down left / up right -------
## ONE enrichment test per term (all DEGs of that time point), so every term
## keeps a single adjusted p-value and the terms are the same as in the figure
## above. Bar length = number of genes in the term; the side shows whether
## those genes went up or down. The adjusted p-value is printed on the right.

count_dir <- function(nm, res_tbl, time_label) {
  d <- all_sig[[nm]]
  if (is.null(d) || nrow(d) == 0) return(NULL)
  lfc <- setNames(res_tbl$log2FoldChange, res_tbl$GeneID)
  do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
    g <- strsplit(d$geneID[i], "/")[[1]]
    data.frame(term = d$Description[i], padj = d$p.adjust[i],
               up   = sum(lfc[g] > 0, na.rm = TRUE),
               down = sum(lfc[g] < 0, na.rm = TRUE),
               time = time_label, stringsAsFactors = FALSE)
  }))
}

cnt_df <- rbind(count_dir("20h_all", res20, "20 h"),
                count_dir("44h_all", res44, "44 h"))
cnt_df$net   <- cnt_df$up - cnt_df$down
# 44 h block at the bottom, 20 h block above it; inside each block,
# mostly-down terms at the bottom and mostly-up at the top
cnt_df$grp   <- as.integer(cnt_df$time == "44 h")
cnt_df       <- cnt_df[order(-cnt_df$grp, cnt_df$net), ]
cnt_df$label <- factor(paste(cnt_df$term, cnt_df$time, sep = "__"),
                       levels = paste(cnt_df$term, cnt_df$time, sep = "__"))
mx   <- max(c(cnt_df$up, cnt_df$down))
n_44 <- sum(cnt_df$time == "44 h")        # where to draw the block separator

p_dir <- ggplot(cnt_df, aes(x = label, fill = time)) +
  geom_col(aes(y =  up),   width = 0.70) +
  geom_col(aes(y = -down), width = 0.70) +
  geom_text(aes(y =  up / 2,   label = ifelse(up   > 0, up,   "")),
            colour = "white", fontface = "bold", size = 3.2) +
  geom_text(aes(y = -down / 2, label = ifelse(down > 0, down, "")),
            colour = "white", fontface = "bold", size = 3.2) +
  geom_text(aes(y = mx * 1.25, label = sprintf("%.1e", padj)),
            hjust = 0, size = 3, colour = "grey30") +
  annotate("text", x = nlevels(cnt_df$label) + 0.6, y = mx * 1.25,
           label = "adj. p", hjust = 0, size = 3, fontface = "bold", colour = "grey30") +
  geom_hline(yintercept = 0, colour = "grey20", linewidth = 0.6) +
  geom_vline(xintercept = n_44 + 0.5, colour = "grey80", linewidth = 0.4) +
  coord_flip(clip = "off") +
  scale_y_continuous(limits = c(-mx * 1.12, mx * 1.95), labels = function(v) abs(v)) +
  scale_x_discrete(labels = function(x) sub("__.*$", "", x)) +
  scale_fill_manual(values = c("20 h" = col_20h, "44 h" = col_44h)) +
  labs(x = NULL, fill = NULL,
       y = "\u2190 down-regulated          number of genes          up-regulated \u2192",
       title = "GO terms over-represented among surfactin-responsive genes") +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 10),
        plot.margin = margin(12, 12, 12, 12))

ggsave(file.path(out_dir, "GO_enrichment_directional.png"), p_dir, width = 10.5, height = 5, dpi = 300)
ggsave(file.path(out_dir, "GO_enrichment_directional.pdf"), p_dir, width = 10.5, height = 5)
print(p_dir)
write.csv(cnt_df[, c("term", "time", "up", "down", "padj")],
          file.path(out_dir, "GO_directional_figure_data.csv"), row.names = FALSE)


## =============================================================================
##  PART C — ARE GROWTH-RELATED GENES OVER-REPRESENTED AMONG THE DEGs?
##  (replaces the keyword-based "~10%, 46/454" calculation)
## =============================================================================

## ---- 12. Define growth-related genes by GO, with all child terms -----------
growth_roots <- c("GO:0006412",   # translation
                  "GO:0006260",   # DNA replication
                  "GO:0051301")   # cell division

offspring_of <- function(r) {
  ont  <- AnnotationDbi::Ontology(GOTERM[[r]])
  offs <- switch(ont, BP = GOBPOFFSPRING[[r]], MF = GOMFOFFSPRING[[r]], CC = GOCCOFFSPRING[[r]])
  c(r, offs)
}
growth_terms <- unique(unlist(lapply(growth_roots, offspring_of)))
cat("\nGO terms in the growth definition (roots + descendants):", length(growth_terms), "\n")

growth_genes <- unique(go_map$gene_id[go_map$go_term %in% growth_terms])

## The background is the SAME annotated set the GO enrichment uses, not all
## tested genes. A gene can only be called growth-related if it carries a GO
## annotation, so scoring it against genes that have none would inflate the
## apparent depletion. Both the numerator and the denominator are therefore
## restricted to annotated genes, which keeps this test consistent with the
## enrichment in sections 9-11.
annotated <- unique(go_map$gene_id)
cat("Growth-related genes:", length(growth_genes), "of", length(annotated),
    "annotated genes (", length(universe), "tested in total )\n")

## ---- 13. Fisher's exact test, per gene list --------------------------------
growth_test <- function(deg) {
  deg <- intersect(deg, annotated)          # annotated DEGs only
  a <- sum(deg %in% growth_genes)           # DEG and growth-related
  b <- length(deg) - a                      # DEG, not growth-related
  c <- length(growth_genes) - a             # growth-related, not DEG
  d <- length(annotated) - length(deg) - c
  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2))
  data.frame(n_annotated_DEGs = length(deg), growth = a,
             pct = round(100 * a / length(deg), 2),
             odds_ratio = round(unname(ft$estimate), 3),
             p_value = signif(ft$p.value, 3))
}
growth_tab <- do.call(rbind, lapply(
  list("20h"         = deg_sets[["20h_fullModel"]],
       "44h"         = deg_sets[["44h_fullModel"]],
       "interaction" = deg_sets[["interaction_fullModel"]]), growth_test))
growth_tab$background_pct <- round(100 * length(growth_genes) / length(annotated), 2)

cat("\n===== growth-related genes among the DEGs =====\n")
print(growth_tab)
write.csv(growth_tab, file.path(out_dir, "growth_related_test.csv"))
write.csv(data.frame(gene_id = intersect(deg_sets[["20h_fullModel"]], growth_genes)),
          file.path(out_dir, "growth_related_genes_in_20h_DEGs.csv"), row.names = FALSE)


## ---- 14. Software versions (for the Methods) -------------------------------
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\nDone. Everything is in:", out_dir, "\n")


## =============================================================================
##  IF A PACKAGE FAILS TO LOAD ON WINDOWS
##  "unable to load shared object ... An Application Control policy has blocked
##  this file" is Windows Smart App Control (or an organisation policy) refusing
##  unsigned DLLs. Most Bioconductor packages ship unsigned DLLs, so this will
##  recur for several packages, not just the first one.
##    - Check: Windows Security > App & browser control > Smart App Control.
##    - If it is On and the computer is yours, switching it Off and reinstalling
##      the packages fixes it. On many Windows builds it cannot be switched back
##      on without reinstalling Windows, so treat it as a one-way choice.
##    - If the computer is managed by the university, IT must allow the R
##      library folder (C:/Users/<user>/AppData/Local/R/win-library).
## =============================================================================
```
