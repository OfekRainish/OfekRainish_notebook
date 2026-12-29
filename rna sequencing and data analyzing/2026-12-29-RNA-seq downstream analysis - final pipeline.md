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

`RNAseq_pipeline_full.R`, about 800 lines in 20 sections. It sets its own working directory, creates a dated output folder (`results_YYYYMMDD`) and writes 31 files.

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
