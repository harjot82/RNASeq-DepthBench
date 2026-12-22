# RNASeq-DepthBench

**Reproducible FASTQ-to-counts RNA sequencing and depth sensitivity benchmark**

Independent research portfolio | Harjot Kaur

## Research question

How sensitive are RNA sequencing gene detection, normalized expression and differential expression to quality filtering and reduced post-alignment read depth?

## Public data

Zenodo DOI 10.5281/zenodo.1311269, Syme, RNA-Seq-data: six single-end E. coli FASTQ files (three Lb and three aMG samples) reduced by the depositor to 1% of the original reads, plus the matched K12 FASTA and GTF. Total download approximately 446 MB. The Galaxy Australia training documentation identifies sample groups, stranded sequencing and transcript-level GTF features. All eight downloaded files must match the depositor's published MD5 checksums. Dataset-specific unrestricted redistribution licensing was not confirmed; source files are downloaded, not redistributed. Original project code is MIT. Cite the data and training documentation.

- https://zenodo.org/records/1311269
- https://galaxy-au-training.github.io/tutorials/modules/dge/

No private data or code. This is analysis of existing public sequencing data, not an experimental microbiology protocol.

## Workflow

1. Verify file hashes; validate transcript/gene_id features and contig identifiers in supplied annotation.
2. Run fastp for single-end read QC and filtering; compare pre/post Q20, Q30, GC, read and base counts.
3. Align raw and filtered reads separately to the supplied bacterial genome with Bowtie2 very-sensitive mode; sort with samtools, validate BAMs, remove unmapped, secondary, supplementary and MAPQ <10 records. This MAPQ filter is a heuristic, not proof of unique alignment. Record input/mapped/high-MAPQ counts.
4. Evaluate featureCounts strand settings 0, 1, 2 on filtered BAMs. Choose forward/reverse only if at least 80% of strand-specific assignments agree in every sample, otherwise unstranded. Use the same selected mode for all comparisons. Count transcript features grouped by gene_id, as documented by the source tutorial; no multimapping or multi-gene assignment enabled.
5. Subsample filtered high-MAPQ BAMs at 25% and 50%, three seeds per sample. Same seed within sample yields nested fractions. These are not independent biological replicates or simulations of new sequencing; downsampling after alignment measures conditional depth sensitivity, not read-level alignment errors at lower coverage. Compare gene detection, full-count ≥10 gene recovery, Spearman log-CPM and depth-normalized expression MAE.
6. Fit edgeR quasi-likelihood differential expression on six true samples per scenario. Establish a common gene universe with full-data filterByExpr; independently calculate TMM normalization, dispersion and model fit for each scenario. For all-zero genes in subsets, assign p=1, logFC missing; apply BH over the common universe. Compare discovery counts, Jaccard, full-discovery recovery and logFC Spearman. The full curated-depth fit is a technical reference, not biological ground truth; no true false-positive/false-negative interpretation. The depth subsets share reads and do not constitute independent experiments.

## Run

Standard Google Colab CPU. First cell installs fastp, Bowtie2, samtools, Subread/featureCounts, R and edgeR from Ubuntu packages plus Python dependencies. Then Run all. Approximately 446 MB download and several temporary BAMs; cached inputs are checksum-verified on subsequent runs. Full analysis can take several minutes or longer depending on download, disk and CPU. The final cell downloads one compact output archive. The raw FASTQ, reference, BAM and index files remain temporary/local and are not included in the output ZIP.

## Outputs

Read QC, alignment audit, strand diagnostics, depth audits, count assignments, gene count tables, edgeR results, depth metrics, DE stability, commands log, software versions and input hashes. Six figures for QC, mapping, detection, depth correlation, DE stability and volcano. The archived files are actual Colab-generated outputs; the standalone notebook regenerates them.

## Executed results

All eight input checksums and six sample pipelines completed. The input reference contained 4,257 annotated genes. Read filtering retained 1,580,559 of 1,614,827 source reads (97.88%). Mean per-run Q30 base fraction increased from 91.45% to 92.67%; mean per-run MAPQ ≥10 mapped fraction increased from 83.98% to 86.00%. The strand diagnostic selected forward counting (mode 1) for all conditions.

| Available alignment fraction | Mean detected genes per sample | Recovery of full-count ≥10 genes | Mean Spearman log-CPM | Mean log2CPM MAE | DE discoveries | Recovery of full DE discoveries | Mean DE logFC Spearman |
|---|---:|---:|---:|---:|---:|---:|---:|
| 100% (reference) | 3,065.8 | 100% | 1.000 (self) | 0 (self) | 121 | 100% | 1.000 (self) |
| 50% | 2,726.3 | 99.99% | 0.971 | 0.214 | 85.0 | 65.0% | 0.884 |
| 25% | 2,344.5 | 99.19% | 0.932 | 0.415 | 60.3 | 45.2% | 0.747 |

Reduced-depth summaries average three seeded subsets per sample (18 sample-depth observations at each fraction); DE metrics average three separate six-sample edgeR analyses at each reduced depth. DE discovery counts ranged from 75 to 96 at 50%, and 58 to 64 at 25%; the common full-data DE filter retained 1,540 genes. The raw vs filtered gene-expression rank correlation averaged 0.999 on the full-count ≥10 subset.

High expression correlation and high recovery of moderately expressed genes did not guarantee stable differential expression discoveries. Discovery retention and fold-change agreement decreased at lower read depth. This is a technical sensitivity comparison conditional on the already-subsampled source dataset, not an estimate of sensitivity against biological truth. Discovery overlap is not a measure of clinical or biological false discovery rate.

![Read quality before and after filtering](figures/quality.png)

![Depth-dependent expression correlation](figures/depth_correlation.png)

![Differential expression discovery stability](figures/DE_stability.png)

Additional figures and tables are in [figures](figures/) and [results](results/).

## Output audit

Run `python verify_outputs.py` after installing requirements. The included [verification report](verification_report.json) confirms 27 original export hashes; 4,257 gene rows across 48 count libraries; 42 depth/raw comparisons; and recomputed BH values and discovery overlap metrics for seven DE scenarios on 1,540 genes. The audit recalculates exported results, not the original FASTQ-to-BAM processing or edgeR model fits. Original tool versions and R session information are included in results. The source notebook has no saved cell outputs; actual archived results are separate.

## Limitations

The source data are already a 1% subsample, so "full" means full available curated subset, not original sequencing depth. Raw and filtered comparisons combine filtering and trimming effects; Bowtie2 is appropriate for this bacterial reference but is not a general splice-aware eukaryotic RNA-seq workflow. Counts use a particular reference, annotation, strand heuristic and MAPQ threshold. Three seeds quantify technical downsampling variability only. Six biological samples provide limited inference, and DE discoveries depend on filtering, normalization and model assumptions. No external validation or new biological claim is made.

## References

- Chen et al., fastp. DOI 10.1093/bioinformatics/bty560.
- Langmead and Salzberg, Bowtie 2. DOI 10.1038/nmeth.1923.
- Liao et al., featureCounts. DOI 10.1093/bioinformatics/btt656.
- Robinson et al., edgeR. DOI 10.1093/bioinformatics/btp616.
- samtools: https://www.htslib.org/

Original code MIT.
