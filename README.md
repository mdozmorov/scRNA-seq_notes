# scRNA-seq data analysis tools and papers

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![PR's Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg?style=flat)](http://makeapullrequest.com)

Single-cell RNA-seq related tools and genomics data analysis resources. Tools are sorted by publication date, reviews and most recent publications on top. Unpublished tools are listed at the end of each section. Please [contribute and get in touch](CONTRIBUTING.md)! See [MDmisc notes](https://github.com/mdozmorov/MDmisc_notes) for other programming and genomics-related notes. See [scATAC-seq_notes](https://github.com/mdozmorov/scATAC-seq_notes) for scATAC-seq related resources.

# Table of contents

<!-- START doctoc generated TOC please keep comment here to allow auto update -->

<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->

- [Awesome](#awesome)
- [Courses](#courses)
  - [Tutorials](#tutorials)
- [Preprocessing pipelines](#preprocessing-pipelines)
  - [Format conversion](#format-conversion)
  - [Visualization pipelines](#visualization-pipelines)
- [Quality control](#quality-control)
  - [Ambient, Doublet, multiplet detection](#ambient-doublet-multiplet-detection)
- [Normalization](#normalization)
- [Integration, Batch correction](#integration-batch-correction)
- [Imputation](#imputation)
- [Dimensionality reduction](#dimensionality-reduction)
- [Clustering](#clustering)
  - [Time, trajectory inference](#time-trajectory-inference)
  - [Networks](#networks)
  - [RNA velocity](#rna-velocity)
- [Differential expression](#differential-expression)
  - [Differential abundance](#differential-abundance)
- [Downstream analysis](#downstream-analysis)
  - [CNV](#cnv)
  - [SNV](#snv)
  - [Splicing](#splicing)
  - [Isoforms, Transposable elements](#isoforms-transposable-elements)
- [Annotation, subpopulation identification](#annotation-subpopulation-identification)
  - [Cell annotation](#cell-annotation)
    - [Immune markers](#immune-markers)
    - [Brain markers](#brain-markers)
    - [Signatures](#signatures)
- [Phylogenetic inference](#phylogenetic-inference)
- [Immuno-analysis](#immuno-analysis)
- [Cell-cell interactions](#cell-cell-interactions)
- [Simulation](#simulation)
  - [Power](#power)
  - [Benchmarking](#benchmarking)
- [Deep learning](#deep-learning)
- [Spatial transcriptomics](#spatial-transcriptomics)
- [Technology](#technology)
  - [10X Genomics](#10x-genomics)
    - [10X QC](#10x-qc)
- [Data](#data)
  - [Human](#human)
    - [Cancer](#cancer)
  - [Mouse](#mouse)
  - [Brain](#brain)
- [Links](#links)
  - [Papers](#papers)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Awesome

- Overview of various steps and tools for data analysis of single cell transcriptomics (scRNA-seq), chromatin accessibility (scATAC-seq), surface protein (CITE-seq), antigen immune receptor repertoire (AIRR, TCR and BCR profiling), and spatial transcriptomics. QC, doublet removal ([scDblFinder](https://bioconductor.org/packages/scDblFinder/)), normalization ([Scran](https://bioconductor.org/packages/scran/)), batch removal ([Harmony](https://portals.broadinstitute.org/harmony/articles/quickstart.html) and others), cell cycle removal ([Tricycle](https://bioconductor.org/packages/tricycle/)), cell annotation, trajectory analysis ([dynguidelines](https://zouter.shinyapps.io/server/)), differential expression, gene set enrichment analysis, cell-cell communication. Data integration methods. [Glossary](https://www.nature.com/articles/s41576-023-00586-w#glossary). Extended version in the [Single-cell best practices](https://www.sc-best-practices.org/preamble.html) book. <details>
    <summary>Paper</summary>
    Heumos, Lukas, Anna C. Schaar, Christopher Lance, Anastasia Litinetskaya, Felix Drost, Luke Zappia, Malte D. Lücken, et al. “Best Practices for Single-Cell Analysis across Modalities.” Nature Reviews Genetics, March 31, 2023. https://doi.org/10.1038/s41576-023-00586-w.
</details>

- [www.scrna-tools.org](https://www.scrna-tools.org/) - The scRNA-tools database <details>
    <summary>Paper</summary>
    Zappia, Luke, and Fabian J. Theis. “Over 1000 Tools Reveal Trends in the Single-Cell RNA-Seq Analysis Landscape.” Genome Biology 22, no. 1 (2021): 301. https://doi.org/10.1186/s13059-021-02519-4.

    Zappia, Luke, Belinda Phipson, and Alicia Oshlack. “Exploring the Single-Cell RNA-Seq Analysis Landscape with the scRNA-tools Database.” PLOS Computational Biology 14, no. 6 (2018): e1006245. https://doi.org/10.1371/journal.pcbi.1006245.
</details>

- Review of single-cell omics status, tools, and challenges. scRNA-seq-specific: sparsity/imputation, differential expression, cell mapping, trajectory inference, spatial transcriptomics analysis. scDNA-seq-specific: quality and scalability, errors and missing data. Phylogenomics-specific: scalability to many cells, integrative analysis, inference of tumor heterogeneity. Overall challenges: integration of single-cell data across all variables, validation and benchmarking. <details>
    <summary>Paper</summary>
    Lähnemann, David, Johannes Köster, Ewa Szczurek, et al. “Eleven Grand Challenges in Single-Cell Data Science.” Genome Biology 21, no. 1 (2020): 31. https://doi.org/10.1186/s13059-020-1926-6.
</details>

- [R_packages_for_scRNA-seq.pdf](R_packages_for_scRNA-seq.pdf) - Bioconductor software packages for single-cell analysis. <details>
    <summary>Paper</summary>
    Amezquita, Robert A., Aaron T. L. Lun, Etienne Becht, et al. “Orchestrating Single-Cell Analysis with Bioconductor.” Nature Methods 17, no. 2 (2020): 137–45. https://doi.org/10.1038/s41592-019-0654-x.
</details>

- [Community-curated list of software packages and data resources for single-cell, including RNA-seq, ATAC-seq, etc.](https://github.com/seandavi/awesome-single-cell) by Sean Davis

- [Notes on scATAC-seq analysis](https://github.com/crazyhottommy/scATACseq-analysis-notes) by Ming Tang

- [Dave Tang's blog, single cell posts](https://davetang.org/muse/category/single-cell-2/)

- [awesome-10x-genomics](https://github.com/johandahlberg/awesome-10x-genomics) - List of tools and resources related to the 10x Genomics GEMCode/Chromium system

- [awesome-deep-learning-single-cell-papers](https://github.com/OmicsML/awesome-deep-learning-single-cell-papers) - categorized list of latest scRNA-seq papers using deep learning

- [awesome-vdj](https://github.com/slowkow/awesome-vdj) - Tools and databases for analyzing HLA and VDJ genes, by [slowkow](https://github.com/slowkow)

- [SingleCell Omics](https://docs.google.com/spreadsheets/d/1IPe2ozb1Mny8sLvJaSE57RJr3oruiBoSudAVhSH-O8M/edit#gid=11468010) - A Google Doc with a structured collection of scRNA-seq methods, software, and many other scRNA-seq information, by @albertvilella

## Courses

- [scNotebooks](https://github.com/integrativebioinformatics/scNotebooks) - Jupyter and Google Colab notebooks to practically teach single‑cell and spatial transcriptomics. 13 modules, includes cell-cell communication, scATAC-seq, other advanced topics. English, Spanish, Portuguese. <details>
    <summary>Paper</summary>
    Rojas-Hidalgo, Adolfo, Raúl Arias-Carrasco, Joyce Karoline Silva, et al. “The Single Cell Notebooks for Inclusive and Accessible Training in Single-Cell and Spatial Omics.” Nature Genetics, ahead of print, May 5, 2026. https://doi.org/10.1038/s41588-026-02584-0.
</details>

- Review of single-cell transcriptomics technologies and analysis steps and software. Sample preparation, scRNA-seq preprocessing, QC, normalization, batch correction, dimensionality reduction. Downstream analysis on cell level (clustering, trajectory inference), gene level (differential expression, functional enrichment, network analysis). Table 1 - preprocessing pipelines and tools, brief description. Table 2 - clustering algorithms. <details>
    <summary>Paper</summary>
    Nayak, Richa, and Yasha Hasija. “A Hitchhiker’s Guide to Single-Cell Transcriptomics and Data Analysis Pipelines.” Genomics 113, no. 2 (March 2021): 606–19. https://doi.org/10.1016/j.ygeno.2021.01.007.
</details>

- [Analysis of single cell RNA-seq data, www.singlecellcourse.org](https://scrnaseq-course.cog.sanger.ac.uk/website/index.html) - step-by-step scRNA-seq analysis course. R-based, with code examples, explanations, exercises. From alignment (STAR) and QC (FASTQC) to introduction to R, SingleCellExperiment class, `scater` object, data exploration (reads, UMI), filtering, normalization (`scran`), batch effect removal (`RUV`, `ComBat`, `mnnCorrect`, GLM, `Harmony`), clustering and marker gene identification (`SINCERA`, `SC3`, tSNE, `Seurat`), feature selection (`M3Drop::M3DropConvertData`, `BrenneckeGetVariableGenes`), pseudotime analysis (`TSCAN`, `Monocle`, diffusion maps, `SLICER`, `Ouija`, `destiny`), imputation (`scImpute`, `DrImpute`, `MAGIC`), differential expression (Kolmogorov-Smirnov, Wilcoxon, `edgeR`, `Monocle`, `MAST`), data integration (`scmap`, cell-to-cell mapping, `Metaneighbour`, `mnnCorrect`, `Seurat`'s canonical correlation analysis). Search for scRNA-seq data ([scfind](https://github.com/hemberg-lab/scfind) R package), as well as [Hemberg group’s public datasets](https://hemberg-lab.github.io/scRNA.seq.datasets/). [Seurat chapter](https://scrnaseq-course.cog.sanger.ac.uk/website/seurat-chapter.html). ["Ideal" scRNA-seq pipeline](https://scrnaseq-course.cog.sanger.ac.uk/website/ideal-scrnaseq-pipeline-as-of-oct-2017.html). [Video lectures](https://www.youtube.com/watch?list=PLEyKDyF1qdOYAhwU71qlrOXYsYHtyIu8n&v=56n77bpjiKo). <details>
    <summary>Paper</summary>
    Andrews, Tallulah S., Vladimir Yu Kiselev, Davis McCarthy, and Martin Hemberg. “Tutorial: Guidelines for the Computational Analysis of Single-Cell RNA Sequencing Data.” Nature Protocols 16, no. 1 (2021): 1–9. https://doi.org/10.1038/s41596-020-00409-w.
</details>

- [Orchestrating Single-Cell Analysis with Bioconductor](http://bioconductor.org/books/release/OSCA/) - scRNA-seq analysis overview within the Bioconductor ecosystem, bookdown. SingleCellExperiment, scran and [scater](#scater) examples. Table S1 - summary of packages for data input, infrastructure, QC, integration, dimensionality reduction, clustering, pseudotime, differential expression, functional enrichment, simulation, benchmarking data, and data packages. Types of feature selection. Associated GitHub repos: [OrchestratingSingleCellAnalysis](https://github.com/Bioconductor/OrchestratingSingleCellAnalysis) [OSCABase](https://github.com/Bioconductor/OSCABase), [OrchestratingSingleCellAnalysis](https://github.com/seandavi/OrchestratingSingleCellAnalysis). [simpleSingleCell](https://bioconductor.org/packages/simpleSingleCell/) R package, a step-by-step workflow for low-level analysis of single-cell RNA-seq data with Bioconductor, by Aaron Lun et al., [rendered version](http://bioinformatics.age.mpg.de/presentations-tutorials/presentations/modules/single-cell//bioconductor_tutorial.html). <details>
    <summary>Paper</summary>
    Amezquita, Robert A., Aaron T. L. Lun, Etienne Becht, et al. “Orchestrating Single-Cell Analysis with Bioconductor.” Nature Methods 17, no. 2 (2020): 137–45. https://doi.org/10.1038/s41592-019-0654-x.
</details>

- Review of scRNA-seq technologies and computational analysis. Single-cell isolation techniques (micromanipulation, FACS, microfluidics, microdroplets), library preparation methods. Only 10-20% of transcripts get reverse-transcribed. UMIs, RPKM/FPKM, TPM, TMM, DESeq normalization, batch and cell cycle effects, dimensionality reduction, cell type identification, clustering, network inference, trajectory inference. Figures for teaching. <details>
    <summary>Paper</summary>
    Hwang, Byungjin, Ji Hyun Lee, and Duhee Bang. “Single-Cell RNA Sequencing Technologies and Bioinformatics Pipelines.” Experimental & Molecular Medicine 50, no. 8 (2018): 1–14. https://doi.org/10.1038/s12276-018-0071-8.
</details>

- Concise review of computational analysis of scRNA-seq data, emphasis on recent developments. Steps of a generic pipeline: molecule counting (UMIs, spike-ins, [dropEst](#dropest), [Census](#census)), cell quality control, normalization (scran, [SCnorm](#scnorm)), building similarity matrix (feature selection, imputation with [MAGIC](#magic) and [SIMLR](#simlr), zero-inflated models), clustering (including rare cell types, RaceID, GiniClust), ordering cells (pseudotime, diffusion maps, branch points). Challenges: technical variability, sparsity, scalability. <details>
    <summary>Paper</summary>
    Camara, Pablo G. “Methods and Challenges in the Analysis of Single-Cell RNA-Sequencing Data.” Current Opinion in Systems Biology 7 (2018): 47–53. https://doi.org/10.1016/j.coisb.2017.12.007.
</details>

- Review of biological questions, analyses, and tools for scRNA-seq analysis. Introduction into technologies. Clustering, pseudotime inference, branching inference, gene-level analysis (batch removal, highly variable genes, differential expression). <details>
    <summary>Paper</summary>
    Rostom, Raghd, Valentine Svensson, Sarah A. Teichmann, and Gozde Kar. “Computational Approaches for Interpreting scRNA-Seq Data.” FEBS Letters 591, no. 15 (2017): 2213–25. https://doi.org/10.1002/1873-3468.12684.
</details>

- [Bioconductor workflow](https://github.com/fperraudeau/singlecellworkflow) for scRNA-seq post-processing analysis in R, using SummarizedExperiment object. Four main tasks: (1) dimensionality reduction accounting for zero inflation and overdispersion and adjusting for gene- and cell-level covariates ([ZINB-WaVE](#zinb-wave)); (2) cell clustering using resampling-based sequential ensemble clustering ([clusterExperiment](#clusterexperiment)); (3) inference of cell lineages and pseudotimes (slingshot); (4) differential expression analysis along lineages (generalized additive model). scone for QC. <details>
    <summary>Paper</summary>
    Perraudeau, Fanny, Davide Risso, Kelly Street, Elizabeth Purdom, and Sandrine Dudoit. “Bioconductor Workflow for Single-Cell RNA Sequencing: Normalization, Dimensionality Reduction, Clustering, and Lineage Inference.” F1000Research 6 (2017): 1158. https://doi.org/10.12688/f1000research.12122.1.
</details>

- Review of computational methods for design and analysis of scRNA-seq experiments, their advantages and disadvantages. Experimental design, quality control, expression estimation, normalization (with and without spike-ins/UMIs), nuisance variation adjustment, identification of highly variable genes, sub-population identification, differential expression/distribution ([MAST](#mast), [SCDE](#scde), [scDD](#scdd)), pseudotemporal ordering, network inference. Table 1 - categorized tools with descriptions and requirements. Open challenges: abundance of zeros, increased variability, complex expression distributions, definition of distance between cells. <details>
    <summary>Paper</summary>
    Bacher, Rhonda, and Christina Kendziorski. “Design and Computational Analysis of Single-Cell RNA-Sequencing Experiments.” Genome Biology 17, no. 1 (2016): 63. https://doi.org/10.1186/s13059-016-0927-y.
</details>

- Review of scRNA-seq bioinformatics tools and computational challenges. Workflow: quality control, alignment, quantification, gene filtering, confounder removal, normalization, DE, subpopulation detection (dimensionality reduction, clustering, graph-based methods), microevolution (pseudotime ordering). Each section describes individual tools. Table 1 - tools by category with links; Table 2 - datasets used to test subpopulation and module detection methods, with accession numbers. <details>
    <summary>Paper</summary>
    Poirion, Olivier B., Xun Zhu, Travers Ching, and Lana Garmire. “Single-Cell Transcriptomics Bioinformatics and Computational Challenges.” Frontiers in Genetics 7 (2016): 163. https://doi.org/10.3389/fgene.2016.00163.
</details>

- [Single-cell best practices](https://www.sc-best-practices.org/) - scRNA-seq analysis with Python/scanpy. From preprocessing to trajectory inference, network analysis, immune receptor profiling, and more. [GitHub](https://github.com/theislab/single-cell-best-practices) with Jupyter notebooks/code.

- [ANALYSIS OF SINGLE CELL RNA-SEQ DATA](https://broadinstitute.github.io/2019_scWorkshop/index.html) course by Orr Ashenberg, Dana Silverbush, Kirk Gosik

### Tutorials

- [Single-cell RNA-seq data analysis workshop](https://github.com/hbctraining/scRNA-seq_online) by the Harvard Chan Bioinformatics Core. [Lessons](https://github.com/hbctraining/scRNA-seq_online/tree/master/lessons) - hands-on Introduction to single-cell RNA-seq analysis using [Seurat](#seurat)/RStudio, starting from count matrices.

- [Rockefeller University scRNAseq tutorial](https://rockefelleruniversity.github.io/scRNA-seq/)

- [ASAP: Full pipeline on a project imported from the Human Cell Atlas](https://asap.epfl.ch/home/tutorial?t=full_pipeline)

- [Introduction to single-cell RNA-seq technologies](https://figshare.com/articles/Introduction_to_single-cell_RNA-seq_technologies/7704659/1), presentation by Lior Pachter. Key figures, references, statistics. [Slides](https://figshare.com/articles/Introduction_to_single-cell_RNA-seq_technologies/7704659/1), and [notes](https://liorpachter.wordpress.com/2019/02/19/introduction-to-single-cell-rna-seq-technologies/)

- [Machine learning for single cell analysis workshop](https://www.krishnaswamylab.org/workshop). Presentations (Google Slides) and Jupyter notebooks run on Google Colab

- [Pbmc dataset Roche analysis](https://almutlue.github.io/batch_dataset/pbmc_roche.html#)

- [Preprocessing and normalization of single-cell RNA-seq droplet data](https://kkorthauer.org/fungeno2019/singlecell/vignettes/1.2-preprocess-droplet.html)

## Preprocessing pipelines

- Assessment of 9 preprocessing pipelines (Cell Ranger, Optimus, salmon [alevin](#alevin), [kallisto bustools](#kallistobus), dropSeqPipe, [scPipe](#scpipe), [zUMIs](#zumis), celseq2 and [scruff](#scruff)) on 10X and CEL-Seq2 datasets ([scmixology](https://github.com/LuyiTian/sc_mixology) and others, 9 datasets total). All pipelines coupled with performant post-processing (normalization, filtering, etc.) produce comparable data quality in terms of clustering/agreement with known cell types. Low-expressed genes are discordant. Details and specific results of each pipeline. [GitHub with pre-/postprocessing scripts](https://github.com/YOU-k/preprocess) <details>
    <summary>Paper</summary>
    You, Yue, Luyi Tian, Shian Su, et al. “Benchmarking UMI-Based Single-Cell RNA-Seq Preprocessing Workflows.” Genome Biology 22, no. 1 (2021): 339. https://doi.org/10.1186/s13059-021-02552-3.
</details>

- [Single cell current best practices tutorial, GitHub](https://github.com/theislab/single-cell-tutorial). QC (count depth, number of genes, % mitochondrial), normalization (global, downsampling, nonlinear), data correction (batch, denoising, imputation), feature selection, dimensionality reduction (PCA, diffusion maps, tSNE, [UMAP](#umap)), visualization, clustering (k-means, graph/community detection), annotation, trajectory inference ([PAGA](#paga), [Monocle](#monocle)), differential analysis (DESeq2, EdgeR, [MAST](#mast)), gene regulatory networks. Description of the bigger picture at each step, latest tools, their brief description, references. R-based [Scater](#scater) as the full pipeline for QC and preprocessing, [Seurat](#seurat) for downstream analysis, [scanpy](#scanpy) Python pipeline. Links and refs to other tutorials. <details>
    <summary>Paper</summary>
    Luecken, Malte D., and Fabian J. Theis. “Current Best Practices in Single-Cell RNA-Seq Analysis: A Tutorial.” Molecular Systems Biology 15, no. 6 (2019): e8746. https://doi.org/10.15252/msb.20188746.
</details>

- <a name="rems">[REMS](https://snumrc.snu.ac.kr/gmi/en/community/gallery?md=v&bbsidx=121)</a> pipeline (Realignment- and Expression-based Multispecies deconvolution for Single cell) - expression-based species deconvolution of multi-species scRNA-seq data. The effect of misalignment errors and exonic multi-mapping events using the combined reference. Misalignment is about 0.4-1.4%. 30-65% of reads of HNRNPA3 were lost in human cells, and nearly all reads (99.8%) of Erf1 were lost in mouse cells. Genes related to RNA binding and human leukocyte antigen genes had high rates of misalignment errors. Mouse ambient RNA may be introduced to human droplets and misaligned. Partial cross-species doublets are harder to detect. <details>
    <summary>Paper</summary>
    Choi, Jaeyong, Woochan Lee, Jung-Ki Yoon, et al. “Expression-Based Species Deconvolution and Realignment Removes Misalignment Error in Multispecies Single-Cell Data.” BMC Bioinformatics 23, no. 1 (2022): 157. https://doi.org/10.1186/s12859-022-04676-0.
</details>

- <a name="kallistobus">[kallistobus](https://www.kallistobus.tools/)</a> - fast pipeline for scRNA-seq processing. New BUS (Barcode, UMI, Set) format for storing and manipulating pseudoalignment results. Includes RNA velocity analysis. Python-based <details>
    <summary>Paper</summary>
    Melsted, Páll, A. Sina Booeshaghi, Lauren Liu, et al. “Modular, Efficient and Constant-Memory Single-Cell RNA-Seq Preprocessing.” Nature Biotechnology 39, no. 7 (2021): 813–18. https://doi.org/10.1038/s41587-021-00870-2.
</details>

- <a name="tar-scrna-seq">[TAR-scRNA-seq](https://github.com/fw262/TAR-scRNA-seq)</a> - snakemake pipeline for transcript annotation/prediction from scRNA-seq data of poorly annotated genomes. Transcriptionally Active Regions (TARs) detected using groHMM, a hidden Markov model to divide the genome into two states (transcribed and untranscribed, 50bp window). Unannotated TARs (uTARs) preserve cell-type-dependent clusters. Annotated using homology (BLASTn). Spatial transcriptomics confirms coexpression. Analysis of human, mouse, chicken, mole rat, lemur and sea urchin genomes (10X Genomics data). [Summary of data availability](https://www.nature.com/articles/s41467-021-22496-3#data-availability). <details>
    <summary>Paper</summary>
    Wang, Michael F. Z., Madhav Mantri, Shao-Pei Chou, Gaetano J. Scuderi, David W. McKellar, Jonathan T. Butcher, Charles G. Danko, and Iwijn De Vlaminck. “Uncovering Transcriptional Dark Matter via Gene Annotation Independent Single-Cell RNA Sequencing Analysis.” Nature Communications 12, no. 1 (December 2021): 2158. https://doi.org/10.1038/s41467-021-22496-3.
</details>

- <a name="alevin">[Alevin](https://github.com/COMBINE-lab/salmon)</a> - end-to-end droplet-based scRNA-seq (10X Genomics) processing pipeline performing cell barcode detection (two-step whitelisting procedure), read mapping, UMI deduplication (parsimonious UMI graphs, PUGs), resolving multimapped reads (EM method to resolve UMI collisions), gene count estimation. Intelligently handles UMI deduplication and multimapped reads, resulting in more accurate gene abundance estimation. Input - sample-demultiplexed FASTQ, output - gene-level UMI counts. Compared against the Cell Ranger, [dropEst](#dropest), STAR and featureCount-based pipelines, UMI-tools, alevin is more accurate and quantifies a greater proportion of sequenced data, especially on combined genomes. Approx. 21X faster than Cell Ranger, low memory requirements, 10-12 threads optimal. C++ implementation, part of [Salmon](https://github.com/COMBINE-lab/salmon). [Alevin documentation](https://salmon.readthedocs.io/en/latest/alevin.html), [Tutorials](https://combine-lab.github.io/alevin-tutorial/#blog) that include visualization options. <details>
    <summary>Paper</summary>
    Srivastava, Avi, Laraib Malik, Tom Smith, Ian Sudbery, and Rob Patro. “Alevin Efficiently Estimates Accurate Gene Abundances from dscRNA-Seq Data.” Genome Biology 20, no. 1 (2019): 65. https://doi.org/10.1186/s13059-019-1670-y.
</details>

- <a name="scruff">[scruff](https://bioconductor.org/packages/scruff/)</a> - R package for preprocessing, alignment, QC, visualization of CEL-seq, CEL-seq2, SORT-seq data (scRNA-seq with UMIs), supports 10X Genomics BAM files. SingleCellExperiment object, Rsubread for alignment, demultiplexing, UMI counting functions. [GitHub](https://github.com/campbio/scruff). <details>
    <summary>Paper</summary>
    Wang, Zhe, Junming Hu, W. Evan Johnson, and Joshua D. Campbell. “scruff: An R/Bioconductor Package for Preprocessing Single-Cell RNA-Sequencing Data.” BMC Bioinformatics 20, no. 1 (2019): 222. https://doi.org/10.1186/s12859-019-2797-2.
</details>

- <a name="dropest">[dropEst](https://github.com/hms-dbmi/dropEst)</a> - pipeline for pre-processing, mapping, QCing, filtering, and quantifying droplet-based scRNA-seq datasets. Input - FASTQ or BAM, output - an R-readable molecular count matrix. Written in C++ <details>
    <summary>Paper</summary>
    Petukhov, Viktor, Jimin Guo, Ninib Baryawno, et al. “dropEst: Pipeline for Accurate Estimation of Molecular Counts in Droplet-Based Single-Cell RNA-Seq Experiments.” Genome Biology 19, no. 1 (2018): 78. https://doi.org/10.1186/s13059-018-1449-6.
</details>

- <a name="scanpy">[Scanpy](https://github.com/theislab/scanpy)</a> - Python-based pipeline for preprocessing, visualization, clustering, pseudotime and trajectory inference, differential expression and network simulation <details>
    <summary>Paper</summary>
    Wolf, F. Alexander, Philipp Angerer, and Fabian J. Theis. “SCANPY: Large-Scale Single-Cell Gene Expression Data Analysis.” Genome Biology 19, no. 1 (2018): 15. https://doi.org/10.1186/s13059-017-1382-0.
</details>

- <a name="scpipe">[scPipe](https://bioconductor.org/packages/release/bioc/html/scPipe.html)</a> - A preprocessing pipeline for single cell RNA-seq data that starts from the fastq files and produces a gene count matrix with associated quality control information. It can process fastq data generated by CEL-seq, MARS-seq, Drop-seq, Chromium 10x and SMART-seq protocols. Modular, can swap tools like use different aligners. <details>
    <summary>Paper</summary>
    Tian, Luyi, Shian Su, Xueyi Dong, et al. “scPipe: A Flexible R/Bioconductor Preprocessing Pipeline for Single-Cell RNA-Sequencing Data.” PLOS Computational Biology 14, no. 8 (2018): e1006361. https://doi.org/10.1371/journal.pcbi.1006361.
</details>

- <a name="seqc">[SEQC](https://github.com/ambrosejcarr/seqc)</a> - Single-Cell Sequencing Quality Control and Processing Software, a general purpose method to build a count matrix from single cell sequencing reads, able to process data from inDrop, drop-seq, 10X, and Mars-Seq2 technologies. <details>
    <summary>Paper</summary>
    Azizi, Elham, Ambrose J. Carr, George Plitas, et al. “Single-Cell Map of Diverse Immune Phenotypes in the Breast Tumor Microenvironment.” Cell 174, no. 5 (2018): 1293-1308.e36. https://doi.org/10.1016/j.cell.2018.05.060.
</details>

- <a name="zumis">[zUMIs](https://github.com/sdparekh/zUMIs)</a> - scRNA-seq processing pipeline that handles barcodes and summarizes UMIs using exonic or exonic + intronic mapped reads (improves clustering, DE detection). Adaptive downsampling of oversequenced libraries. STAR aligner, Rsubread::featureCounts counting UMIs in exons and introns. <details>
    <summary>Paper</summary>
    Parekh, Swati, Christoph Ziegenhain, Beate Vieth, Wolfgang Enard, and Ines Hellmann. “zUMIs - A Fast and Flexible Pipeline to Process RNA Sequencing Data with UMIs.” GigaScience 7, no. 6 (2018): giy059. https://doi.org/10.1093/gigascience/giy059.
</details>

- <a name="bigscale">[bigSCale](https://github.com/iaconogi/bigSCale)</a> - scalable analytical framework to analyze large scRNA-seq datasets, UMIs or counts. Pre-clustering, convolution into iCells, final clustering, differential expression, biomarkers. Correlation metric for scRNA-seq data based on converting expression to Z-scores of differential expression. Robust to dropouts. Matlab implementation. [Data, 1847 human neuronal progenitor cells](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102934) <details>
    <summary>Paper</summary>
    Iacono, Giovanni, Elisabetta Mereu, Amy Guillaumet-Adkins, et al. “bigSCale: An Analytical Framework for Big-Scale Single-Cell Data.” Genome Research 28, no. 6 (2018): 878–90. https://doi.org/10.1101/gr.230771.117.
</details>

- <a name="scrat">[SCRAT](https://github.com/zji90/SCRAT)</a> - a Single-Cell Regulome Analysis Toolbox R package and a [Shiny web service](https://zhiji.shinyapps.io/scrat). scRNA-seq and scATAC-seq analyses. Input - BAM files. Summarizes regulatory activities on gene or transcription factor binding sites (by ENCODE clusters, motifs, DHSs, genes, MSigDb gene sets, or custom genomic features), clustering, cell annotation, differential gene/TF activity analysis. [Supplementary Table S1](https://academic.oup.com/bioinformatics/article/33/18/2930/3823309#supplementary-data) compares with other tools. Supplementary results demonstrate application to human and mouse ESC data. <details>
    <summary>Paper</summary>
    Ji, Zhicheng, Weiqiang Zhou, and Hongkai Ji. “Single-Cell Regulome Data Analysis by SCRAT.” Edited by Inanc Birol. Bioinformatics 33, no. 18 (September 15, 2017): 2930–32. https://doi.org/10.1093/bioinformatics/btx315.
</details>

- <a name="pyminer">[PyMINEr](https://www.sciencescott.com/pyminer)</a> - Python-based scRNA-seq processing pipeline. Cell type identification, detection of cell type-enriched genes, pathway analysis, co-expression networks and graph theory approaches to interpreting gene expression. Notes on methods: modified K++ clustering, automatic detection of the number of cell types, co-expression and PPI networks. Input: .txt or .hdf5 files. Detailed analysis of several pancreatic datasets <details>
    <summary>Paper</summary>
    Tyler, Scott R., Pavana G. Rotti, Xingshen Sun, et al. “PyMINEr Finds Gene and Autocrine-Paracrine Networks from Human Islet scRNA-Seq.” Cell Reports 26, no. 7 (2019): 1951-1964.e8. https://doi.org/10.1016/j.celrep.2019.01.063.
</details>

- [RAPIDS & Scanpy Single-Cell RNA-seq Workflow](https://github.com/clara-parabricks/rapids-single-cell-examples/blob/master/notebooks/hlca_lung_gpu_analysis.ipynb) - real-time analysis of scRNA-seq data on GPU. [Tweet](https://twitter.com/johnny_israeli/status/1265762506993135618?s=20)

- <a name="ramdaq">[ramdaq](https://github.com/rikenbit/ramdaq)</a> - pipeline to analyze data from full-length single-cell RNA sequencing (scRNA-seq) methods. [Documentation](https://github.com/rikenbit/ramdaq/tree/master/docs)

- STAR alignment parameters: `–outFilterType BySJout, –outFilterMultimapNmax 100, –limitOutSJcollapsed 2000000 –alignSJDBoverhangMin 8, –outFilterMismatchNoverLmax 0.04, –alignIntronMin 20, –alignIntronMax 1000000, –readFilesIn fastqrecords, –outSAMprimaryFlag AllBestScore, –outSAMtype BAM Unsorted`. From Azizi et al., “Single-Cell Map of Diverse Immune Phenotypes in the Breast Tumor Microenvironment.”

### Format conversion

- <a name="beachmat">[beachmat](https://bioconductor.org/packages/beachmat)</a> - Bioconductor C++ API for representation-agnostic access to R matrices (ordinary, sparse, HDF5-backed), letting packages run the same C++ code on large scRNA-seq data. Memory/speed trade-off: ordinary matrices are fastest, HDF5-backed are slowest but use the least memory. Evaluated on simulated data and mouse brain scRNA-seq; used in [scater](#scater) and scran to analyze the 10x 1.3 million brain cell dataset. [Benchmarking code](https://github.com/LTLA/MatrixEval2017). <details>
    <summary>Paper</summary>
    Lun, Aaron T. L., Hervé Pagès, and Mike L. Smith. “beachmat: A Bioconductor C++ API for Accessing High-Throughput Biological Data from a Variety of R Matrix Types.” PLOS Computational Biology 14, no. 5 (2018): e1006135. https://doi.org/10.1371/journal.pcbi.1006135.
</details>

- <a name="sceasy">[sceasy](https://github.com/cellgeni/sceasy)</a> - R package to convert different single-cell data formats to each other, supports [Seurat](#seurat), SingleCellExperiment, AnnData, Loom

- <a name="sckirby">[scKirby](https://github.com/neurogenomics/scKirby)</a> - R package for automated ingestion and conversion of various single-cell data formats (SingleCellExperiment, SummarizedExperiment, HDF5SummarizedExperiment, [Seurat](#seurat), H5Seurat, anndata, loom, loomR, CellDataSet/monocle, ExpressionSet, and more).

- <a name="zellkonverter">[zellkonverter](https://bioconductor.org/packages/zellkonverter/)</a> - R package for conversion between scRNA-seq objects (the Bioconductor SingleCellExperiment data structure and the Python AnnData-based single-cell analysis environment). [Tweet](https://twitter.com/tangming2005/status/1466865990667542536?s=20)

### Visualization pipelines

- <a name="kana">[Kana](https://www.jkanche.com/kana/)</a> - single-cell analysis in the browser, by Jayaram Kancherla ([@jkanche](https://github.com/jkanche)), Aaron Lun ([@LTLA](https://github.com/LTLA)). Client-side computations using the WebAssembly framework. Input - 10X genomics CellRanger's output (Matrix Market format), csv matrix or .h5 files. Preprocessing (removal of low-quality cells, Normalization and log-transformation, Modelling of the mean-variance trend across genes), PCA, Clustering (t-SNE/UMAP), Marker detection, custom cluster definition and marker analysis. Works with scATAC-seq data. [GitHub](https://github.com/jkanche/kana), [Tweet](https://twitter.com/jayaram/status/1480599647039016962?s=20). <details>
    <summary>Paper</summary>
    Lun, Aaron Tin Long, and Jayaram Kancherla. “Powering Single-Cell Analyses in the Browser with WebAssembly.” Journal of Open Source Software 8, no. 89 (2023): 5603. https://doi.org/10.21105/joss.05603.
</details>

- <a name="singlecelltk">[singleCellTK](https://bioconductor.org/packages/singleCellTK/)</a> - R/Shiny package for an interactive scRNA-Seq analysis. Input, raw counts in SingleCellExperiment. Analysis: filtering raw results, clustering, batch correction, differential expression, pathway enrichment, and scRNA-Seq study design. <details>
    <summary>Paper</summary>
    Hong, Rui, Yusuke Koga, Shruthi Bandyadka, et al. “Comprehensive Generation, Visualization, and Reporting of Quality Control Metrics for Single-Cell RNA Sequencing Data.” Nature Communications 13, no. 1 (2022): 1688. https://doi.org/10.1038/s41467-022-29212-9.
</details>

- <a name="shinycell">[ShinyCell](https://github.com/SGDDNB/ShinyCell)</a> - R package to convert single-cell RNA-seq data into Shiny-based apps to share and visually explore the data. Input - h5ad, loom, SCE, [Seurat](#seurat) object. Output - processed files and Shiny scripts. [Example 1](http://shinycell1.ddnetbio.com/), [Example 2](http://shinycell2.ddnetbio.com/). <details>
    <summary>Paper</summary>
    Ouyang, John F., Uma S. Kamaraj, Elaine Y. Cao, and Owen J. L. Rackham. “ShinyCell: Simple and Sharable Visualization of Single-Cell Gene Expression Data.” Bioinformatics 37, no. 19 (2021): 3374–76. https://doi.org/10.1093/bioinformatics/btab209.
</details>

- <a name="cellxgene">[cellxgene](https://github.com/chanzuckerberg/cellxgene)</a> - An interactive exploratory visualization tool for single-cell transcriptomics data, web and desktop versions. Input - matrix-form datasets, metadata, pre-computed embeddings/clustering. Compatible with [Seurat](#seurat), [Scanpy](#scanpy), Bioconductor, [scVI](#scvi) [GitHub](https://github.com/chanzuckerberg/cellxgene) <details>
    <summary>Paper</summary>
    Megill, Colin, Bruce Martin, Charlotte Weaver, et al. “cellxgene: A Performant, Scalable Exploration Platform for High Dimensional Sparse Matrices.” Preprint, bioRxiv, April 6, 2021. https://doi.org/10.1101/2021.04.05.438318.
</details>

- <a name="cerebro">[Cerebro](https://github.com/romanhaa/Cerebro)</a> - interactive scRNA-seq visualization from a [Seurat](#seurat) object (v2 or 3), dimensionality reduction, clustering, identification and visualization of marker genes, enriched pathways (EnrichR), signatures (MSigDb), expression of individual genes. [cerebroPrepare](https://github.com/romanhaa/cerebroPrepare) R package saves the Seurat object, to be visualized with [cerebroApp Shiny app](https://github.com/romanhaa/cerebroApp). Standalone and Docker versions are available. [GitHub](https://github.com/romanhaa/Cerebro). <details>
    <summary>Paper</summary>
    Hillje, Roman, Pier Giuseppe Pelicci, and Lucilla Luzi. “Cerebro: Interactive Visualization of scRNA-Seq Data.” Bioinformatics 36, no. 7 (2020): 2311–13. https://doi.org/10.1093/bioinformatics/btz877.
</details>

- <a name="scorange">[scOrange](https://singlecell.biolab.si/)</a> - visual pipeline builder for an in-depth analysis and visualization of scRNA-seq data. Works with 10X data, tab-delimited. Filtering, preprocessing, differential gene expression, marker analysis, enrichment analysis, batch removal, clustering, tSNE. [Screenshots](https://singlecell.biolab.si/screenshots/), [Short video tutorials](https://www.youtube.com/playlist?list=PLmNPvQr9Tf-a4MrEG5thq3qzlkrF5NFbC). Python-based, Conda-installable. [GitHub](https://github.com/biolab/orange3-single-cell) <details>
    <summary>Paper</summary>
    Stražar, Martin, Lan Žagar, Jaka Kokošar, et al. “scOrange—a Tool for Hands-on Training of Concepts from Single-Cell Data Analytics.” Bioinformatics 35, no. 14 (2019): i4–i12. https://doi.org/10.1093/bioinformatics/btz348.
</details>

- <a name="is-cellr">[iS-CellR](https://github.com/immcore/iS-CellR)</a> - a Shiny app for scRNA-seq analysis. Can be installed locally, run from GitHub, Docker. Input - count matrix. Filtering, normalization, dimensionality reduction, clustering, differential expression, co-expression, reports. <details>
    <summary>Paper</summary>
    Patel, Mitulkumar V. “iS-CellR: A User-Friendly Tool for Analyzing and Visualizing Single-Cell RNA Sequencing Data.” Bioinformatics 34, no. 24 (2018): 4305–6. https://doi.org/10.1093/bioinformatics/bty517.
</details>

- <a name="scope">[SCope](https://github.com/aertslab/SCope)</a> - Fast visualization tool for large-scale and high dimensional single-cell data in `.loom` format. R and Python scripts for converting scRNA-seq data to `.loom` format. <details>
    <summary>Paper</summary>
    Davie, Kristofer, Jasper Janssens, Duygu Koldere, et al. “A Single-Cell Transcriptome Atlas of the Aging Drosophila Brain.” Cell 174, no. 4 (2018): 982-998.e20. https://doi.org/10.1016/j.cell.2018.05.057.
</details>

- <a name="isee">[iSEE](https://github.com/kevinrue/iSEEWorkshop2019)</a> - Shiny app for interactive visualization of SummarizedExperiment scRNA-seq objects. [GitHub](https://github.com/csoneson/iSEE), [RNA-seq blog post](https://www.rna-seqblog.com/isee-an-interactive-shiny-based-graphical-user-interface-for-exploring-data-stored-in-summarizedexperiment-objects/), [Workshop](https://github.com/kevinrue/iSEEWorkshop2019). <details>
    <summary>Paper</summary>
    Rue-Albrecht, Kevin, Federico Marini, Charlotte Soneson, and Aaron T. L. Lun. “iSEE: Interactive SummarizedExperiment Explorer.” F1000Research 7 (2018): 741. https://doi.org/10.12688/f1000research.14966.1.
</details>

- <a name="spring">[SPRING](https://github.com/AllonKleinLab/SPRING_dev)</a> - a pipeline for data filtering, normalization and visualization using force-directed layout of k-nearest-neighbor graph. [Web-based](https://kleintools.hms.harvard.edu/tools/spring.html) (10,000 cells max) and [GitHub](https://github.com/AllonKleinLab/SPRING_dev). <details>
    <summary>Paper</summary>
    Weinreb, Caleb, Samuel Wolock, and Allon M. Klein. “SPRING: A Kinetic Interface for Visualizing High Dimensional Single-Cell Expression Data.” Bioinformatics 34, no. 7 (2018): 1246–48. https://doi.org/10.1093/bioinformatics/btx792.
</details>

- <a name="fastgenomics">[FASTGenomics](https://fastgenomics.org)</a> - web platform for scRNA-seq analysis, cloud or local installation (Docker), with an app store for community algorithms and customizable workflows. Input: count tables and metadata. Quality control, subtype discovery (neural network-based t-SNE, clustering) and pseudotime workflows, differential expression, functional annotation, reproducibility summary. Hosts public datasets. Compared with ASAP, [Granatum](#granatum), SeqGeq. Free upon registration, co-developed by Comma Soft AG (commercial). [Apps](https://github.com/fastgenomics). <details>
    <summary>Paper</summary>
    Scholz, Claus J., Paweł Biernat, Matthias Becker, et al. “FASTGenomics: An Analytical Ecosystem for Single-Cell RNA Sequencing Data.” Preprint, bioRxiv, March 15, 2018. https://doi.org/10.1101/272476.
</details>

- <a name="granatum">[Granatum](http://garmiregroup.org/granatum/app)</a> - web-based scRNA-seq analysis. List of modules, including plate merging and batch-effect removal, outlier-sample removal, gene-expression normalization, imputation, gene filtering, cell clustering, differential gene expression analysis, pathway/ontology enrichment analysis, protein network interaction visualization, and pseudo-time cell series reconstruction. [Twitter](https://twitter.com/GarmireGroup/status/1185269818015940609). <details>
    <summary>Paper</summary>
    Zhu, Xun, Thomas K. Wolfgruber, Austin Tasato, Cédric Arisdakessian, David G. Garmire, and Lana X. Garmire. “Granatum: A Graphical Single-Cell RNA-Seq Analysis Pipeline for Genomics Scientists.” Genome Medicine 9, no. 1 (2017): 108. https://doi.org/10.1186/s13073-017-0492-3.
</details>

- <a name="scdataviz">[scDataviz](https://github.com/kevinblighe/scDataviz)</a> - single cell data visualization and downstream analyses, by Kevin Blighe

- <a name="sccustomize">[scCustomize](https://github.com/samuel-marsh/scCustomize)</a> - an R package, Collection of functions created and/or curated to aid in the visualization and analysis of single-cell data. Extends [Seurat](#seurat), [Liger](#liger) visualization, helper functions to enhance analysis of Seurat objects.

## Quality control

- <a name="qclus">[QClus](https://github.com/linnalab/qclus)</a> - snRNA-seq quality filtering after CellRanger default filtering. Uses cell-type-specific marker gene expression (nucleus localized markers, non-cardiomyocyte (CM) markers, cytoplasm/nucleus-localized CM markers) and other metrics (splicing, negative correlation with contamination, mitochondrial fraction, positive correlation) to cluster nuclei (k-means, 4 clusters) and filter empty and highly contaminated droplets. Tested on cardiomyocytes that have specific properties making QC challenging. Doublet removal with [Scrublet](#scrublet). Outperforms several alternative methods (DIEM, [DecontX](#decontx), EmptyNN, SampleQC, [DropletQC](#dropletqc), [CellBender](#cellbender)) across six datasets. Tested on brain dataset. Flexible to include dataset-relevant metrics. Python, Conda, Jupyter notebook. <details>
    <summary>Paper</summary>
    Schmauch, Eloi, Johannes Ojanen, Kyriakitsa Galani, et al. “QClus: A Droplet Filtering Algorithm for Enhanced snRNA-Seq Data Quality in Challenging Samples.” Nucleic Acids Research 53, no. 1 (2025): gkae1145. https://doi.org/10.1093/nar/gkae1145.
</details>

- <a name="dropletqc">[DropletQC](https://github.com/powellgenomicslab/DropletQC)</a> - empty droplet identification. A novel metric - nuclear fraction. Damaged cells due to the depletion of cytoplasmic RNA will have a higher nuclear fraction compared to intact cells. Compared with 10X Cell Ranger, [CellBender](#cellbender), EmptyNN, [EmptyDrops](#dropletutils). [Scripts](https://github.com/powellgenomicslab/dropletQC_paper). <details>
    <summary>Paper</summary>
    Muskovic, Walter, and Joseph E. Powell. “DropletQC: Improved Identification of Empty Droplets and Damaged Cells in Single-Cell RNA-Seq Data.” Genome Biology 22, no. 1 (2021): 329. https://doi.org/10.1186/s13059-021-02547-0.
</details>

- <a name="miqc">[miQC](https://bioconductor.org/packages/miQC/)</a> - data-driven identification of cells with high mitochondrial content (likely, dead cells) from scRNA-seq data. Joint statistical model of the proportion of reads mapping to mtDNA genes and the number of detected genes, EM for parameter estimation (flexmix). Tested on various datasets processed with CellRanger and salmon [alevin](#alevin) - improves removal of compromised cells as compared with hard threshold. Bioconductor R package, integrates with [scater](#scater). <details>
    <summary>Paper</summary>
    Hippen, Ariel A., Matias M. Falco, Lukas M. Weber, et al. “miQC: An Adaptive Probabilistic Framework for Quality Control of Single-Cell RNA-Sequencing Data.” PLOS Computational Biology 17, no. 8 (2021): e1009290. https://doi.org/10.1371/journal.pcbi.1009290.
</details>

- <a name="dropletutils">[DropletUtils](https://bioconductor.org/packages/DropletUtils/)</a> - Provides a number of utility functions for handling single-cell (RNA-seq) data from droplet technologies such as 10X Genomics. This includes data loading, identification of cells from empty droplets, removal of barcode-swapped pseudo-cells, and downsampling of the count matrix. Implements [EmptyDrops](https://github.com/MarioniLab/EmptyDrops2017) - empty droplet detection. Ambient RNA origin, existing approaches like 10% threshold, the knee point in the cumulative fraction of reads with respect to increasing total count. Approach - estimate the profile of the ambient RNA pool and test each barcode for deviations from this pool using a Dirichlet-multinomial model of UMI count sampling. <details>
    <summary>Paper</summary>
    Lun, Aaron T. L., Samantha Riesenfeld, Tallulah Andrews, et al. “EmptyDrops: Distinguishing Cells from Empty Droplets in Droplet-Based Single-Cell RNA Sequencing Data.” Genome Biology 20, no. 1 (2019): 63. https://doi.org/10.1186/s13059-019-1662-y.
</details>

- <a name="scater">[scater](https://bioconductor.org/packages/scater/)</a> - A collection of tools for doing various analyses of single-cell RNA-seq gene expression data, with a focus on quality control. <details>
    <summary>Paper</summary>
    McCarthy, Davis J., Kieran R. Campbell, Aaron T. L. Lun, and Quin F. Wills. “Scater: Pre-Processing, Quality Control, Normalization and Visualization of Single-Cell RNA-Seq Data in R.” Bioinformatics 33, no. 8 (2017): 1179–86. https://doi.org/10.1093/bioinformatics/btw777.
</details>

- <a name="celloline">[celloline](https://github.com/Teichlab/celloline)</a> - A pipeline to remove low quality single cell files. Figure 2 - 20 biological and technical features used for filtering. High mitochondrial genes = broken cells. <details>
    <summary>Paper</summary>
    Ilicic, Tomislav, Jong Kyoung Kim, Aleksandra A. Kolodziejczyk, et al. “Classification of Low Quality Cells from Single-Cell RNA-Seq Data.” Genome Biology 17, no. 1 (2016): 29. https://doi.org/10.1186/s13059-016-0888-1.
</details>

- <a name="scnoisemeter">[scnoisemeter](https://github.com/FullLengthFanatic/scnoisemeter)</a> - Platform-agnostic quantification of technical noise in single-cell RNA-seq. Supports ONT, PacBio/Kinnex, and short-read 10x / BD Rhapsody / Smart-seq BAMs

## Ambient, Doublet, multiplet detection

- Benchmarking of 9 doublet detection methods (doubletCells, [Scrublet](#scrublet), cxds, bcds, hybrid, [Solo](#solo), DoubletDetection, [DoubletFinder](#doubletfinder), [DoubletDecon](#doubletdecon)). 16 experimental datasets (described in Methods) and 112 synthetic datasets ([scDesign](#scdesign), [splatter](#splatter), 2-40% doublets) with known doublets, evaluated on AUROC/AUPRC (doublet scores), the effect on differential analysis (improved recall), variable gene identification (DoubletFinder and Scrublet improve Jaccard overlap), clustering (DoubletDetection and DoubletFinder), pseudotime (Scrublet, DoubletDetection, and DoubletFinder). Two baseline methods - library size and ngenes as doublet scores. Brief description of methods, also evaluated on usability (quality, convenience, publication, documentation & support). Open questions - how to estimate doublet rate, homotypic doublets, ambient mRNA, how to improve detection, how to ensemble methods. DoubletFinder is best, Solo second. <details>
    <summary>Paper</summary>
    Xi, Nan Miles, and Jingyi Jessica Li. “Benchmarking Computational Doublet-Detection Methods for Single-Cell RNA Sequencing Data.” Cell Systems 12, no. 2 (2021): 176-194.e6. https://doi.org/10.1016/j.cels.2020.11.008.
</details>

- Comparing four barcode designs for pooled scRNA-seq experiments (compound, reference, chain, confounded). The percentage of cells lost is linearly related to the number of hashtags - more hashtags = more cells lost. Entropy ([CellMixS](https://bioconductor.org/packages/CellMixS)) as a measure of batch correction and an indicator of overcorrection. [GitHub](https://github.com/NevilLab/Hashbatch). <details>
    <summary>Paper</summary>
    Chatterjee, Budha, Katrina Gorga, Carly Blair, et al. “Moderated Designs Can Balance Between Batch-Effect Mitigation and Cell Loss Due to Hashtag-Assisted Pooling in Single-Cell Experiments.” Genome Research 36, no. 10 (2026): 2027–36. https://doi.org/10.1101/gr.281624.125.
</details>

- Doublet detection is affected by ambient RNA removal, doublet detection should be done first. Tested three ambient RNA removal methods ([decontX](#decontx), [soupX](#soupx), [CellBender](#cellbender)) and six doublet detection methods (scDblFinder, scds, bcds, cxds, [scrublet](#scrublet), DoubletDetection). [GitHub](https://github.com/Oshlack/doublet-ambient-paper). <details>
    <summary>Paper</summary>
    Meier, Michelle, George Howitt, Calandra V. Grima, et al. “Order Matters: Ambient RNA Correction Confounds Doublet Detection in Single-Cell RNA Sequencing.” Preprint, bioRxiv, October 17, 2026. https://doi.org/10.64898/2026.10.13.758369.
</details>

- Benchmarking of 7 tools for ambient RNA removal on simulated ([scDesign3](#scdesign3)) datasets ([DecontX](#decontx), [SoupX](#soupx), [scAR](#scar), [CellBender](#cellbender), FastCAR, scCDC, CellClear). DecontX provides the most accurate contamination-level estimation. scAR is the most robust across conditions but tends to overestimate contamination, whereas CellClear performs best for resolving closely related cell subtypes. Improves DEG analysis. [GitHub](https://github.com/nieyage/Benchmarking_Ambient_RNA). <details>
    <summary>Paper</summary>
    Nie, Yage, Chao Zhang, Jing Tan, et al. “Systematic Benchmarking of Ambient RNA Decontamination Tools to Advance Precision in Single-Cell Transcriptomic Analysis.” Nature Communications 17, no. 1 (2026): 10604. https://doi.org/10.1038/s41467-026-77458-4.
</details>

- Benchmarking of 7 ambient RNA removal tools ([CellBender](#cellbender), [scAR](#scar), CellClear, scCDC, FastCAR, [SoupX](#soupx), [DecontX](#decontx)) on simulated, species mixing, genotype mixing experiments. Filtered vs. unfiltered matrix considerations. CellBender, DecontX (using full matrix) and SoupX (filtered matrix) perform well. [GitHub](https://github.com/madsen-lab/AmbientRemovalBenchmark). <details>
    <summary>Paper</summary>
    Cargnelli, Cecilie Bøgh, Jakob Vennike Nielsen, and Jesper Grud Skat Madsen. “Benchmarking Computational Decontamination of Ambient RNA.” Frontiers in Bioinformatics 6 (2026): 1844838. https://doi.org/10.3389/fbinf.2026.1844838.
</details>

- Review of single-cell sample multiplexing methods and computational demultiplexing. Sample preparation (preservation, [tissue dissociation](http://www.worthingtonbiochem.com/tissuedissociation/default.html), cell enrichment). Hashtag oligo (antibody-, lipid-, chemistry-based), combinatorial indexing, genetic engineering, genetic variation, and hybrid strategies. Demultiplexing tools for hashtag and genotype data. CLR normalization with clustering-based assignment is robust for noisy hashtag data. For genetic demultiplexing, Demuxalot performs best, Vireo and [Souporcell](#souporcell) are strong, scSplit underperforms. Applications and a practical method selection guide (Figure 6, Table 5). <details>
    <summary>Paper</summary>
    Gao, Yufei, Weiwei Yin, Wei Hu, and Wei Chen. “Methodologies for Sample Multiplexing and Computational Deconvolution in Single-Cell Sequencing.” Advanced Science 13, no. 3 (2026): e13396. https://doi.org/10.1002/advs.202513396.
</details>

- <a name="demuxbench">[demux_bench](https://github.com/michaelplynch/demux)</a> - workflow to benchmark genetic demultiplexing methods, implemented in Nextflow and containerized with Apptainer. Simulated data. Input - BAM, barcodes, reference genome, common variants database. <details>
    <summary>Paper</summary>
    Lynch, Michael P., Laurent Gatto, and Aedin C. Culhane. “Enabling Reproducible and Reusable Genetic Demultiplexing Benchmarking with Nextflow and Apptainer.” Preprint, bioRxiv, August 7, 2025. https://doi.org/10.1101/2025.08.06.668897.
</details>

- Benchmarking of demultiplexing methods (Vireo, [Souporcell](#souporcell), Freemuxlet, scSplit) and variant calling tools (BCFtools, cellSNP, FreeBayes) for snRNA-seq data. Tested on simulated data with 0-30% of doublets. Vireo, combined with FreeBayes, and others performed best, scSplit the worst. [GitHub](https://github.com/Rodericklab/Benchmarking-dmx-snRNAseq). <details>
    <summary>Paper</summary>
    Fu, Yile, Mohamad Youness, Alessia Virzì, et al. “Benchmarking of Computational Demultiplexing Methods for Single-Nucleus RNA Sequencing Data.” Briefings in Bioinformatics 26, no. 4 (2025): bbaf371. https://doi.org/10.1093/bib/bbaf371.
</details>

- Review of computational methods for mitigating ambient RNA contamination and doublets in droplet-based scRNA-seq, with a focus on cancer research. Ambient RNA removal: [SoupX](#soupx) (empty droplet-based background profile), [DecontX](#decontx) (Bayesian mixture model, EM, cell clusters), [CellBender](#cellbender) (deep generative model, GPU recommended), [scAR](#scar) (variational autoencoder). Doublet detection: [Scrublet](#scrublet), [DoubletFinder](#doubletfinder) (artificial doublet simulation, nearest neighbors). Strengths and limitations of each, Table 1 - comparison of tools with links. Applications: tumor microenvironment, heterogeneity, biomarkers, precision oncology. <details>
    <summary>Paper</summary>
    Saddala, Madhu Sudhana, Midhuna Sree Chittineni, Niharitha Hariharan, Anijah L. Rias, and Ganji Purnachandra Nagaraju. “Mitigating Ambient RNA and Doublets Effects on Single Cell Transcriptomics Analysis in Cancer Research.” Cancer Letters 620 (2025): 217693. https://doi.org/10.1016/j.canlet.2025.217693.
</details>

- <a name="imagedoubler">[ImageDoubler](https://github.com/GuanLab/ImageDoubler)</a> - image analysis-based doublet detection method for the Fluidigm C1 single-cell sequencing image data (U-shaped tubes cropped using the OpenCV Python library). Faster-RCNN network architecture (ResNet 50 pretrained on the PASCAL VOC 2012 dataset, a Region Proposal Network to generate the regions that may contain cells, a Region of interest pooling layer to align the proposed regions, and a classifier), trained on manually labeled image data at high (6.3x) and low (2.52x) resolution. Four-component loss function. Data augmentation using image resizing and random horizontal flipping. Two cross-validation strategies - leave-one-out and cross-resolution. Validated through matched scRNA-seq data, doublet blocks showed higher gene read counts and greater numbers of genes. Benchmarked against DoubletDetection, [Scrublet](#scrublet), [Solo](#solo), SoCube, [DoubletFinder](#doubletfinder), scDblFinder, scds. Also improves the detection of empty droplets. <details>
    <summary>Paper</summary>
    Deng, Kaiwen, Xinya Xu, Manqi Zhou, et al. “ImageDoubler: Image-Based Doublet Identification in Single-Cell Sequencing.” Nature Communications 16, no. 1 (2025): 21. https://doi.org/10.1038/s41467-024-55434-0.
</details>

- <a name="composite">[COMPOSITE](https://github.com/CHPGenetics/COMPOSITE)</a> - COMpound POiSson multIplet deTEction, a compound Poisson model-based framework for multiplet detection in single-cell multiomics data. Considers doublets and triplets. Utilizes stable features since their values are more closely related to multiplet status compared to highly variable features (method from [scMerge](#scmerge), 300 features for RNA and ATAC modalities, top 10% for ADT). Trimodal DOGMA-seq (scRNA-seq, antibody-derived tags (ADT), scATAC-seq) experiments with cell hashing data as ground truth (17 datasets), simulated data. scATAC-seq represented by gene activity inferred by Signac. For scRNA-seq and scATAC-seq, the contribution of a single cell to each stable feature follows a Gamma distribution (Gaussian for ADT). Multiplet predictions as distribution mixtures estimated with goodness of fit for individual modalities. Weights based on goodness of fit, overall inference as weighted sum. Predictions from the ATAC modality lack sensitivity and downweighted. Comparable performance with other methods (scDblFinder, [DoubletFinder](#doubletfinder), DoubletDetection, scds, [Scrublet](#scrublet), and, for scATAC-seq, scDblFinder and AMULET). Python, [web app](https://shiny.crc.pitt.edu/shinyproj_composite/). <details>
    <summary>Paper</summary>
    Hu, Haoran, Xinjun Wang, Site Feng, et al. “A Unified Model-Based Framework for Doublet or Multiplet Detection in Single-Cell Multiomics Data.” Nature Communications 15, no. 1 (2024): 5562. https://doi.org/10.1038/s41467-024-49448-x.
</details>

- <a name="demuxafy">[Demuxafy](https://demultiplexing-doublet-detecting-docs.readthedocs.io/en/latest/index.html)</a> - integrates multiple single-cell demultiplexing and doublet detection methods, finds the best combination of methods. 1.4M PBMC dataset, 94K fibroblasts. Seven genetic-based (Demuxalot, [Demuxlet](#demuxlet), Dropulation, Freemuxlet, ScSplit, [Souporcell](#souporcell), and Vireo) and seven transcription-based ([DoubletDecon](#doubletdecon), DoubletDetection, [DoubletFinder](#doubletfinder), ScDblFinder, Scds, [Scrublet](#scrublet), and [Solo](#solo)) doublet detection methods. Recommendations of best methods depending on whether a sample is multiplexed, reference genotypes are available, how many donors were multiplexed, or, if not multiplexed, how many droplets were captured. Demuxalot consistently performs well on heterogenic doublets. Ribosomal, mitochondrial percentages are similar. Outperforms [Chord](#chord). Demuxalot (refined) and Dropulation are the best combination. <details>
    <summary>Paper</summary>
    Neavin, Drew, Anne Senabouth, Himanshi Arora, et al. “Demuxafy: Improvement in Droplet Assignment by Integrating Multiple Single-Cell Demultiplexing and Doublet Detection Methods.” Genome Biology 25, no. 1 (2024): 94. https://doi.org/10.1186/s13059-024-03224-8.
</details>

- <a name="cellbender">[CellBender](https://github.com/broadinstitute/CellBender)</a> - deep generative model for inferring cell-free and cell-containing droplets, learning the background noise profile and retrieving uncontaminated counts. Starts from the raw counts (unfiltered matrix), unsupervised, works with various data modalities (mRNA, protein), technologies (whole-cell, single-nuclei, CITE-seq), multi-species. Supports CellRanger, DropSeq, AnnData, and Loom formats. Implemented using the Pyro probabilistic programming framework for Bayesian inference (built on PyTorch, requires GPU), a variational autoencoder. Matrix is a sum of two non-negative contributions, the true biological counts (negative binomial) and the background noise counts (Poisson). The noise rate is estimated from ambient molecules and barcode-swapped molecules. The low-dimensional latent space of cell states acts as a prior to derive the posterior matrix of noise counts, subtracted from observed counts. Parameter - a tunable nFPR parameter for controlling the tradeoff between denoising sensitivity and specificity. Requirement - examples of "empty" droplets or wells to learn "ambient" of cell-free feature profile. Output - corrected count matrix, posterior probability that a droplet contains a cell. Compared with CellRanger3, [EmptyDrops](#dropletutils), dropkick. Compared with [DecontX](#decontx), much higher sensitivity, DecontX removes more than twice as much signal. Improves the specificity of gene expression. Examples on 10x [pbmc8k dataset](https://www.10xgenomics.com/resources/datasets/8-k-pbm-cs-from-a-healthy-donor-2-standard-2-1-0), [hgmm12k](https://www.10xgenomics.com/datasets/12-k-1-1-mixture-of-fresh-frozen-human-hek-293-t-and-mouse-nih-3-t-3-cells-2-standard-2-1-0) human-mouse dataset, [heart600k](https://singlecell.broadinstitute.org/single_cell/study/SCP1303/single-nuclei-profiling-of-human-dilated-and-hypertrophic-cardiomyopathy) snRNA-seq dataset, pbmc5k, rat6k, near ideal performance on simulated datasets. Python, Jupyter, Docker. [Documentation](https://cellbender.readthedocs.io/en/latest/index.html). <details>
    <summary>Paper</summary>
    Fleming, Stephen J., Mark D. Chaffin, Alessandro Arduini, et al. “Unsupervised Removal of Systematic Background Noise from Droplet-Based Single-Cell Experiments Using CellBender.” Nature Methods 20, no. 9 (2023): 1323–35. https://doi.org/10.1038/s41592-023-01943-7.
</details>

- <a name="vaeda">[Vaeda](https://github.com/kostkalab/vaeda)</a> - Variational Auto-Encoder for Doublet Annotation, doublet score prediction and binary doublet calls in scRNA-seq data. Uses positive-unlabeled learning (PU-learning, positive examples, unlabeled examples, no confirmed negative examples) and 16 [DoubletCollection](#doubletcollection) datasets. Input - raw count matrix, artificial doublets are created by summation, accounting for library size. Low-dimensional projection, clustering, cluster-aware autoencoder with d=5 lowest dimension. Benchmarked against 8 methods in DoubletCollection, doublets detected by 4 out of 8 methods are reference. AUPRC, performance is similar or better than scDblFinder. Python, integrates with [scanpy](#scanpy). <details>
    <summary>Paper</summary>
    Schriever, Hannah, and Dennis Kostka. “Vaeda Computationally Annotates Doublets in Single-Cell RNA Sequencing Data.” Bioinformatics 39, no. 1 (2023): btac720. https://doi.org/10.1093/bioinformatics/btac720.
</details>

- <a name="chord">Chord</a> - an ensemble doublet detection method. Three steps: 1) generating training data (artificial doublets by weighted summation) after coarse removal of doublets detected by all methods, 2) Generalized Boosted Regression Modeling (GBM) model on predictions from three methods, [DoubletFinder](#doubletfinder), bcds, cxds, 3) doublet prediction on another dataset. ChordP (plus) version incorporates [Scrublet](#scrublet) and DoubletDetection. AUROC and AUPRC for benchmarking, generally outperforms bcds, cxds, doubletCells, DoubletDetection, DoubletFinder, Scrublet, [Solo](#solo) on seven ground-truth datasets. Improves DEG and trajectory analyses. <details>
    <summary>Paper</summary>
    Xiong, Ke-Xu, Han-Lin Zhou, Cong Lin, et al. “Chord: An Ensemble Machine Learning Algorithm to Identify Doublets in Single-Cell RNA Sequencing Data.” Communications Biology 5, no. 1 (2022): 510. https://doi.org/10.1038/s42003-022-03476-9.
</details>

- <a name="scar">[scAR](https://github.com/Novartis/scAR)</a> - single-cell Ambient Removal, utilizes the hypothesis developed in [SoupX](#soupx) that the background signal is equally distributed among cells. Models ambient signals using Binomial or Poisson distribution with fixed probabilities per feature, estimated by averaging cell-free droplets. For cell-containing droplets, two hidden parameters (noise ratio and native expression frequencies) are estimated using the variational autoencoder framework. Applied to single-cell CRISPR screens (CROP-seq), CITE-seq, scRNA-seq, outperforms totalVI, DSB, [scVI](#scvi). Python. <details>
    <summary>Paper</summary>
    Sheng, Caibin, Rui Lopes, Gang Li, et al. “Probabilistic Machine Learning Ensures Accurate Ambient Denoising in Droplet-Based Single-Cell Omics.” Preprint, bioRxiv, January 14, 2022. https://doi.org/10.1101/2022.01.14.476312.
</details>

- <a name="xenocell">[XenoCell](https://gitlab.com/XenoCell/XenoCell)</a> - removal of multiplets in PDX scRNA-seq data. Multiplet - cells from human and mouse captured in one cell. Assumes 50/50% of human/mouse cells, 10% mouse reads in host-specific reads cutoff. Removes mouse cells but does not introduce biases. Python, utilizes Xenome and the combined genome, wrapped in a Docker image. Input - paired-end FASTQs. <details>
    <summary>Paper</summary>
    Cheloni, Stefano, Roman Hillje, Lucilla Luzi, Pier Giuseppe Pelicci, and Elena Gatti. “XenoCell: Classification of Cellular Barcodes in Single Cell Experiments from Xenograft Samples.” BMC Medical Genomics 14, no. 1 (December 2021): 34. https://doi.org/10.1186/s12920-021-00872-8.
</details>

- Benchmarking of genetic demultiplexing of pooled scRNA-seq cancer samples. Two demultiplexing algorithms (Vireo and [demuxlet](#demuxlet)) and 5 strategies for selecting the genotype reference list of SNPs used in the demultiplexing algorithms. [GitHub](https://github.com/lmweber/snp-dmx-cancer). <details>
    <summary>Paper</summary>
    Weber, Lukas M., Ariel A. Hippen, Peter F. Hickey, et al. “Genetic Demultiplexing of Pooled Single-Cell RNA-Sequencing Samples in Cancer Facilitates Effective Experimental Design.” GigaScience 10, no. 9 (2021): giab062. https://doi.org/10.1093/gigascience/giab062.
</details>

- <a name="doubletcollection">[DoubletCollection](https://github.com/xnnba1984/DoubletCollection)</a> - R package accompanying the benchmarking review for installing eight doublet detection methods and detecting doublets in 16 experimental and many simulated ([scDesign](#scdesign), [Splatter](#splatter)) data with doublet annotations. Protocol for downstream analyses and performance evaluation. scDblFinder has excellent detection accuracy and high computational efficiency. Preprocessed data as RDS objects on [Zenodo](https://doi.org/10.5281/zenodo.4562782). <details>
    <summary>Paper</summary>
    Xi, Nan Miles, and Jingyi Jessica Li. “Protocol for Executing and Benchmarking Eight Computational Doublet-Detection Methods in Single-Cell RNA Sequencing Data Analysis.” STAR Protocols 2, no. 3 (2021): 100699. https://doi.org/10.1016/j.xpro.2021.100699.
</details>

- <a name="doubletd">[doubletD](https://github.com/elkebir-group/doubletD)</a> - doublet detection in single-cell DNA-seq data. Doublets in scDNA-seq data have a characteristic variant allele frequency spectrum due to increased copy number and allelic dropout. A maximum likelihood approach with a closed-form solution - stats in Methods. Simulated and real data, outperforms SCG, [Scrublet](#scrublet), robust to the presence of CNAs, mixture of two cell types. Python3 implementation. <details>
    <summary>Paper</summary>
    Weber, Leah L., Palash Sashittal, and Mohammed El-Kebir. “doubletD: Detecting Doublets in Single-Cell DNA Sequencing Data.” Bioinformatics 37, no. supplement 1 (2021): i214–i221. https://doi.org/10.1093/bioinformatics/btab266.
</details>

- <a name="mltiplet">[MLtiplet](https://github.com/rbr1/MLtiplet)</a> - doublet/multiplet detection from scRNA-seq data. Utilizes VDJ-seq or CITE-seq to detect discordant VDJ sequences/mutually exclusive cell staining patterns indicative of doublets, learns the features of doublets and builds a classifier (logistic regression). Mito-ribo ratio as an additional feature. Training data includes top 1% of [DoubletFinder](#doubletfinder) doublets. Compared with DoubletFinder using simulated doublet datasets. Performs well on other datasets. <details>
    <summary>Paper</summary>
    Sun, Bo, Emmanuel Bugarin-Estrada, Lauren Elizabeth Overend, Catherine Elizabeth Walker, Felicia Anna Tucci, and Rachael Jennifer Mary Bashford-Rogers. “Double-Jeopardy: scRNA-Seq Doublet/Multiplet Detection Using Multi-Omic Profiling.” Cell Reports Methods 1, no. 1 (2021): 100008. https://doi.org/10.1016/j.crmeth.2021.100008.
</details>

- <a name="soupx">[SoupX](https://github.com/constantAmateur/SoupX)</a> - quantifying the extent of ambient RNA contamination and background-correcting cell expression profiles. Three-step algorithm: estimate the ambient mRNA expression profile from empty droplets; estimate (or manually set) the contamination fraction of UMIs originating from the background in each cell; correct the expression of each cell using the ambient mRNA expression profile and estimated contamination in a multinomial likelihood framework. Assumption - the relative abundance of genes from the background does not differ between cells. Improves the fold change contrast for marker genes, some cells changed clusters reducing biological misinterpretation. Mentions but does not benchmark [souporcell](#souporcell), [CellBender](#cellbender), [DecontX](#decontx). <details>
    <summary>Paper</summary>
    Young, Matthew D., and Sam Behjati. “SoupX Removes Ambient RNA Contamination from Droplet-Based Single-Cell RNA Sequencing Data.” GigaScience 9, no. 12 (2020): giaa151. https://doi.org/10.1093/gigascience/giaa151.
</details>

- <a name="decontx">[DecontX](https://github.com/campbio/celda)</a> - removal of ambient RNA from scRNA-seq data. Bayesian method, assumes the observed expression of a cell is a mixture of counts from two multinomial distributions, a distribution of native transcript counts from the cell's actual population and a distribution of contaminating transcripts from all other cell populations. Similar to latent Dirichlet allocation (LDA). Addresses doublet/multiplet problem, removes cross-species contamination in human-mouse cell mixtures. Consistent with [Scrublet](#scrublet) and [demuxlet](#demuxlet). Applied to different protocols, 10x has the lowest contamination level, CEL-seq2 the highest. Part of the [celda](#celda) R package. <details>
    <summary>Paper</summary>
    Yang, Shiyi, Sean E. Corbett, Yusuke Koga, et al. “Decontamination of Ambient RNA in Single-Cell RNA-Seq with DecontX.” Genome Biology 21, no. 1 (2020): 57. https://doi.org/10.1186/s13059-020-1950-6.
</details>

- <a name="solo">[Solo](https://github.com/calico/Solo)</a> - semi-supervised deep learning for doublet identification. Variational autoencoder ([scVI](#scvi)) followed by a classifier to detect doublets. Compared with [Scrublet](#scrublet) and [DoubletFinder](#doubletfinder), improves area under the precision-recall curve. <details>
    <summary>Paper</summary>
    Bernstein, Nicholas J., Nicole L. Fong, Irene Lam, Margaret A. Roy, David G. Hendrickson, and David R. Kelley. “Solo: Doublet Identification in Single-Cell RNA-Seq via Semi-Supervised Deep Learning.” Cell Systems 11, no. 1 (2020): 95-101.e5. https://doi.org/10.1016/j.cels.2020.05.010.
</details>

- <a name="souporcell">[souporcell](https://github.com/wheaton5/souporcell)</a> - variant-based deconvolution of donors in scRNA-seq data. Clustering problem of cells x variant (number of reads supporting each allele), fit a mixture model with the cluster centers represented as the alternate allele fraction for each locus in the cluster. A deterministic annealing variant of the expectation maximization algorithm. Doublet identification by modeling alleles from beta-binomial distribution. Outperforms vireo and scSplit in simulated and experimental data. <details>
    <summary>Paper</summary>
    Heaton, Haynes, Arthur M. Talman, Andrew Knights, et al. “Souporcell: Robust Clustering of Single-Cell RNA-Seq Data by Genotype Without Reference Genotypes.” Nature Methods 17, no. 6 (2020): 615–20. https://doi.org/10.1038/s41592-020-0820-1.
</details>

- <a name="celltag">[CellTag](https://github.com/morris-lab/CellTag-Classifier)</a> - genetic barcode-based multiplexing method for creating cell populations with heritable barcodes using 8nt barcodes delivered via lentivirus. Sample mixing and species mixing experiments. <details>
    <summary>Paper</summary>
    Guo, Chuner, Wenjun Kong, Kenji Kamimoto, et al. “CellTag Indexing: Genetic Barcode-Based Sample Multiplexing for Single-Cell Genomics.” Genome Biology 20, no. 1 (2019): 90. https://doi.org/10.1186/s13059-019-1699-y.
</details>

- <a name="doubletdecon">[DoubletDecon](https://github.com/EDePasquale/DoubletDecon)</a> - deconvolution-based method for doublet identification. Identifies synthetic, mixed-species, genetic, and cell-hashing cell doublets. First, clusters the data, defines cluster centroids and creates deconvolution references, deconvolution cell profiles (DCPs). Transcriptionally similar clusters are merged. Synthetic doublets are generated, and cells whose DCP is most similar to the DCP of synthetic doublet clusters are considered putative doublets. These cells are removed and regrouped by their top deconvolution contributions in the recluster step. Putative doublets are returned to the original clusters, remaining are doublets. On mixed-species data - 95% sensitivity and 97% specificity. Performance similar to [Demuxlet](#demuxlet); [Scrublet](#scrublet) and [DoubletFinder](#doubletfinder) vary depending on parameters. Consensus approach performs best, multiple DoubletDecon runs are recommended. <details>
    <summary>Paper</summary>
    DePasquale, Erica A. K., Daniel J. Schnell, Pieter-Jan Van Camp, et al. “DoubletDecon: Deconvoluting Doublets from Single-Cell RNA-Sequencing Data.” Cell Reports 29, no. 6 (2019): 1718-1727.e8. https://doi.org/10.1016/j.celrep.2019.09.082.
</details>

- <a name="demuxem">[DemuxEM](https://github.com/lilab-bcb/demuxEM)</a> - Expectation-Maximization algorithm to detect inter-sample multiplets and assign singlets to their sample of origin. Input: a vector of hashtag UMI counts (a mixture of signal from the nucleus' sample of origin and background hashtag UMIs). Estimates the background distribution based on hashtag UMIs from empty droplets identified by k-means clustering with k = 2. Low UMI samples (<10 UMIs) are left unassigned. Assignments are robust to changes in the definition of background distribution, Dirichlet prior concentration parameter on the samples, and sequencing depth. Tested on male and female cell mixtures, human and mouse mixtures. Excellent agreement with [Demuxlet](#demuxlet). snRNA-seq data, nucleus hashing using DNA-barcoded antibodies does not alter the transcriptome. <details>
    <summary>Paper</summary>
    Gaublomme, Jellert T., Bo Li, Cristin McCabe, et al. “Nuclei Multiplexing with Barcoded Antibodies for Single-Nucleus Genomics.” Nature Communications 10, no. 1 (2019): 2907. https://doi.org/10.1038/s41467-019-10756-2.
</details>

- <a name="multi-seq">[MULTI-seq](https://github.com/chris-mcginnis-ucsf/MULTI-seq)</a> - sample multiplexing using lipid-tagged indices for single-cell and single-nucleus RNA-seq. Minimal sample processing preserving viability and gene expression. Improves doublet classification, multiplet detection in PDXs. <details>
    <summary>Paper</summary>
    McGinnis, Christopher S., David M. Patterson, Juliane Winkler, et al. “MULTI-seq: Sample Multiplexing for Single-Cell RNA Sequencing Using Lipid-Tagged Indices.” Nature Methods 16, no. 7 (2019): 619–26. https://doi.org/10.1038/s41592-019-0433-8.
</details>

- Multiplexing scRNA-seq by transient transfection of short barcoding oligos (SBOs, sample barcode and a poly-A sequence). Tested on species mixing experiment, perfect performance. Time-resolved expression profiles of drug perturbations. <details>
    <summary>Paper</summary>
    Shin, Dongju, Wookjae Lee, Ji Hyun Lee, and Duhee Bang. “Multiplexed Single-Cell RNA-Seq via Transient Barcoding for Simultaneous Expression Profiling of Various Drug Perturbations.” Science Advances 5, no. 5 (2019): eaav2249. https://doi.org/10.1126/sciadv.aav2249.
</details>

- <a name="doubletfinder">[DoubletFinder](https://github.com/chris-mcginnis-ucsf/DoubletFinder)</a> - doublet detection using gene expression data. Simulates artificial doublets, incorporate them into existing scRNA-seq data. Integrates with [Seurat](#seurat) (Figure 1). Three input parameters (the expected number of doublets, the number of artificial doublets pN, the neighborhood size pK), need to be tailored to data with different number of cell types and magnitudes of transcriptional heterogeneity. Bimodality Coefficient maximization to select pK. Benchmarked against ground-truth scRNA-seq datasets. Not optimal for homogeneous data. <details>
    <summary>Paper</summary>
    McGinnis, Christopher S., Lyndsay M. Murrow, and Zev J. Gartner. “DoubletFinder: Doublet Detection in Single-Cell RNA Sequencing Data Using Artificial Nearest Neighbors.” Cell Systems 8, no. 4 (2019): 329-337.e4. https://doi.org/10.1016/j.cels.2019.03.003.
</details>

- <a name="scrublet">[Scrublet](https://github.com/AllonKleinLab/scrublet)</a> - multiplet (doublet) prediction using simulated multiplets from the data and building a nearest neighbor classifier. "Embedded" (clustered separately) and "neotypic" (clustered with real cells) multiplets. Table 1 - experimental methods for multiplet detection. Tested on simulated ([Splatter](#splatter) R package) and three experimental datasets with ground truth (a mixture of human (HEK293T) and mouse (NIH3T3) cells [10x genomics](https://support.10xgenomics.com/single-cell-gene-expression/datasets/2.1.0/hgmm_12k), peripheral blood from multiple individuals [demuxlet](https://github.com/yelabucsf/demuxlet_paper_code), peripheral blood at different concentrations [4k](https://support.10xgenomics.com/single-cell-gene-expression/datasets/2.1.0/pbmc4k) and [8k](https://support.10xgenomics.com/single-cell-gene-expression/datasets/2.1.0/pbmc8k)). Incorporated in [SPRING](https://kleintools.hms.harvard.edu/tools/spring.html), a tool for KNN building using gene x cell matrix. <details>
    <summary>Paper</summary>
    Wolock, Samuel L., Romain Lopez, and Allon M. Klein. “Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data.” Cell Systems 8, no. 4 (2019): 281-291.e9. https://doi.org/10.1016/j.cels.2018.11.005.
</details>

- **Cell Hashing** - sample multiplexing and doublet detection using oligo-tagged antibodies (hashtags, HTOs) against ubiquitously expressed surface proteins (CITE-seq-based). Samples are labeled, pooled, and demultiplexed by HTO counts (negative binomial background model), enabling identification of cross-sample multiplets, super-loading of droplet systems, and recovery of low-RNA cells from ambient RNA. Demonstrated on PBMCs from eight donors (10x Genomics), validated by genotype-based [demuxlet](#demuxlet). Demultiplexing implemented in [Seurat](https://github.com/satijalab/seurat). Data: GSE108313. [Protocols](https://www.cite-seq.com). <details>
    <summary>Paper</summary>
    Stoeckius, Marlon, Shiwei Zheng, Brian Houck-Loomis, et al. “Cell Hashing with Barcoded Antibodies Enables Multiplexing and Doublet Detection for Single Cell Genomics.” Genome Biology 19, no. 1 (2018): 224. https://doi.org/10.1186/s13059-018-1603-1.
</details>

- <a name="demuxlet">[demuxlet](https://github.com/statgen/demuxlet)</a> - doublet detection based on genetic variation. Applicable to multiplex sequencing of different individuals (recommended when samples have distinct genotypes), enables super-loading. 50SNPs are sufficient to assign singlets and doublets. A statistical model evaluating the likelihood of observing RNA-seq reads overlapping a set of SNPs from each cell-containing droplet. <details>
    <summary>Paper</summary>
    Kang, Hyun Min, Meena Subramaniam, Sasha Targ, Michelle Nguyen, Lenka Maliskova, Elizabeth McCarthy, Eunice Wan, et al. “Multiplexed Droplet Single-Cell RNA-Sequencing Using Natural Genetic Variation.” Nature Biotechnology 36, no. 1 (January 2018): 89–94. https://doi.org/10.1038/nbt.4042.
</details>

## Normalization

- Overdispersion in scRNA-seq data. Poisson cannot capture other biological variability, especially for highly expressed genes. Gene overdispersion varies as a function of abundance. Negative binomial performs best. [Code](https://github.com/saketkc/scRNA_NB_comparison). <details>
    <summary>Paper</summary>
    Choudhary, Saket, and Rahul Satija. “Comparison and Evaluation of Statistical Error Models for scRNA-Seq.” Genome Biology 23, no. 1 (2022): 27. https://doi.org/10.1186/s13059-021-02584-9.
</details>

- <a name="sctransform">[sctransform](https://cran.r-project.org/web/packages/sctransform/)</a> - using the Pearson residuals from regularized negative binomial regression where sequencing depth is utilized as a covariate to remove technical artifacts. Interfaces with [Seurat](#seurat). <details>
    <summary>Paper</summary>
    Hafemeister, Christoph, and Rahul Satija. “Normalization and Variance Stabilization of Single-Cell RNA-Seq Data Using Regularized Negative Binomial Regression.” Genome Biology 20, no. 1 (2019): 296. https://doi.org/10.1186/s13059-019-1874-1.
</details>

- <a name="scnorm">[SCnorm](https://www.biostat.wisc.edu/~kendzior/SCNORM/)</a> - normalization for single-cell data. Quantile regression to estimate the dependence of transcript expression on sequencing depth for every gene. Genes with similar dependence are then grouped, and a second quantile regression is used to estimate scale factors within each group. Within-group adjustment for sequencing depth is then performed using the estimated scale factors to provide normalized estimates of expression. Good statistical methods description. <details>
    <summary>Paper</summary>
    Bacher, Rhonda, Li-Fang Chu, Ning Leng, et al. “SCnorm: Robust Normalization of Single-Cell RNA-Seq Data.” Nature Methods 14, no. 6 (2017): 584–86. https://doi.org/10.1038/nmeth.4263.
</details>

- Review of scRNA-seq normalization methods. Noise, sparsity. Cell- and gene-specific effects. Bulk RNA-seq normalization methods do not work well. Overview of RPKM, TPM, TMM, DESeq normalizations. Spike-in based normalization methods. <details>
    <summary>Paper</summary>
    Vallejos, Catalina A., Davide Risso, Antonio Scialdone, Sandrine Dudoit, and John C. Marioni. “Normalizing Single-Cell RNA Sequencing Data: Challenges and Opportunities.” Nature Methods 14, no. 6 (2017): 565–71. https://doi.org/10.1038/nmeth.4292.
</details>

- <a name="census">[Census](https://github.com/cole-trapnell-lab/monocle-release)</a> - converting scRNA-seq relative expression levels into relative transcript counts without the need for experimental spike-in controls or UMIs. Differential splicing analysis. Part of the [Monocle 2](#monocle-2) suite. <details>
    <summary>Paper</summary>
    Qiu, Xiaojie, Andrew Hill, Jonathan Packer, Dejun Lin, Yi-An Ma, and Cole Trapnell. “Single-Cell mRNA Quantification and Differential Analysis with Census.” Nature Methods 14, no. 3 (2017): 309–15. https://doi.org/10.1038/nmeth.4150.
</details>

- <a name="grm">[GRM](http://wanglab.ucsd.edu/star/GRM)</a> - normalization and noise reduction of scRNA-seq data using spike-in ERCC controls. Gamma regression model fitted between log-transformed read counts (FPKM, RPKM, TPM) and known ERCC concentrations (polynomial of degree 1-4, maximum likelihood), then used to predict de-noised molecular concentrations of genes in each cell. Reduces technical noise (CV^2 of ERCCs reduced by 70% on average) and improves clustering of mouse lung cells by developmental stage. Outperforms FPKM, TMM, and FQ normalization. R implementation. <details>
    <summary>Paper</summary>
    Ding, Bo, Lina Zheng, Yun Zhu, et al. “Normalization and Noise Reduction for Single Cell RNA-Seq Experiments.” Bioinformatics 31, no. 13 (2015): 2225–27. https://doi.org/10.1093/bioinformatics/btv122.
</details>

- Quantification of sampling noise and global cell-to-cell variation in sequencing efficiency. Three noise models. 4-bases-long UMIs are sufficient for transcript quantification, improve CV. Negative binomial component of expressed genes. Statistics of transcript counting from UMIs, negative binomial distribution, noise models. <details>
    <summary>Paper</summary>
    Grün, Dominic, Lennart Kester, and Alexander van Oudenaarden. “Validation of Noise Models for Single-Cell Transcriptomics.” Nature Methods 11, no. 6 (2014): 637–40. https://doi.org/10.1038/nmeth.2930.
</details>

- Technical noise in scRNA-seq experiments. Technical vs. biological noise. Spike-ins to estimate technical noise, can be approximated with Poisson distribution. Distinguishing technical and biological noise to detect highly variable genes. <details>
    <summary>Paper</summary>
    Brennecke, Philip, Simon Anders, Jong Kyoung Kim, et al. “Accounting for Technical Noise in Single-Cell RNA-Seq Experiments.” Nature Methods 10, no. 11 (2013): 1093–95. https://doi.org/10.1038/nmeth.2645.
</details>

- Review of assumptions in global gene expression analysis (microarrays, RNA-seq, NanoString). Standard normalization assumes cells produce similar amounts of RNA, which fails under transcriptional amplification (e.g., high c-Myc cells have 2-3 times more total RNA), leading to erroneous interpretation. Recommends spike-in RNA standards (ERCC), added in proportion to the number of cells, and normalization to cell number (loess regression on spike-ins) as the default for expression experiments. Data: GSE40784. <details>
    <summary>Paper</summary>
    Lovén, Jakob, David A. Orlando, Alla A. Sigova, et al. “Revisiting Global Gene Expression Analysis.” Cell 151, no. 3 (2012): 476–82. https://doi.org/10.1016/j.cell.2012.10.012.
</details>

## Integration, Batch correction

- [Evaluation of 10 single-cell data integration methods and 4 preprocessing combinations](https://github.com/theislab/scib) on 77 batches of gene expression, chromatin accessibility, and simulated data (Table 1) in 9 integration tasks using 14 evaluation metrics. [BBKNN](#bbknn), [Scanorama](#scanorama), [scVI](#scvi) perform well on complex tasks, [Seurat](#seurat) performs well on simpler tasks but may eliminate biological signal. The use of [Seurat v3](#seurat-v3) and Harmony is appropriate for simple integration tasks with distinct batch and biological structure. Batch in ATAC-seq is the most difficult to remove. Jupyter notebooks for full reproducibility. <details>
    <summary>Paper</summary>
    Luecken, Malte D., M. Büttner, K. Chaichoompu, et al. “Benchmarking Atlas-Level Data Integration in Single-Cell Genomics.” Nature Methods 19, no. 1 (2022): 41–50. https://doi.org/10.1038/s41592-021-01336-8.
</details>

- [Benchmark of 14 methods for scRNA-seq batch correction](https://github.com/JinmiaoChenLab/Batch-effect-removal-benchmarking). Using five scenarios: different technologies and same cells, non-identical cell types, multiple batches, big data, simulated data. Four benchmarking metrics. Harmony (fast), [LIGER](#liger), and [Seurat 3](#seurat-v3) perform well overall. For differential expression, ComBat, limma, [MNN](#mnn) Correct perform well. Detailed description of 9 datasets and download links. [Data and scripts](https://github.com/JinmiaoChenLab/Batch-effect-removal-benchmarking). <details>
    <summary>Paper</summary>
    Tran, Hoa Thi Nhu, Kok Siong Ang, Marion Chevrier, et al. “A Benchmark of Batch-Effect Correction Methods for Single-Cell RNA Sequencing Data.” Genome Biology 21, no. 1 (2020): 12. https://doi.org/10.1186/s13059-019-1850-9.
</details>

- <a name="cellanova">[CellANOVA](https://github.com/Janezjz/cellanova)</a> (cell state space analysis of variance) - scRNA-seq data integration. Statistical model to separate unwanted and biological variation. Operates on top of existing integration methods (Harmony, [Seurat](#seurat)). Requires a control-pool set of samples, a set of samples whereby variation beyond what is preserved by the existing integration are not of interest to the study. Used to estimate a latent linear space that captures cell- and gene-specific unwanted batch variations. Tested on 4 experimental designs (case-control, longitudinal, irregular block design, scRNA and snRNA integration). Outperforms Seurat, Harmony, [LIGER](#liger), Symphony integration, as judged by local inverse Simpson’s index (LISI). Python implementation. <details>
    <summary>Paper</summary>
    Zhang, Zhaojun, Divij Mathew, Tristan L. Lim, et al. “Recovery of Biological Signals Lost in Single-Cell Batch Integration with CellANOVA.” Nature Biotechnology 43, no. 11 (2025): 1861–77. https://doi.org/10.1038/s41587-024-02463-1.
</details>

- <a name="smai">[SMAI](https://github.com/rongstat/SMAI)</a> - spectral manifold alignment and inference framework for alignment of single-cell sequencing data. Includes SMAI-test of (partial) alignability against the null hypothesis that two single-cell datasets are alignable up to some similarity transformation, that is, combinations of scaling, translation, and rotation. SMAI-align incorporates a high-dimensional shuffled Procrustes analysis, which iteratively searches for the sample correspondence and the best similarity transformation that minimizes the discrepancy between the intrinsic low-dimensional signal structures of the datasets. References that current integration methods distort the biology. Compared with [Seurat](#seurat), [LIGER](#liger), Harmony, fastMNN, [Scanorama](#scanorama), evaluated on integration of diverse tissues, technologies, 13 integration tasks. Assessment of false positives in differential expression, outperforms all methods. R implementation, works on Seurat objects, [tutorial](https://rongstat.github.io/SMAI_guide.io/SMAI-tutorial.html). <details>
    <summary>Paper</summary>
    Ma, Rong, Eric D. Sun, David Donoho, and James Zou. “Principled and Interpretable Alignability Testing and Integration of Single-Cell Data.” Proceedings of the National Academy of Sciences 121, no. 10 (2024): e2313719121. https://doi.org/10.1073/pnas.2313719121.
</details>

- <a name="cellhint">[cellHint](https://github.com/Teichlab/cellhint)</a> - A tool for semi-automatic cell type harmonization and integration. <details>
    <summary>Paper</summary>
    Xu, Chuan, Martin Prete, Simone Webb, et al. “Automatic Cell-Type Harmonization and Integration Across Human Cell Atlas Datasets.” Cell 186, no. 26 (2023): 5876-5891.e20. https://doi.org/10.1016/j.cell.2023.11.026.
</details>

- <a name="ocat">[OCAT](https://github.com/bowang-lab/OCAT)</a> (One Cell At a Time) - a graph-based method that sparsely encodes single-cell gene expression to integrate data from multiple sources without most variable genes. Idea of the "ghost" cell set. Allows for downstream analysis (cell inference, feature gene selection, trajectory and pseudotime inference). Fast and highly memory efficient. Python. <details>
    <summary>Paper</summary>
    Wang, Chloe X., Lin Zhang, and Bo Wang. “One Cell At a Time (OCAT): A Unified Framework to Integrate and Analyze Single-Cell RNA-Seq Data.” Genome Biology 23, no. 1 (2022): 102. https://doi.org/10.1186/s13059-022-02659-1.
</details>

- <a name="mira">[MIRA](https://github.com/cistrome/MIRA)</a> - scRNA-seq and scATAC-seq multiomics integration. Topic modeling (variational autoencoder) of cell states and regulatory potential modeling (linear integration) of individual gene loci. Local chromatin accessibility-influenced transcriptional expression (LITE) genes, and nonlocal (NITE) genes. Biology of hair follicle differentiation, pseudotime trajectory analysis. Python. <details>
    <summary>Paper</summary>
    Lynch, Allen W., Christina V. Theodoris, Henry W. Long, Myles Brown, X. Shirley Liu, and Clifford A. Meyer. “MIRA: Joint Regulatory Modeling of Multimodal Expression and Chromatin Accessibility in Single Cells.” Nature Methods 19, no. 9 (2022): 1097–108. https://doi.org/10.1038/s41592-022-01595-z.
</details>

- <a name="mojitoo">[MOJITOO](https://github.com/CostaLab/MOJITOO)</a> (Multi-mOdal Joint IntegraTion of cOmpOnents) - a single cell multi-modal integration method (does not require shared features, e.g., genes), uses canonical correlation analysis. Introduction of two main frameworks: metric learning (WNN, Schema) and latent variable learning ([MOFA](#mofa2), [scAI](#scai), totalVI, [LIGER](#liger)). Benchmarked against them on bi- and trimodal data (RNA, protein, ATAC). R implementation, compatible with [Seurat](#seurat), Signac. <details>
    <summary>Paper</summary>
    Cheng, Mingbo, Zhijian Li, and Ivan G. Costa. “MOJITOO: A Fast and Universal Method for Integration of Multimodal Single-Cell Data.” Bioinformatics 38, no. supplement 1 (2022): i282–i289. https://doi.org/10.1093/bioinformatics/btac220.
</details>

- <a name="cardec">[CarDEC](https://github.com/jlakkis/CarDEC)</a> - Count adapted regularized Deep Embedded Clustering, a joint deep learning model that simultaneously clusters, denoises, corrects for multiple batch effects in gene expression space (Figure 1). Outperforms [scVI](#scvi), [DCA](#dca), [MNN](#mnn), scDeepCluster. Separately treats highly and lowly variable genes. Improves integration of omics generated by multiple technologies, pseudotime reconstruction. <details>
    <summary>Paper</summary>
    Lakkis, Justin, David Wang, Yuanchao Zhang, et al. “A Joint Deep Learning Model Enables Simultaneous Batch Effect Correction, Denoising, and Clustering in Single-Cell Transcriptomics.” Genome Research 31, no. 10 (2021): 1753–66. https://doi.org/10.1101/gr.271874.120.
</details>

- <a name="scetm">[scETM](https://github.com/hui2000ji/scETM)</a> - single-cell Embedded Topic Model for clustering and integration. A generative topic modeling that simultaneously learns the encoder network parameters and interpretable gene embeddings, topic embeddings, and batch effect linear intercepts from scRNA-seq data. Tri-factoring gene matrix into cell-by-topics, topics-by-embeddings, and embeddings by genes (Figure 1). Compared with [scVI](#scvi), scVI-LD, [Seurat](#seurat), scVAE-GM, [Scanorama](#scanorama), Harmony, [Liger](#liger) on six published datasets. Harmony and Seurat perform OK, LIGER overcorrects. Insensitive to doublets. Demo of pathway enrichment analysis on topics. Methods - softmax to impute dropouts, LDA description as it relates to transcriptomics, 2-layer neural network for parameter inference. Implemented in PyTorch, integrated with [scanpy](#scanpy) and tensorboard. Based on [ETM](https://github.com/adjidieng/ETM) - topic modeling in embedding spaces. <details>
    <summary>Paper</summary>
    Zhao, Yifan, Huiyu Cai, Zuobai Zhang, Jian Tang, and Yue Li. “Learning Interpretable Cellular and Gene Signature Embeddings from Single-Cell Transcriptomic Data.” Nature Communications 12, no. 1 (2021): 5261. https://doi.org/10.1038/s41467-021-25534-2.
</details>

- <a name="rpci">[RPCI](https://github.com/bioinfoDZ/RISC)</a> (Reference Principal Component Integration) - R package RISC for integration of scRNA-seq data using the gene eigenvectors from a reference dataset as a single reference space. Compared with CCA, shared cell type-based strategies. Tested on simulated and experimental datasets against 11 other integration approaches ([Scanorama](#scanorama), Harmony, fastMNN, Anchor, among others) using four metrics (kBET scores, LISI, ARI, SW). Robust when using two and more datasets (e.g., timecourse). Scanorama generally ranks second. [Code to reproduce the paper](https://codeocean.com/capsule/9098032/tree/v1). <details>
    <summary>Paper</summary>
    Liu, Yang, Tao Wang, Bin Zhou, and Deyou Zheng. “Robust Integration of Multiple Single-Cell RNA Sequencing Datasets Using a Single Reference Space.” Nature Biotechnology, March 25, 2021. https://doi.org/10.1038/s41587-021-00859-x.
</details>

- <a name="mofa2">[MOFA2](https://github.com/bioFAM/MOFA2)</a> - Multi-Omics Factor Analysis v2 (MOFA+), a statistical framework for the integration of single-cell multi-modal data. Reconstructs a low-dimensional representation of the data using variational inference (a stochastic variant parallelizable on GPU, 20-fold speed increase). Supports sparsity constraints, allowing to jointly model variation across multiple sample groups and data modalities. Infers K latent factors with associated feature weight matrices (per data modality, Figure 1a) that can be used for clustering, trajectory inference, variance decomposition etc. Input - multiple datasets measuring non-overlapping modalities, cells grouped by experiments, batches, or conditions. Python and R implementation. <details>
    <summary>Paper</summary>
    Argelaguet, Ricard, Damien Arnol, Danila Bredikhin, Yonatan Deloro, Britta Velten, John C. Marioni, and Oliver Stegle. “MOFA+: A Statistical Framework for Comprehensive Integration of Multi-Modal Single-Cell Data.” Genome Biology 21, no. 1 (December 2020): 111. https://doi.org/10.1186/s13059-020-02015-1.
</details>

- <a name="scai">[scAI](https://github.com/sqjin/scAI)</a> - integrative analysis of scRNA-seq and scATAC-seq or scMethylation data measured from the same cells (in contrast to different measures sampled from the same cell population). Overview of multi-omics single-cell technologies, methods for data integration in bulk and single-cell samples (MATCHER, [Seurat](#seurat), [LIGER](#liger)), sparsity (scATAC-seq is \~99% sparse and nearly binary). Deconvolution of both single-cell matrices into gene loading and locus loading matrices and a cell loading matrix, in which factors K correspond to loadings of gene, locus, and cell in the K-dimensional space. A strategy to reduce over-aggregation. Cell subpopulations identified by Leiden clustering of the cell loading matrix. Visualization of the low-rank matrices with Sammon mapping. Multi-omics simulation using MOSim, eight scenarios of simulated data, AUROC and Normalized Mutual Information (NMI) assessment of matrix reconstruction quality. Compared with [MOFA](#mofa2), Seurat, LIGER. Tested on 8837 mammalian kidney cells scRNA-seq and scATAC-seq data, 77 mouse ESCs scRNA-seq and scMethylation data. <details>
    <summary>Paper</summary>
    Jin, Suoqin, Lihua Zhang, and Qing Nie. “scAI: An Unsupervised Approach for the Integrative Analysis of Parallel Single-Cell Transcriptomic and Epigenomic Profiles.” Genome Biology 21, no. 1 (2020): 25. https://doi.org/10.1186/s13059-020-1932-8.
</details>

- <a name="unioncom">[UnionCom](https://github.com/caokai1073/UnionCom)</a> - integration of multi-omics single-cell data using unsupervised topological alignment. Based on GUMA (generalized unsupervised manifold alignment) algorithm. Three steps: 1) embedding each single-cell dataset into the geometric distance matrix; 2) aligning distance matrices; 3) projecting unmatched features onto common embedding space. Tested on simulated and experimental data (sc-GEM, scNMT). Neighborhood overlap metric for testing, outperforms [Seurat](#seurat), MMD-MA, [scAlign](#scalign). <details>
    <summary>Paper</summary>
    Cao, Kai, Xiangqi Bai, Yiguang Hong, and Lin Wan. “Unsupervised Topological Alignment for Single-Cell Multi-Omics Integration.” Bioinformatics 36, no. supplement 1 (2020): i48–i56. https://doi.org/10.1093/bioinformatics/btaa443.
</details>

- <a name="icellr">[iCellR](https://cran.r-project.org/web/packages/iCellR/index.html)</a> - interactive R package to work with single-cell data (scRNA-seq, scVDJ-seq, CITE-seq), including batch correction. Combined Coverage Correction Alignment (CCCA) and Combined Principal Component Alignment (CPCA). CCCA - PCA into 30 dimensions, for each cell, take k=10 nearest neighbors, average gene expression, thus imputing the adjusted matrix. CPCA skips imputation, instead PCs themselves get averaged. Similar performance. Tested on nine PBMC datasets provided by the Broad institute to test batch effect. Outperforms [MAGIC](#magic). [Data in text and .rda formats](https://genome.med.nyu.edu/results/external/iCellR/data/). [GitHub](https://github.com/rezakj/iCellR). <details>
    <summary>Paper</summary>
    Khodadadi-Jamayran, Alireza, Joseph Pucella, Hua Zhou, et al. “iCellR: Combined Coverage Correction and Principal Component Alignment for Batch Alignment in Single-Cell Sequencing Analysis.” Preprint, bioRxiv, April 1, 2020. https://doi.org/10.1101/2020.03.31.019109.
</details>

- <a name="bbknn">[BBKNN](https://github.com/Teichlab/bbknn)</a> (batch balanced k nearest neighbours) - batch correction for scRNA-seq data. Neighborhood graphs, balanced across all batches of the data, separately for each batch, that are merged. Main assumption (as in mnnCorrect) - at least some cells of the same type exist across batches. Preserves data structure allowing subsequent embedding, trajectory reconstruction. Python, compatible with [SCANPY](#scanpy), very fast. <details>
    <summary>Paper</summary>
    Polański, Krzysztof, Matthew D. Young, Zhichao Miao, Kerstin B. Meyer, Sarah A. Teichmann, and Jong-Eun Park. “BBKNN: Fast Batch Alignment of Single Cell Transcriptomes.” Bioinformatics 36, no. 3 (2020): 964–65. https://doi.org/10.1093/bioinformatics/btz625.
</details>

- <a name="cellharmony">[cellHarmony](https://github.com/AltAnalyze/cellHarmony-Align)</a> - a Python 2.7 package for integration and comparison of scRNA-seq datasets, a part of [AltAnalyze](http://www.altanalyze.org/) workflow for RNA-Seq gene, splicing and pathway analysis. Uses a community clustering to produce a network graph and define communities in both the reference and query datasets, and alignment (label projection) strategy. Table 1 - comparison with other joint alignment and label projection methods. Differential expression using empirical Bayes moderated t-test and FDR, global, local, and co-regulated comparisons. Tested on several datasets, improves similarity to the author-defined ground truth. Support for 10x Genomics data format. <details>
    <summary>Paper</summary>
    DePasquale, Erica A. K., Daniel Schnell, Phillip Dexheimer, et al. “cellHarmony: Cell-Level Matching and Holistic Comparison of Single-Cell Transcriptomes.” Nucleic Acids Research 47, no. 21 (2019): e138. https://doi.org/10.1093/nar/gkz789.
</details>

- <a name="scalign">[scAlign](https://bioconductor.org/packages/scAlign/)</a> - a deep learning method for alignment and integration of scRNA-seq datasets. Bidirectional mapping via a low-dimensional space. Can perform unsupervised, semi-supervised, and supervised (by cell type labels) integration. Outperforms [scVI](#scvi), [MNN](#mnn), [scmap](#scmap), MINT, [scMERGE](#scmerge), [Scanorama](#scanorama), [Seurat](#seurat) (the latter two perform well). [GitHub](https://github.com/quon-titative-biology/scAlign), [Bioconductor R package](https://bioconductor.org/packages/scAlign/). <details>
    <summary>Paper</summary>
    Johansen, Nelson, and Gerald Quon. “scAlign: A Tool for Alignment, Integration, and Rare Cell Identification from scRNA-Seq Data.” Genome Biology 20, no. 1 (December 2019): 166. https://doi.org/10.1186/s13059-019-1766-4.
</details>

- <a name="bermuda">[BERMUDA](https://github.com/txWang/BERMUDA)</a> - Batch Effect ReMoval Using Deep Autoencoders, for scRNA-seq data. Requires batches to share at least one common cell type. Five step framework: 1) preprocessing, 2) clustering of cells in each batch individually, 3) identifying similar cell clusters across different batches, 4) removing batch effect by training an autoencoder, 5) further analysis of batch-corrected data. Tested on simulated ([splatter](#splatter)) and experimental (10X genomics) data. <details>
    <summary>Paper</summary>
    Wang, Tongxin, Travis S. Johnson, Wei Shao, et al. “BERMUDA: A Novel Deep Transfer Learning Method for Single-Cell RNA Sequencing Batch Correction Reveals Hidden High-Resolution Cellular Subtypes.” Genome Biology 20, no. 1 (2019): 165. https://doi.org/10.1186/s13059-019-1764-6.
</details>

- <a name="harmony-pytorch">[harmony-pytorch](https://github.com/lilab-bcb/harmony-pytorch)</a> - Pytorch implementation of Harmony algorithm on single-cell sequencing data integration. <details>
    <summary>Paper</summary>
    Korsunsky, Ilya, Nghia Millard, Jean Fan, et al. “Fast, Sensitive and Accurate Integration of Single-Cell Data with Harmony.” Nature Methods 16, no. 12 (2019): 1289–96. https://doi.org/10.1038/s41592-019-0619-0.
</details>

- <a name="conos">[conos](https://github.com/hms-dbmi/conos)</a> - joint analysis of scRNA-seq datasets through inter-sample mapping (mutual nearest-neighbor mapping) and constructing a joint graph. [Analysis scripts](http://pklab.med.harvard.edu/peterk/conos/). [Seurat](#seurat) or pagoda2 for data preprocessing, selection of hypervariable genes, initial clustering (KNN, or dimensionality reduction), then joint clustering. R package. <details>
    <summary>Paper</summary>
    Barkas, Nikolas, Viktor Petukhov, Daria Nikolaeva, et al. “Joint Analysis of Heterogeneous Single-Cell RNA-Seq Dataset Collections.” Nature Methods 16, no. 8 (2019): 695–98. https://doi.org/10.1038/s41592-019-0466-z.
</details>

- <a name="scanorama">[Scanorama](http://cb.csail.mit.edu/cb/scanorama/)</a> - Python tool, integrates scRNA-seq datasets, identifies the shared cell types among all pairs of datasets (mutual nearest-neighbors matching in low-dimensional (100 SVD components) space) and uses this info for batch correction and merging. Tested on 26 scRNA-seq datasets, 9 technologies, simulated data. Compared with [Seurat](#seurat)'s CCA, scran [MNN](#mnn). [Links to many public datasets](https://www.nature.com/articles/s41587-019-0113-3#data-availability). <details>
    <summary>Paper</summary>
    Hie, Brian, Bryan Bryson, and Bonnie Berger. “Efficient Integration of Heterogeneous Single-Cell Transcriptomes Using Scanorama.” Nature Biotechnology, May 6, 2019. https://doi.org/10.1038/s41587-019-0113-3.
</details>

- <a name="liger">[LIGER](https://github.com/MacoskoLab/liger)</a> - R package for integrating and analyzing multiple single-cell datasets, across conditions, technologies (scRNA-seq and methylation), or species (human and mouse). Integrative nonnegative matrix factorization (W and H matrices), dataset-specific and shared patterns (metagenes, matrix H). Graphs of factor loadings onto these patterns (shared factor neighborhood graph), then comparing patterns. Alignment and agreement metrics to assess performance, LIGER outperforms [Seurat](#seurat) on agreement. Analysis of published blood cells, brain. [Human/mouse brain data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126836). <details>
    <summary>Paper</summary>
    Welch, Joshua D., Velina Kozareva, Ashley Ferreira, Charles Vanderburg, Carly Martin, and Evan Z. Macosko. “Single-Cell Multi-Omic Integration Compares and Contrasts Features of Brain Cell Identity.” Cell 177, no. 7 (2019): 1873-1887.e17. https://doi.org/10.1016/j.cell.2019.05.006.
</details>

- <a name="scmerge">[scMerge](https://github.com/SydneyBioX/scMerge/)</a> - R package for batch effect removal and normalization of multiple scRNA-seq datasets. fastRUVIII batch removal method. Tested on 14 datasets, compared with scran, [MNN](#mnn), ComBat, [Seurat](#seurat), [ZINB-WaVE](#zinb-wave) using Silhouette, ARI - better separation of clusters, pseudotime reconstruction. <details>
    <summary>Paper</summary>
    Lin, Yingxin, Shila Ghazanfar, Kevin Y. X. Wang, et al. “scMerge Leverages Factor Analysis, Stable Expression, and Pseudoreplication to Merge Multiple Single-Cell RNA-Seq Datasets.” Proceedings of the National Academy of Sciences 116, no. 20 (2019): 9775–84. https://doi.org/10.1073/pnas.1820006116.
</details>

- Assessment of missing data and technical variability in scRNA-seq using 15 public datasets, including three with matched bulk RNA-seq. Proportion of zeros varies widely across cells and studies (detection rate <1% to 65%). More zeros than expected, especially for lowly expressed genes; detection probability varies from cell to cell (missing not at random). Detection rate is a major source of cell-to-cell variation (correlates with principal components), and batch effects can drive it, leading to false discovery of new cell groups. Biological conditions often confounded with batches. Recommends biological replicates randomized across sequencing runs and lanes. [Code](https://github.com/stephaniehicks/scBatchPaper). <details>
    <summary>Paper</summary>
    Hicks, Stephanie C., F. William Townes, Mingxiang Teng, and Rafael A. Irizarry. “Missing Data and Technical Variability in Single-Cell RNA-Sequencing Experiments.” Biostatistics 19, no. 4 (2018): 562–78. https://doi.org/10.1093/biostatistics/kxx053.
</details>

- <a name="mnn">[MNN](https://bioconductor.org/packages/scran/)</a> - mutual nearest neighbors method for single-cell batch correction. Assumptions: MNN exist between batches, batch is orthogonal to the biology. Cosine normalization, Euclidean distance, a pair-specific batch-correction vector as a vector difference between the expression profiles of the paired cells using selected genes of interest and hypervariable genes. Supplementary note 5 - algorithm. mnnCorrect function in the [scran](https://bioconductor.org/packages/scran/) package. [Code for paper](https://github.com/MarioniLab/MNN2017/). Also implemented in the [batchelor](https://bioconductor.org/packages/batchelor/) package - single-cell batch correction methods, by Aaron Lun. <details>
    <summary>Paper</summary>
    Haghverdi, Laleh, Aaron T. L. Lun, Michael D. Morgan, and John C. Marioni. “Batch Effects in Single-Cell RNA-Sequencing Data Are Corrected by Matching Mutual Nearest Neighbors.” Nature Biotechnology 36, no. 5 (2018): 421–27. https://doi.org/10.1038/nbt.4091.
</details>

- Integration of multiple scRNA-seq datasets across conditions, technologies, and species, analogous to batch effect removal. Canonical Correlation Analysis (CCA) learns a shared gene correlation structure that is conserved between the datasets. Good methods description. Implemented in the [Seurat](https://cran.r-project.org/web/packages/Seurat/index.html) package (v2). <details>
    <summary>Paper</summary>
    Butler, Andrew, Paul Hoffman, Peter Smibert, Efthymia Papalexi, and Rahul Satija. “Integrating Single-Cell Transcriptomic Data Across Different Conditions, Technologies, and Species.” Nature Biotechnology 36, no. 5 (2018): 411–20. https://doi.org/10.1038/nbt.4096.
</details>

- <a name="sclvm">[scLVM](https://github.com/PMBio/scLVM)</a> - a modelling framework for single-cell RNA-seq data that can be used to dissect the observed heterogeneity into different sources and remove the variation explained by latent variables. Can correct for the cell cycle effect. Applied to naive T cells differentiating into TH2 cells. [f-scLVM](https://github.com/bioFAM/slalom) - factorial single-cell latent variable model guided by pathway annotations to infer interpretable factors behind heterogeneity. PCA components are annotated by correlated genes and their enrichment in pathways. Decomposition of the original gene expression matrix to a sum of annotated, unannotated, and confounding components. Applied to their own naive T to TH2 cells, mESCs, reanalyzed 3005 neuronal cells. Simulated data. <details>
    <summary>Paper</summary>
    Buettner, Florian, Naruemon Pratanwanich, Davis J. McCarthy, John C. Marioni, and Oliver Stegle. “f-scLVM: Scalable and Versatile Factor Analysis for Single-Cell RNA-Seq.” Genome Biology 18, no. 1 (2017): 212. https://doi.org/10.1186/s13059-017-1334-8.

    Buettner, Florian, Kedar N. Natarajan, F. Paolo Casale, et al. “Computational Analysis of Cell-to-Cell Heterogeneity in Single-Cell RNA-Sequencing Data Reveals Hidden Subpopulations of Cells.” Nature Biotechnology 33, no. 2 (2015): 155–60. https://doi.org/10.1038/nbt.3102.
</details>

- <a name="seurat-v3">[Seurat v.3](https://satijalab.org/seurat/)</a> - integration of multiple scRNA-seq and other single-cell omics (spatial transcriptomics, scATAC-seq, immunophenotyping), including batch correction. Anchors as reference to harmonize multiple datasets. Canonical Correlation Analysis (CCA) coupled with Mutual Nearest Neighbors ([MNN](#mnn)) to identify shared subpopulations across datasets. CCA to reduce dimensionality, search for MNN in the low-dimensional representation. Shared Nearest Neighbor (SNN) graphs to assess similarity between two cells. Outperforms [scmap](#scmap). Extensive validation on multiple datasets (Human Cell Atlas, [STARmap](#starmap) mouse visual cortex spatial transcriptomics, [Tabula Muris](#tabula-muris), 10X Genomics datasets, others in STAR methods). Data normalization, variable feature selection within- and between datasets, anchor identification using CCA (methods), their scoring, batch correction, label transfer, imputation. Methods correspond to details of each Seurat function. Preprocessing of real single-cell data. [GitHub with code for the paper](https://github.com/satijalab/Integration2019) <details>
    <summary>Paper</summary>
    Stuart, Tim, Andrew Butler, Paul Hoffman, et al. “Comprehensive Integration of Single-Cell Data.” Cell 177, no. 7 (2019): 1888-1902.e21. https://doi.org/10.1016/j.cell.2019.05.031.
</details>

## Imputation

- [Assessment of 18 scRNA-seq imputation methods](https://github.com/Winnie09/imputationBenchmark) (model-based, smooth-based, deep learning, matrix decomposition). Similarity of scRNA- and bulk RNA-seq profiles (Spearman), differential expression ([MAST](#mast) and Wilcoxon), clustering (k-means, Louvain), trajectory reconstruction ([Monocle 2](#monocle-2), [TSCAN](#tscan)), didn't test velocity. scran for normalization. Imputation methods improve correlation with bulk RNA-seq, but have minimal effect on downstream analyses. [MAGIC](#magic), [kNN-smoothing](#knn-smoothing), [SAVER](#saver) perform well overall. [Plate- and droplet-derived scRNA-seq cell line data, Additional File 4](https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-020-02132-x/MediaObjects/13059_2020_2132_MOESM4_ESM.xlsx), [Summary table of the functionality of all imputation methods, Additional File 5](https://static-content.springer.com/esm/art%3A10.1186%2Fs13059-020-02132-x/MediaObjects/13059_2020_2132_MOESM5_ESM.xlsx). <details>
    <summary>Paper</summary>
    Hou, Wenpin, Zhicheng Ji, Hongkai Ji, and Stephanie C. Hicks. “A Systematic Evaluation of Single-Cell RNA-Sequencing Imputation Methods.” Genome Biology 21, no. 1 (2020): 218. https://doi.org/10.1186/s13059-020-02132-x.
</details>

- <a name="scrmd">[scRMD](https://github.com/ChongC1990/scRMD)</a> - dropout imputation in scRNA-seq via robust matrix decomposition into true expression matrix (further decomposed into a matrix of means and gene's random deviation from its mean) minus dropout matrix plus error matrix. A function to estimate the matrix of means and dropouts. Comparison with [MAGIC](#magic), [scImpute](#scimpute). <details>
    <summary>Paper</summary>
    Chen, Chong, Changjing Wu, Linjie Wu, Xiaochen Wang, Minghua Deng, and Ruibin Xi. “scRMD: Imputation for Single Cell RNA-Seq Data via Robust Matrix Decomposition.” Bioinformatics 36, no. 10 (2020): 3156–61. https://doi.org/10.1093/bioinformatics/btaa139.
</details>

- <a name="late">[LATE](https://github.com/audreyqyfu/LATE)</a> - Learning with AuToEncoder to impute scRNA-seq data. `TRANSLATE` (TRANSfer learning with LATE) uses reference (sc)RNA-seq dataset to learn initial parameter estimates. TensorFlow implementation for GPU and CPU. ReLu as an activation function. Various optimization techniques. Comparison with [MAGIC](#magic), [scVI](#scvi), [DCA](#dca), [SAVER](#saver). Links to data. <details>
    <summary>Paper</summary>
    Badsha, Md. Bahadur, Rui Li, Boxiang Liu, et al. “Imputation of Single-Cell Gene Expression with an Autoencoder Neural Network.” Quantitative Biology 8, no. 1 (2020): 78–94. https://doi.org/10.1007/s40484-019-0192-7.
</details>

- <a name="schinter">[scHinter](https://github.com/BMILAB/scHinter)</a> - imputation for small-size scRNA-seq datasets. Three modules: voting-based ensemble distance for learning cell-cell similarity, a SMOTE-based random interpolation module for imputing dropout events, and a hierarchical model for multi-layer random interpolation. [RNA-seq blog](https://www.rna-seqblog.com/schinter-imputing-dropout-events-for-single-cell-rna-seq-data-with-limited-sample-size/). <details>
    <summary>Paper</summary>
    Ye, Pengchao, Wenbin Ye, Congting Ye, et al. “scHinter: Imputing Dropout Events for Single-Cell RNA-Seq Data with Limited Sample Size.” Bioinformatics 36, no. 3 (2020): 789–97. https://doi.org/10.1093/bioinformatics/btz627.
</details>

- <a name="netnmf-sc">[netNMF-sc](https://github.com/raphael-group/netNMF-sc)</a> - scRNA-seq nonnegative matrix factorization for imputation and dimensionality reduction for improved clustering. Uses gene-gene interaction network to constrain W gene matrix on prior knowledge (graph regularized NMF). Added penalization for dropouts. Tested on simulated and experimental data, compared with several imputation and clustering methods. <details>
    <summary>Paper</summary>
    Elyanow, Rebecca, Bianca Dumitrascu, Barbara E. Engelhardt, and Benjamin J. Raphael. “netNMF-sc: Leveraging Gene–Gene Interactions for Imputation and Dimensionality Reduction in Single-Cell Expression Analysis.” Genome Research 30, no. 2 (2020): 195–204. https://doi.org/10.1101/gr.251603.119.
</details>

- <a name="deepimpute">[Deepimpute](https://github.com/lanagarmire/DeepImpute)</a> - scRNA-seq imputation using deep neural networks. Sub-networks, each processes up to 512 genes needed to be imputed. Four layers: Input - dense (ReLU activation) - 20% dropout - output. MSE as loss function. Outperforms [MAGIC](#magic), DrImpute, [ScImpute](#scimpute), [SAVER](#saver), VIPER, and [DCA](#dca) on multiple metrics (PCC, several clustering metrics). Using 9 datasets. <details>
    <summary>Paper</summary>
    Arisdakessian, Cédric, Olivier Poirion, Breck Yunits, Xun Zhu, and Lana X. Garmire. “DeepImpute: An Accurate, Fast, and Scalable Deep Neural Network Method to Impute Single-Cell RNA-Seq Data.” Genome Biology 20, no. 1 (2019): 211. https://doi.org/10.1186/s13059-019-1837-6.
</details>

- <a name="scrabble">[SCRABBLE](https://github.com/tanlabcode/SCRABBLE)</a> - scRNA-seq imputation constraining on bulk RNA-seq data. Matrix regularization optimizing a three-term objective function. Compared with DrImpute, [scImpute](#scimpute), [MAGIC](#magic), VIPER on simulated and real data. [Datasets](https://github.com/tanlabcode/SCRABBLE_PAPER). R and Matlab implementation. <details>
    <summary>Paper</summary>
    Peng, Tao, Qin Zhu, Penghang Yin, and Kai Tan. “SCRABBLE: Single-Cell RNA-Seq Imputation Constrained by Bulk RNA-Seq Data.” Genome Biology 20, no. 1 (2019): 88. https://doi.org/10.1186/s13059-019-1681-8.
</details>

- <a name="saver-x">[SAVER-X](https://github.com/jingshuw/SAVERX)</a> - denoising scRNA-seq data using deep autoencoder with a Bayesian model. Decomposes the variation into three components: 1) predictable, 2) unpredictable, 3) technical noise. Pretrained on the Human Cell Atlas project, 10X Genomics immune cells, allows for human-mouse cross-species learning. Improves clustering and the detection of differential genes. Outperforms downsampling, [MAGIC](#magic), [DCA](#dca), [scImpute](#scimpute). <details>
    <summary>Paper</summary>
    Wang, Jingshu, Divyansh Agarwal, Mo Huang, et al. “Data Denoising with Transfer Learning in Single-Cell Transcriptomics.” Nature Methods 16, no. 9 (2019): 875–78. https://doi.org/10.1038/s41592-019-0537-1.
</details>

- <a name="enhance">[ENHANCE](https://github.com/yanailab/enhance-R)</a>, an algorithm that denoises single-cell RNA-Seq data by first performing nearest-neighbor aggregation and then inferring expression levels from principal components. Variance-stabilizing normalization of the data before PCA. Implements its own simulation procedure for simulating sampling noise. Outperforms [MAGIC](#magic), [SAVER](#saver), ALRA. [Python](https://github.com/yanailab/enhance), and [R](https://github.com/yanailab/enhance-R) implementations. <details>
    <summary>Paper</summary>
    Wagner, Florian, Dalia Barkley, and Itai Yanai. “Accurate Denoising of Single-Cell RNA-Seq Data Using Unbiased Principal Component Analysis.” Preprint, bioRxiv, June 3, 2019. https://doi.org/10.1101/655365.
</details>

- <a name="dca">[DCA](https://github.com/theislab/dca)</a> - A deep count autoencoder network to denoise scRNA-seq data. Zero-inflated negative binomial model. Current approaches - [scimpute](#scimpute), [MAGIC](#magic), [SAVER](#saver). Benchmarking by increased correlation between bulk and scRNA-seq data, between protein and RNA levels, between key regulatory genes, better DE concordance in bulk and scRNA-seq, improved clustering. <details>
    <summary>Paper</summary>
    Eraslan, Gökcen, Lukas M. Simon, Maria Mircea, Nikola S. Mueller, and Fabian J. Theis. “Single-Cell RNA-Seq Denoising Using a Deep Count Autoencoder.” Nature Communications 10, no. 1 (2019): 390. https://doi.org/10.1038/s41467-018-07931-2.
</details>

- <a name="netsmooth">[netSmooth](https://github.com/BIMSBbioinfo/netSmooth)</a> - network diffusion-based method that uses priors for the covariance structure of gene expression profiles to smooth scRNA-seq experiments. Incorporates prior knowledge (i.e. protein-protein interaction networks) for imputation. Note that dropout applies to whole transcriptome. Compared with [MAGIC](#magic), [scImpute](#scimpute). Improves clustering, biological interpretation. <details>
    <summary>Paper</summary>
    Ronen, Jonathan, and Altuna Akalin. “netSmooth: Network-Smoothing Based Imputation for Single Cell RNA-Seq.” F1000Research 7 (2018): 8. https://doi.org/10.12688/f1000research.13511.3.
</details>

- <a name="saver">[SAVER](https://github.com/mohuangx/SAVER)</a> (single-cell analysis via expression recovery) - scRNA-seq imputation (UMI matrix) utilizing gene-to-gene relationship. Recovers missing gene expression, removes technical variation. Assumes gene counts follow a negative binomial distribution, estimates the prior parameters in an empirical Bayes-like approach with a Poisson LASSO regression, using the expression of other genes as predictors. Tested using RNA FISH data as a reference, better recovers gene expression using Drop-seq data. Outperforms [MAGIC](#magic) and [scImpute](#scimpute). <details>
    <summary>Paper</summary>
    Huang, Mo, Jingshu Wang, Eduardo Torre, Hannah Dueck, Sydney Shaffer, Roberto Bonasio, John I. Murray, Arjun Raj, Mingyao Li, and Nancy R. Zhang. “SAVER: Gene Expression Recovery for Single-Cell RNA Sequencing.” Nature Methods 15, no. 7 (July 2018): 539–42. https://doi.org/10.1038/s41592-018-0033-z.
</details>

- <a name="magic">[MAGIC](https://github.com/KrishnaswamyLab/MAGIC)</a> - Markov Affinity-based Graph Imputation of Cells. Only \~5-15% of scRNA-seq data is non-zero, the rest are drop-outs. Use the diffusion operator to discover the manifold structure and impute gene expression. Detailed methods description. In real (bone marrow and retinal bipolar cells) and synthetic datasets, Imputed scRNA-seq data clustered better, enhances gene interactions, restores expression of known surface markers, trajectories. scRNA-seq data is preprocessed by library size normalization and PCA (to retain 70% of variability). Comparison with SVD-based low-rank data approximation (LDA) and Nuclear-Norm-based Matrix Completion (NNMC). [GitHub](https://github.com/KrishnaswamyLab/MAGIC). <details>
    <summary>Paper</summary>
    van Dijk, David, Roshan Sharma, Juozas Nainys, et al. “Recovering Gene Interactions from Single-Cell Data Using Data Diffusion.” Cell 174, no. 3 (2018): 716-729.e27. https://doi.org/10.1016/j.cell.2018.05.061.
</details>

- <a name="scimpute">[scImpute](https://github.com/Vivianstats/scImpute)</a> - imputation of scRNA-seq data. Methodology: 1) Determine K subpopulations using PCA, remove outliers; 2) Mixture model of gene i in subpopulation k as gamma and normal distributions, estimate dropout probability d; 3) Impute dropout values by splitting the subpopulation into A (dropout larger than threshold t) and B (smaller). Information from B is used to impute A. Better than [MAGIC](#magic), [SAVER](#saver). <details>
    <summary>Paper</summary>
    Li, Wei Vivian, and Jingyi Jessica Li. “An Accurate and Robust Imputation Method scImpute for Single-Cell RNA-Seq Data.” Nature Communications 9, no. 1 (2018): 997. https://doi.org/10.1038/s41467-018-03405-7.
</details>

- <a name="knn-smoothing">[kNN-smoothing](https://github.com/yanailab/knn-smoothing)</a> of scRNA-seq data, aggregates information from similar cells, improves signal-to-noise ratio. Based on observation that gene expression in technical replicates is Poisson distributed. Freeman-Tukey transform to minimize variability of low expressed genes. Tested using real and simulated data. Improves clustering, PCA. Selection of k is critical, discussed. <details>
    <summary>Paper</summary>
    Wagner, Florian, Yun Yan, and Itai Yanai. “k-Nearest Neighbor Smoothing for High-Throughput Single-Cell RNA-Seq Data.” Preprint, bioRxiv, November 21, 2017. https://doi.org/10.1101/217737.
</details>

## Dimensionality reduction

- Review of manifold learning-based methods for denoising scRNA-seq data, revealing gene interactions, extracting pseudotime progressions with model fitting, visualizing the cellular state space via dimensionality reduction, and clustering. Manifold = a mathematical construct that represents a locally-Euclidean smoothly varying space. Modeling single-cell data as a manifold: 1. a graph based on local affinities such as the minimal spanning tree or a k-nearest neighbors (nn); 2. data diffusion. Applications: 1. Denoising and gene interactions ([Seurat](#seurat), [ZIFA](#zifa), [CIDR](#cidr), PCoA, [scIMPUTE](#scimpute), [SAVER](#saver), [MAGIC](#magic), DREMI); 2. Pseudotime ([Monocle](#monocle), [Wishbone](#wishbone), [Wanderlust](#wanderlust), Diffusion Pseudotime); 3. Dimensionality reduction (t-SNE, diffusion map, [PHATE](#phate)); 4. Density estimation and clustering (k-nn graph, [PhenoGraph](#phenograph)). Future directions in manifold learning. <details>
    <summary>Paper</summary>
    Moon, Kevin R., Jay S. Stanley, Daniel Burkhardt, David van Dijk, Guy Wolf, and Smita Krishnaswamy. “Manifold Learning-Based Methods for Analyzing Single-Cell RNA-Sequencing Data.” Current Opinion in Systems Biology 7 (February 2018): 36–46. https://doi.org/10.1016/j.coisb.2017.12.008.
</details>

- Critique of two-dimensional embeddings (t-SNE, [UMAP](#umap)) of single-cell data. Extensive distortion of local and global structure (distances between equidistant cells and nearest neighbors, mixing of conditions) compared with the high-dimensional space. [Picasso](https://github.com/pachterlab/picasso), an autoencoder, fits cells to arbitrary shapes (world map, elephant) with quantitative metrics comparable to or better than t-SNE/UMAP. Proposes semi-supervised reduction to higher dimensions guided by metadata ([MCML](https://github.com/pachterlab/MCML), multi-class, multi-label). <details>
    <summary>Paper</summary>
    Chari, Tara, and Lior Pachter. “The Specious Art of Single-Cell Genomics.” PLOS Computational Biology 19, no. 8 (2023): e1011288. https://doi.org/10.1371/journal.pcbi.1011288.
</details>

- <a name="multimap">[MultiMAP](https://github.com/Teichlab/MultiMAP)</a> dimensionality reduction algorithm. Works with dataset-specific features (does not require features to be shared across datasets, e.g., 20K-gene scRNA-seq and 100K-peak scATAC-seq datasets). Generalizes the [UMAP](#umap) algorithm to data with different dimensions, constructs a nonlinear manifold, constructs a joint graph on the manifold (MultiGraph), cross-entropy minimization to optimize the low-dimensional embedding of the manifold and data. Allows to specify the influence of each dataset on the embedding. Tested on synthetic and experimental data, including spatial transcriptomics datasets, outperforms [Seurat](#seurat), [LIGER](#liger), iNMF, [Conos](#conos), GLUER, significantly faster and scalable. <details>
    <summary>Paper</summary>
    Jain, Mika Sarkin, Krzysztof Polanski, Cecilia Dominguez Conde, et al. “MultiMAP: Dimensionality Reduction and Integration of Multimodal Data.” Genome Biology 22, no. 1 (2021): 346. https://doi.org/10.1186/s13059-021-02565-y.
</details>

- <a name="cogaps">[CoGAPS](https://github.com/FertigLab/CoGAPS)</a> - Bayesian non-negative matrix factorization for single-cell data, version 3. Factorizes a gene-by-cell matrix into gene weights and pattern expression across cells (Gibbs sampling, sparsity-adapting prior). Asynchronous updates allow parallelization while keeping the Markov chain equivalent to the sequential one. Sparse data structures reduce memory and run time (more efficient when data is >80% sparse). Can analyze 1000 times more cells. Input: data matrix or SingleCellExperiment object. Bioconductor package. <details>
    <summary>Paper</summary>
    Sherman, Thomas D., Tiger Gao, and Elana J. Fertig. “CoGAPS 3: Bayesian Non-Negative Matrix Factorization for Single-Cell Analysis with Asynchronous Updates and Sparse Data Structures.” BMC Bioinformatics 21, no. 1 (2020): 453. https://doi.org/10.1186/s12859-020-03796-9.
</details>

- <a name="poincare-maps">[Poincare maps](https://github.com/facebookresearch/PoincareMaps)</a> for two-dimensional scRNA-seq data representation. Preserves local and global distances, hierarchy, the center of the Poincare disk can be considered as a root node. Three-step procedure: 1) k-nearest-neighbor graph, 2) global geodesic distances from the kNN graph, 3) two-dimensional embeddings in the Poincare disk with hyperbolic distances preserve the inferred geodesic distances. Compared with t-SNE, [UMAP](#umap), PCA, [Monocle 2](#monocle-2), [SAUCIE](#saucie) and several other visualization and lineage detection methods. Two metrics to compare embeddings, Qlocal and Qglobal. References to several public datasets used for reanalysis. <details>
    <summary>Paper</summary>
    Klimovskaia, Anna, David Lopez-Paz, Léon Bottou, and Maximilian Nickel. “Poincaré Maps for Analyzing Complex Hierarchies in Single-Cell Data.” Nature Communications 11, no. 1 (2020): 2966. https://doi.org/10.1038/s41467-020-16822-4.
</details>

- <a name="phate">[PHATE](https://github.com/KrishnaswamyLab/PHATE)</a> (Potential of Heat-diffusion for Affinity-based Transition Embedding) - low-dimensional embedding, denoising, and visualization, applicable to scRNA-seq, microbiome, SNP, Hi-C (as affinity matrices) and other data. Preserves biological structures and branching better than PCA, tSNE, diffusion maps. Robust to noise and subsampling. Detailed methods description and graphical representation of the algorithm. [Tweetorial](https://twitter.com/KrishnaswamyLab/status/1201935823056199680?s=20). <details>
    <summary>Paper</summary>
    Moon, Kevin R., David van Dijk, Zheng Wang, et al. “Visualizing Structure and Transitions in High-Dimensional Biological Data.” Nature Biotechnology 37, no. 12 (2019): 1482–92. https://doi.org/10.1038/s41587-019-0336-3.
</details>

- Benchmarking of 18 dimensionality reduction methods using 30 scRNA-seq datasets under different conditions. Figure 5 - practical recommendations, PCA, factor analysis, [ZINB-WaVE](#zinb-wave) perform best overall. [GitHub](https://github.com/xzhoulab/DRComparison). <details>
    <summary>Paper</summary>
    Sun, Shiquan, Jiaqiang Zhu, Ying Ma, and Xiang Zhou. “Accuracy, Robustness and Scalability of Dimensionality Reduction Methods for Single-Cell RNA-Seq Analysis.” Genome Biology 20, no. 1 (2019): 269. https://doi.org/10.1186/s13059-019-1898-6.
</details>

- <a name="glm-pca">[GLM-PCA](https://github.com/willtownes/glmpca)</a> - multinomial model for feature selection and dimension reduction of UMI counts. Negative control data show UMI counts follow multinomial sampling, without zero inflation. PCA on log-normalized counts and highly variable gene selection introduce false variability. Generalized PCA for non-normal distributions (Poisson approximation to multinomial), its fast approximation using deviance residuals, feature selection by deviance. Improves clustering ([Seurat](#seurat), k-means) on ground-truth datasets, compared with PCA on log-CPM and [ZINB-WaVE](#zinb-wave). [Code](https://github.com/willtownes/scrna2019) for the paper. <details>
    <summary>Paper</summary>
    Townes, F. William, Stephanie C. Hicks, Martin J. Aryee, and Rafael A. Irizarry. “Feature Selection and Dimension Reduction for Single-Cell RNA-Seq Based on a Multinomial Model.” Genome Biology 20, no. 1 (2019): 295. https://doi.org/10.1186/s13059-019-1861-6.
</details>

- <a name="opt-sne">[opt-SNE](https://github.com/omiq-ai/Multicore-opt-SNE)</a> - data-driven automated parameter selection for t-SNE clustering. Utilizes Kullback-Leibler divergence evaluation in real time to tailor the early exaggeration and overall number of gradient descent iterations. Evaluated on flow cytometry data. C++/Python implementation. <details>
    <summary>Paper</summary>
    Belkina, Anna C., Christopher O. Ciccolella, Rina Anno, Richard Halpert, Josef Spidlen, and Jennifer E. Snyder-Cappione. “Automated Optimized Parameters for t-Distributed Stochastic Neighbor Embedding Improve Visualization and Analysis of Large Datasets.” Nature Communications 10, no. 1 (December 2019): 5415. https://doi.org/10.1038/s41467-019-13055-y.
</details>

- [Recommendations to properly use t-SNE on large omics datasets](https://github.com/berenslab/rna-seq-tsne) (scRNA-seq in particular) to preserve global geometry. Overview of t-SNE, PCA, MDS, [UMAP](#umap), their similarities, differences, strengths and weaknesses. PCA initialization (first two components are OK), a high learning rate of n/12, and multi-scale similarity kernels. For very large data, increase exaggeration. Strategies to align new points on an existing t-SNE plot, aligning two t-SNE visualizations. Extremely fast implementation is [FIt-SNE](https://github.com/KlugerLab/FIt-SNE). [Code to illustrate the use of t-SNE](https://github.com/berenslab/rna-seq-tsne). <details>
    <summary>Paper</summary>
    Kobak, Dmitry, and Philipp Berens. “The Art of Using t-SNE for Single-Cell Transcriptomics.” Nature Communications 10, no. 1 (2019): 5416. https://doi.org/10.1038/s41467-019-13056-x.
</details>

- <a name="fit-sne">[FIt-SNE](https://github.com/KlugerLab/FIt-SNE)</a> - accelerated version of t-SNE clustering for visualizing thousands/millions of cells. [t-SNE-Heatmaps](https://github.com/KlugerLab/t-SNE-Heatmaps) - discretized t-SNE clustering representation as a heatmap. [Detailed methods](https://gauss.math.yale.edu/~gcl22/blog/numerics/low-rank/t-sne/2018/01/11/low-rank-kernels.html). <details>
    <summary>Paper</summary>
    Linderman, George C., Manas Rachh, Jeremy G. Hoskins, Stefan Steinerberger, and Yuval Kluger. “Fast Interpolation-Based t-SNE for Improved Visualization of Single-Cell RNA-Seq Data.” Nature Methods 16, no. 3 (2019): 243–45. https://doi.org/10.1038/s41592-018-0308-4.
</details>

- <a name="schpf">[scHPF](https://github.com/simslab/schpf)</a> - single-cell hierarchical Poisson Factorization for discovering patterns of gene expressions and cells. A Bayesian factorization method, does not require normalization, explicitly models sparsity across cells and genes. Compared with PCA, NMF, FA, [ZIFA](#zifa), [ZINB-WaVE](#zinb-wave) on three datasets, it better captures statistical and biological properties of scRNA-seq data. Python implementation. <details>
    <summary>Paper</summary>
    Levitin, Hanna Mendes, Jinzhou Yuan, Yim Ling Cheng, et al. “De Novo Gene Signature Identification from Single-Cell RNA-Seq with Hierarchical Poisson Factorization.” Molecular Systems Biology 15, no. 2 (2019): e8557. https://doi.org/10.15252/msb.20188557.
</details>

- Comparison of [UMAP](#umap) with t-SNE (Barnes-Hut, [FIt-SNE](#fit-sne) with and without late exaggeration), [scvis](#scvis), and PCA for visualizing single-cell data. Two mass cytometry and one scRNA-seq dataset with well-characterized cell populations. Evaluated on run time, separation of cell populations (random forest accuracy), reproducibility, and preservation of distances. UMAP is fast, the most reproducible, preserves more global structure and continuity of cell subsets, with cluster separation comparable to t-SNE. [Benchmarking code](https://github.com/ebecht/DR_benchmark). <details>
    <summary>Paper</summary>
    Becht, Etienne, Leland McInnes, John Healy, et al. “Dimensionality Reduction for Visualizing Single-Cell Data Using UMAP.” Nature Biotechnology 37, no. 1 (2019): 38–44. https://doi.org/10.1038/nbt.4314.
</details>

- <a name="vasc">[VASC](https://github.com/wang-research/VASC)</a> - deep variational autoencoder for scRNA-seq data for dimensionality reduction and visualization. Tested on twenty datasets vs PCA, tSNE, [ZIFA](#zifa), and [SIMLR](#simlr). Four metrics to assess clustering performance: NMI (normalized mutual information score), ARI (adjusted rand index), HOM (homogeneity) and COM (completeness). No filtering, only log transformation. Keras implementation. [Datasets](https://hemberg-lab.github.io/scRNA.seq.datasets/). <details>
    <summary>Paper</summary>
    Wang, Dongfang, and Jin Gu. “VASC: Dimension Reduction and Visualization of Single-Cell RNA-Seq Data by Deep Variational Autoencoder.” Genomics, Proteomics & Bioinformatics 16, no. 5 (2018): 320–31. https://doi.org/10.1016/j.gpb.2018.08.003.
</details>

- <a name="zinb-wave">[ZINB-WAVE](https://bioconductor.org/packages/zinbwave/)</a> - Zero-inflated negative binomial model for normalization, batch removal, and dimensionality reduction. Extends the RUV model with more careful definition of "unwanted" variation as it may be biological. Good statistical derivations in Methods. Refs to real and simulated scRNA-seq datasets. <details>
    <summary>Paper</summary>
    Risso, Davide, Fanny Perraudeau, Svetlana Gribkova, Sandrine Dudoit, and Jean-Philippe Vert. “A General and Flexible Method for Signal Extraction from Single-Cell RNA-Seq Data.” Nature Communications 9, no. 1 (2018): 284. https://doi.org/10.1038/s41467-017-02554-5.
</details>

- <a name="umap">[UMAP](http://github.com/lmcinnes/umap)</a> - Uniform Manifold Approximation and Projection, dimensionality reduction using machine learning. Detailed statistical framework. Compared with t-SNE, better preserves global structure. [R implementation](https://github.com/jlmelville/uwot). <details>
    <summary>Paper</summary>
    McInnes, Leland, John Healy, and James Melville. “UMAP: Uniform Manifold Approximation and Projection for Dimension Reduction.” Preprint, arXiv, February 9, 2018. https://doi.org/10.48550/arXiv.1802.03426.
</details>

- <a name="cidr">[CIDR](https://github.com/VCCRI/CIDR)</a> - Clustering through Imputation and Dimensionality Reduction. Impute dropouts. Explicitly deconvolve Euclidean distance into distance driven by complete, partially complete, and dropout pairs. Principal Coordinate Analysis. <details>
    <summary>Paper</summary>
    Lin, Peijie, Michael Troup, and Joshua W. K. Ho. “CIDR: Ultrafast and Accurate Clustering Through Imputation for Single-Cell RNA-Seq Data.” Genome Biology 18, no. 1 (2017): 59. https://doi.org/10.1186/s13059-017-1188-0.
</details>

- <a name="robustautoencoder">[RobustAutoencoder](https://github.com/zc8340311/RobustAutoencoder)</a> - Autoencoder and robust PCA for gene expression representation, robust to outliers. Main idea - split the input data X into two parts, L (reconstructed data) and S (outliers and noise). Grouped "l2,1" norm - an l2 regularizer within a group and then an l1 regularizer between groups. Iterative procedure to obtain L and S. TensorFlow implementation. <details>
    <summary>Paper</summary>
    Zhou, Chong, and Randy C. Paffenroth. “Anomaly Detection with Robust Deep Autoencoders.” In Proceedings of the 23rd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining, 665–74. ACM, 2017. https://doi.org/10.1145/3097983.3098052.
</details>

- Mathematical proof of low dimensionality of gene expression data. References to low dimensionality, gene modularity. Difference in principal components of deep and shallow sequenced data. Dominant transcriptional programs can be extracted with less than 1% of the typical sequencing depth (>60% of gene set enrichments were retained). <details>
    <summary>Paper</summary>
    Heimberg, Graham, Rajat Bhatnagar, Hana El-Samad, and Matt Thomson. “Low Dimensionality in Gene Expression Data Enables the Accurate Extraction of Transcriptional Programs from Shallow Sequencing.” Cell Systems 2, no. 4 (2016): 239–50. https://doi.org/10.1016/j.cels.2016.04.001.
</details>

- <a name="zifa">[ZIFA](https://github.com/epierson9/ZIFA)</a> - Zero-inflated dimensionality reduction algorithm for single-cell data. Single-cell dimensionality reduction. Model dropout rate as double exponential, give less weights to these counts. EM algorithm that incorporates imputation step for the expected gene expression level of drop-outs. <details>
    <summary>Paper</summary>
    Pierson, Emma, and Christopher Yau. “ZIFA: Dimensionality Reduction for Zero-Inflated Single-Cell Gene Expression Analysis.” Genome Biology 16, no. 1 (2015): 241. https://doi.org/10.1186/s13059-015-0805-z.
</details>

- <a name="destiny">[destiny](https://bioconductor.org/packages/destiny/)</a> - R package for diffusion maps-based visualization of single-cell data. Introduction of other methods, Table 1 compares them. Methods details. Performance is similar to PCA and tSNE. <details>
    <summary>Paper</summary>
    Haghverdi, Laleh, Florian Buettner, and Fabian J. Theis. “Diffusion Maps for High-Dimensional Single-Cell Analysis of Differentiation Data.” Bioinformatics 31, no. 18 (2015): 2989–98. https://doi.org/10.1093/bioinformatics/btv325.
</details>

- <a name="visne">[viSNE](https://cran.r-project.org/web/packages/Rtsne/)</a> - the Barnes-Hut implementation of the t-SNE algorithm, improved and tailored for the analysis of single-cell data. [Details of tSNE](https://www.denovosoftware.com/site/manual/visne.htm), and the [Rtsne R package](https://cran.r-project.org/web/packages/Rtsne/). <details>
    <summary>Paper</summary>
    Amir, El-ad David, Kara L. Davis, Michelle D. Tadmor, et al. “viSNE Enables Visualization of High Dimensional Single-Cell Data and Reveals Phenotypic Heterogeneity of Leukemia.” Nature Biotechnology 31, no. 6 (2013): 545–52. https://doi.org/10.1038/nbt.2594.
</details>

- <a name="scvis">[scvis](https://bitbucket.org/jerry00/scvis-dev)</a> - dimensionality reduction of single-cell data with a deep generative model (variational autoencoder, Student's t-distribution likelihood, t-SNE objective as a constraint). Preserves local and global neighbor structure. Learns a probabilistic parametric mapping, allowing new cells to be added to an existing embedding. Log-likelihood quantifies mapping uncertainty and helps detect outliers. Input: PCA-projected scRNA-seq or raw CyTOF data. Tested on simulated data, four scRNA-seq datasets (melanoma, oligodendroglioma, mouse retina), and CyTOF data. Compared with t-SNE, parametric t-SNE, GPLVM, and PCA. Python (TensorFlow) command-line tool. <details>
    <summary>Paper</summary>
    Ding, Jiarui, Anne Condon, and Sohrab P. Shah. “Interpretable Dimensionality Reduction of Single Cell Transcriptome Data with Deep Generative Models.” Nature Communications 9, no. 1 (2018): 2002. https://doi.org/10.1038/s41467-018-04368-5.
</details>

## Clustering

- [Challenges in scRNA-seq clustering](https://www.rna-seqblog.com/challenges-in-unsupervised-clustering-of-single-cell-rna-seq-data/). Clustering strategies (dimensionality reduction, k-means, agglomerative/divisive hierarchical clustering, discrete vs. continuous clustering). Table 1 - summary of 15 clustering methods. <details>
    <summary>Paper</summary>
    Kiselev, Vladimir Yu, Tallulah S. Andrews, and Martin Hemberg. “Challenges in Unsupervised Clustering of Single-Cell RNA-Seq Data.” Nature Reviews Genetics 20, no. 5 (2019): 273–82. https://doi.org/10.1038/s41576-018-0088-9.
</details>

- [Performance evaluation of 14 scRNA-seq clustering algorithms](https://bioconductor.org/packages/DuoClustering2018/) using nine experimental and three simulated datasets. [SC3](#sc3) and [Seurat](#seurat) perform best overall. Normalized Shannon entropy, adjusted Rand index for performance evaluation. Ensemble clustering doesn't help. [R scripts](https://github.com/markrobinsonuzh/scRNAseq_clustering_comparison) and a [data package](https://bioconductor.org/packages/DuoClustering2018/) for clustering benchmarking with preprocessed and experimental scRNA-seq datasets. <details>
    <summary>Paper</summary>
    Duò, Angelo, Mark D. Robinson, and Charlotte Soneson. “A Systematic Performance Evaluation of Clustering Methods for Single-Cell RNA-Seq Data.” F1000Research 7 (2018): 1141. https://doi.org/10.12688/f1000research.15666.2.
</details>

- <a name="scssa">[scSSA](https://github.com/houtongshuai123/scSSA/)</a> - scRNA-seq clustering based on autoencoder for dimensionality reduction/denoising (improves performance), FastICA to make the data 2D, Gaussian mixture clustering. Outperforms [Seurat](#seurat), [CIDR](#cidr), and other methods on datasets from [Hemberg Lab](https://hemberg-lab.github.io/scRNA.seq.datasets/). <details>
    <summary>Paper</summary>
    Zhao, Jian-Ping, Tong-Shuai Hou, Yansen Su, and Chun-Hou Zheng. “scSSA: A Clustering Method for Single Cell RNA-Seq Data Based on Semi-Supervised Autoencoder.” Methods 208 (December 2022): 66–74. https://doi.org/10.1016/j.ymeth.2022.10.006.
</details>

- <a name="celda">[celda](https://github.com/compbiomed/celda)</a> - CEllular Latent Dirichlet Allocation. Simultaneous clustering of cells into subpopulations and genes into transcriptional states. [Tutorials](https://compbiomed.github.io/celda_tutorials/). <details>
    <summary>Paper</summary>
    Wang, Zhe, Shiyi Yang, Yusuke Koga, et al. “Celda: A Bayesian Model to Perform Co-Clustering of Genes into Modules and Cells into Subpopulations Using Single-Cell RNA-Seq Data.” NAR Genomics and Bioinformatics 4, no. 3 (2022): lqac066. https://doi.org/10.1093/nargab/lqac066.
</details>

- <a name="minicore">[minicore](https://github.com/dnbaker/minicore)</a> - library for fast k-means++ center finding and k-means clustering of scRNA-seq data. Works with sparse counts and dense dimensionality-reduced data. Vectorized weighted reservoir sampling, localsearch++, mini-batch k-means. Supports squared Euclidean, Jensen-Shannon, Kullback-Leibler, Bhattacharyya distances, applicable directly to counts. Faster than scikit-learn k-means++, clusters a 4-million cell dataset in minutes using less than 10 GiB RAM. Non-Euclidean distances (e.g., Bhattacharyya) can agree better with known cell type labels. [Code for experiments](https://github.com/dnbaker/minicore-experiments). <details>
    <summary>Paper</summary>
    Baker, Daniel N., Nathan Dyjack, Vladimir Braverman, Stephanie C. Hicks, and Ben Langmead. “minicore: Fast scRNA-Seq Clustering with Various Distances.” Preprint, bioRxiv, March 25, 2021. https://doi.org/10.1101/2021.03.24.436859.
</details>

- <a name="scvae">[scVAE](https://github.com/chgroenbech/scVAE)</a> - Variational autoencoder frameworks for modelling raw RNA-seq counts, denoising the data to improve biologically plausible grouping in scRNA-seq data. Improvement in Rand index. <details>
    <summary>Paper</summary>
    Grønbech, Christopher Heje, Maximillian Fornitz Vording, Pascal N. Timshel, Casper Kaae Sønderby, Tune H. Pers, and Ole Winther. “scVAE: Variational Auto-Encoders for Single-Cell Gene Expression Data.” Bioinformatics 36, no. 16 (2020): 4415–22. https://doi.org/10.1093/bioinformatics/btaa293.
</details>

- <a name="toomanycells">[TooManyCells](https://github.com/GregorySchwartz/tooManyCellsR)</a> - divisive hierarchical spectral clustering of scRNA-seq data. Uses truncated singular value decomposition to bipartition the cells. Newman-Girvain modularity Q to assess whether bipartition is significant or should be stopped. [BirchBeer](https://github.com/faryabiLab/birch-beer) visualization. Outperforms [Phenograph](#phenograph), [Seurat](#seurat), Cellranger, [Monocle](#monocle), the latter is second in performance. Excels for rare populations. Normalization marginally affects performance. <details>
    <summary>Paper</summary>
    Schwartz, Gregory W., Yeqiao Zhou, Jelena Petrovic, et al. “TooManyCells Identifies and Visualizes Relationships of Single-Cell Clades.” Nature Methods 17, no. 4 (2020): 405–13. https://doi.org/10.1038/s41592-020-0748-5.
</details>

- <a name="spectrum">[Spectrum](https://cran.r-project.org/web/packages/Spectrum/)</a> - a spectral clustering method for single- or multi-omics datasets. Self-tuning kernel that adapts to local density of the graph. Tensor product graph data integration method. Implementation of fast spectral clustering method (single dataset only). Finds optimal number of clusters using eigenvector distribution analysis. References to previous methods. Excellent methods description. Compared with M3C, CLEST, PINSplus, SNF, iClusterPlus, CIMLR, MUDAN. [GitHub](https://github.com/crj32/spectrum_manuscript). <details>
    <summary>Paper</summary>
    John, Christopher R., David Watson, Michael R. Barnes, Costantino Pitzalis, and Myles J. Lewis. “Spectrum: Fast Density-Aware Spectral Clustering for Single and Multi-Omic Data.” Bioinformatics 36, no. 4 (2020): 1159–66. https://doi.org/10.1093/bioinformatics/btz704.
</details>

- <a name="sharp">[SHARP](https://github.com/shibiaowan/SHARP)</a> - an ensemble random projection (RP)-based algorithm. Scalable, allows for clustering of 1.3 million cells (splitting the matrix into blocks, RP on each, then weighted ensemble clustering). Outperforms [SC3](#sc3), [SIMLR](#simlr), hierarchical clustering, tSNE + k-means. Tested on 17 public datasets. Robust to dropouts. Compatible with (UMI-based) counts (per million), FPKM/RPKM, TPM. Methods detailing four algorithm steps (data partition, RP, weighted ensemble clustering, similarity-based meta-clustering). <details>
    <summary>Paper</summary>
    Wan, Shibiao, Junil Kim, and Kyoung Jae Won. “SHARP: Hyperfast and Accurate Processing of Single-Cell RNA-Seq Data via Ensemble Random Projection.” Genome Research 30, no. 2 (2020): 205–13. https://doi.org/10.1101/gr.254557.119.
</details>

- <a name="metacell">[MetaCell](https://bitbucket.org/tanaylab/metacell/src/default/)</a> - partitioning scRNA-seq data into metacells - disjoint and homogeneous/compact groups of cells exhibiting only sampling variance. Most variable genes to cell-to-cell similarity matrix (PCC) to kNN similarity graph that is partitioned by bootstrapping to obtain subgraphs. Tested on several [10X datasets](https://support.10xgenomics.com/single-cell-gene-expression/datasets). <details>
    <summary>Paper</summary>
    Baran, Yael, Akhiad Bercovich, Arnau Sebe-Pedros, et al. “MetaCell: Analysis of Single-Cell RNA-Seq Data Using k-NN Graph Partitions.” Genome Biology 20, no. 1 (2019): 206. https://doi.org/10.1186/s13059-019-1812-2.
</details>

- Self-assembling manifolds (SAM) - algorithm that amplifies gene expression differences and improves clustering. Description of the method, weighting scheme. Clustering comparison with Adjusted Rand index, network comparison with Network Average Clustering Coefficient (NACC, the average of the local clustering coefficient for each node of a graph). Compared with [Seurat](#seurat), [SIMLR](#simlr), [SC3](#sc3), PCA. <details>
    <summary>Paper</summary>
    Tarashansky, Alexander J., Yuan Xue, Pengyang Li, Stephen R. Quake, and Bo Wang. “Self-Assembling Manifolds in Single-Cell RNA Sequencing Data.” eLife 8 (2019): e48994. https://doi.org/10.7554/elife.48994.
</details>

- <a name="panoview">[PanoView](https://github.com/mhu10/scPanoView)</a> - scRNA-seq iterative clustering in an evolving 3D PCA space, Ordering Local Maximum by Convex hull (OLMC) to identify clusters of varying density. PCA on most variable genes, finding most optimal largest cluster within first 3 PCs, repeat PCA for the remaining cells etc. Tested on multiple simulated and experimental scRNA-seq datasets, compared with 9 methods, the Adjusted Rand Index as performance metric. <details>
    <summary>Paper</summary>
    Hu, Ming-Wen, Dong Won Kim, Sheng Liu, Donald J. Zack, Seth Blackshaw, and Jiang Qian. “PanoView: An Iterative Clustering Method for Single-Cell RNA Sequencing Data.” PLOS Computational Biology 15, no. 8 (2019): e1007040. https://doi.org/10.1371/journal.pcbi.1007040.
</details>

- <a name="bamm-sc">[BAMM-SC](https://github.com/CHPGenetics/BAMMSC)</a> - scRNA-seq clustering. A Bayesian hierarchical Dirichlet multinomial mixture model, accounts for batch effect, operates on raw counts. Outperforms K-means, [TSCAN](#tscan), [Seurat](#seurat) corrected for batch using [MNN](#mnn) or CCA in simulated and experimental settings. <details>
    <summary>Paper</summary>
    Sun, Zhe, Li Chen, Hongyi Xin, et al. “A Bayesian Mixture Model for Clustering Droplet-Based Single-Cell Transcriptomic Data from Population Studies.” Nature Communications 10, no. 1 (2019): 1649. https://doi.org/10.1038/s41467-019-09639-3.
</details>

- <a name="scclustviz">[scClustViz](https://github.com/BaderLab/scClustViz)</a> - assessment of scRNA-seq clustering using differential expression (Wilcoxon test) as a guide. Testing for two differences: difference in detection rate (dDR) and log2 gene expression ratio (logGER). Two hypothesis testing: one cluster vs. all, each cluster vs. another cluster. Accepts SingleCellExperiment and [Seurat](#seurat) objects (log2-transformed data), needs a data frame with different cluster assignments. Analysis within R, save as RData, visualize results in R Shiny app. <details>
    <summary>Paper</summary>
    Innes, Brendan T., and Gary D. Bader. “scClustViz – Single-Cell RNAseq Cluster Assessment and Visualization.” F1000Research 7 (2019): 1522. https://doi.org/10.12688/f1000research.16198.2.
</details>

- <a name="clusterexperiment">[clusterExperiment](https://bioconductor.org/packages/clusterExperiment/)</a> R package for scRNA-seq data visualization. Resampling-based Sequential Ensemble Clustering (RSEC) method. clusterMany - makeConsensus - makeDendrogram - mergeClusters pipeline. Biomarker detection by differential expression analysis between clusters. <details>
    <summary>Paper</summary>
    Risso, Davide, Liam Purvis, Russell B. Fletcher, et al. “clusterExperiment and RSEC: A Bioconductor Package and Framework for Clustering of Single-Cell and Other Large Gene Expression Datasets.” PLOS Computational Biology 14, no. 9 (2018): e1006378. https://doi.org/10.1371/journal.pcbi.1006378.
</details>

- Comparison of 12 scRNA-seq clustering tools on medium-size 10X Genomics datasets. Adjusted Rand index, normalized mutual information, homogeneity score, stability by random sampling of samples or genes. [Seurat](#seurat) and Cell Ranger outperform other methods. <details>
    <summary>Paper</summary>
    Freytag, Saskia, Luyi Tian, Ingrid Lönnstedt, Milica Ng, and Melanie Bahlo. “Comparison of Clustering Tools in R for Medium-Sized 10x Genomics Single-Cell RNA-Sequencing Data.” F1000Research 7 (2018): 1297. https://doi.org/10.12688/f1000research.15809.1.
</details>

- TF-IDF-based methods for scRNA-seq clustering. Term Frequency - Inverse Document Frequency transformation of UMI counts (cells as documents, genes as words), used either to select informative genes or to binarize expression, followed by clustering (GMM, k-means, spherical k-means, hierarchical, greedy, Louvain). Compared with existing approaches ([Seurat](#seurat) and others) on simulated mixtures of FACS-sorted immune cells and pancreatic cells. TF-IDF binarization with Louvain clustering (cosine distance) performs best. [Datasets and Shiny app](http://cnv1.engr.uconn.edu:3838/SCA/) to calculate clustering accuracy. <details>
    <summary>Paper</summary>
    Moussa, Marmar, and Ion I. Măndoiu. “Single Cell RNA-Seq Data Clustering Using TF-IDF Based Methods.” BMC Genomics 19, no. S6 (2018): 569. https://doi.org/10.1186/s12864-018-4922-4.
</details>

- <a name="sc3">[SC3](https://bioconductor.org/packages/SC3/)</a> - single-cell clustering. Multiple clustering iterations, consensus matrix, then hierarchical clustering. Benchmarking against other methods. <details>
    <summary>Paper</summary>
    Kiselev, Vladimir Yu, Kristina Kirschner, Michael T. Schaub, et al. “SC3: Consensus Clustering of Single-Cell RNA-Seq Data.” Nature Methods 14, no. 5 (2017): 483–86. https://doi.org/10.1038/nmeth.4236.
</details>

- <a name="simlr">[SIMLR](https://github.com/BatzoglouLabSU/SIMLR)</a> - scRNA-seq dimensionality reduction, clustering, and visualization based on multiple kernel-learned distance metric. Comparison with PCA, t-SNE, [ZIFA](#zifa). Seven datasets. R and Matlab implementation. <details>
    <summary>Paper</summary>
    Wang, Bo, Junjie Zhu, Emma Pierson, Daniele Ramazzotti, and Serafim Batzoglou. “Visualization and Analysis of Single-Cell RNA-Seq Data by Kernel-Based Similarity Learning.” Nature Methods 14, no. 4 (2017): 414–16. https://doi.org/10.1038/nmeth.4207.
</details>

- <a name="tcc-clustering">[Transcript-compatibility counts](https://github.com/govinda-kamath/clustering_on_transcript_compatibility_counts)</a> - clustering scRNA-seq cells on transcript-compatibility counts (TCCs, number of reads per equivalence class, i.e., reads compatible with the same set of transcripts) instead of gene or transcript quantification. TCCs obtained by pseudoalignment (kallisto), no read alignment or assay-specific read-generating model needed. Up to two orders of magnitude faster than previous approaches, with similar or improved accuracy. Demonstrated on mouse cortex and hippocampus (GSE60361) and human myoblast differentiation (GSE52529) data. <details>
    <summary>Paper</summary>
    Ntranos, Vasilis, Govinda M. Kamath, Jesse M. Zhang, Lior Pachter, and David N. Tse. “Fast and Accurate Single-Cell RNA-Seq Analysis by Clustering of Transcript-Compatibility Counts.” Genome Biology 17, no. 1 (2016): 112. https://doi.org/10.1186/s13059-016-0970-8.
</details>

- <a name="biscuit">[BISCUIT](https://github.com/sandhya212/BISCUIT_SingleCell_IMM_ICML_2016)</a> - a Bayesian clustering and normalization method. <details>
    <summary>Paper</summary>
    Prabhakaran, Sandhya, Elham Azizi, Ambrose Carr, and Dana Pe’er. “Dirichlet Process Mixture Model for Correcting Technical Variation in Single-Cell Gene Expression Data.” Proceedings of the 33rd International Conference on Machine Learning, PMLR 48 (2016): 1070–79. https://proceedings.mlr.press/v48/prabhakaran16.html.
</details>

- <a name="phenograph">[PhenoGraph](https://github.com/jacoblevine/PhenoGraph)</a> - discovers subpopulations in scRNA-seq data. High-dimensional space is modeled as a nearest-neighbor graph, then the Louvain community detection algorithm. No assumptions about the size, number, or form of subpopulations. <details>
    <summary>Paper</summary>
    Levine, Jacob H., Erin F. Simonds, Sean C. Bendall, et al. “Data-Driven Phenotypic Dissection of AML Reveals Progenitor-Like Cells That Correlate with Prognosis.” Cell 162, no. 1 (2015): 184–97. https://doi.org/10.1016/j.cell.2015.05.047.
</details>

- <a name="snn-cliq">[SNN-Cliq](http://bioinfo.uncc.edu/SNNCliq/)</a> - shared nearest neighbor clustering of scRNA-seq data, represented as a graph. Similarity between two data points based on the ranking of their shared neighborhood. Automatically determines the number of clusters, accommodates different densities and shapes. Compared with K-means and DBSCAN using Purity, Adjusted Rand Index, F1-score. Matlab, Python, R implementation. <details>
    <summary>Paper</summary>
    Xu, Chen, and Zhengchang Su. “Identification of Cell Types from Single-Cell Transcriptomes Using a Novel Clustering Method.” Bioinformatics 31, no. 12 (2015): 1974–80. https://doi.org/10.1093/bioinformatics/btv088.
</details>

- [SAUCIE](#saucie) - a regularized autoencoder for scRNA-seq data denoising, batch correction, low-dimensional representation and clustering.

### Time, trajectory inference

- <a name="dyno">[DYNO: A collection of 57 trajectory inference methods](https://github.com/dynverse/dynmethods#list-of-included-methods)</a>. Review of 29 trajectory inference methods for single-cell RNA-seq (out of 57 methods collected). [Slingshot](#slingshot), [TSCAN](#tscan) and [Monocle DDRTree](#monocle-2) perform best overall. [dynverse](https://github.com/dynverse/dynverse). <details>
    <summary>Paper</summary>
    Saelens, Wouter, Robrecht Cannoodt, Helena Todorov, and Yvan Saeys. “A Comparison of Single-Cell Trajectory Inference Methods.” Nature Biotechnology 37, no. 5 (2019): 547–54. https://doi.org/10.1038/s41587-019-0071-9.
</details>

- <a name="cellrank">[CellRank](https://cellrank.readthedocs.io/en/stable/)</a> - single-cell fate mapping combining trajectory inference and RNA velocity directionality ([scVelo](#scvelo)), accounting for the stochastic nature of fate decisions and uncertainty in velocity vectors. Velocity alone is insufficient. Detects the initial, terminal and intermediate cell states and computes a global map of fate potentials. State transitions are modeled using a Markov chain. Stability index to automatically identify terminal states. Outperforms Palantir, STEMNET and FateID in diverse scenarios (development, regeneration, reprogramming, disease), fast, less memory, scalable. Input - (imputed) gene count matrix and velocity matrix (any vector field). Python, installable in Conda environment, Jupyter notebooks. [Tutorial](https://cellrank.readthedocs.io/en/stable/cellrank_basics.html), [Code to reproduce the results](https://github.com/theislab/cellrank_reproducibility). [Tweet](https://twitter.com/dana_peer/status/1481658478296907780?s=20) by Dana Pe'er. <details>
    <summary>Paper</summary>
    Lange, Marius, Volker Bergen, Michal Klein, Manu Setty, Bernhard Reuter, Mostafa Bakhti, Heiko Lickert, et al. “CellRank for Directed Single-Cell Fate Mapping.” Nature Methods, January 13, 2022. https://doi.org/10.1038/s41592-021-01346-6.
</details>

- <a name="tumap">[tuMap](https://github.com/shenorrLab/tuMap/)</a> - an algorithm to align cancer sample scRNA-seq pseudotime trajectories to a healthy reference. Comparative framework for cancer sample dynamics and regulation. Input - single cells from the healthy and cancer samples ordered along two pseudotemporal axes, and a processed high-dimensional expression matrix of markers with an established relevance to the developmental process. <details>
    <summary>Paper</summary>
    Alpert, Ayelet, Ornit Nahman, Elina Starosvetsky, et al. “Alignment of Single-Cell Trajectories by tuMap Enables High-Resolution Quantitative Comparison of Cancer Samples.” Cell Systems 13, no. 1 (2022): 71-82.e8. https://doi.org/10.1016/j.cels.2021.09.003.
</details>

- <a name="tempora">[Tempora](https://github.com/BaderLab/Tempora)</a> - pseudotime reconstruction for scRNA-seq data, considering time series information. Matrix of scRNA-seq gene expression to clusters to pathways (single-cell enrichment), to graph (ARACNE), incorporate time scores, refine cell types. Outperforms [Monocle2](#monocle-2), [TSCAN](#tscan). <details>
    <summary>Paper</summary>
    Tran, Thinh N., and Gary D. Bader. “Tempora: Cell Trajectory Inference Using Time-Series Single-Cell RNA Sequencing Data.” PLOS Computational Biology 16, no. 9 (2020): e1008205. https://doi.org/10.1371/journal.pcbi.1008205.
</details>

- Review of temporal scRNA-seq analysis. Past events reconstruction (lineage tracing, molecular recording), future state extrapolation (RNA velocity, nascent RNA labeling), pseudotime and trajectory inference, clonal inference. <details>
    <summary>Paper</summary>
    Lederer, Alex R., and Gioele La Manno. “The Emergence and Promise of Single-Cell Temporal-Omics Approaches.” Current Opinion in Biotechnology 63 (2020): 70–78. https://doi.org/10.1016/j.copbio.2019.12.005.
</details>

- <a name="calista">[CALISTA](https://github.com/CABSEL/CALISTA)</a> - clustering, lineage reconstruction, transition gene identification, and cell pseudotime single cell transcriptional analysis. Analyses can be run together or separately. Uses a likelihood-based approach based on probabilistic models of stochastic gene transcriptional bursts and random technical dropout events, so all analyses are compatible with each other. Input - a matrix of normalized, batch-removed log(RPKM) or log(TPM) or scaled UMIs. Methods detail statistical methodology. Matlab and R version <details>
    <summary>Paper</summary>
    Papili Gao, Nan, Thomas Hartmann, Tao Fang, and Rudiyanto Gunawan. “CALISTA: Clustering and LINEAGE Inference in Single-Cell Transcriptional Analysis.” Frontiers in Bioengineering and Biotechnology 8 (2020): 18. https://doi.org/10.3389/fbioe.2020.00018.
</details>

- <a name="paga">[PAGA](https://github.com/theislab/paga)</a> - graph-like representation of scRNA-seq data. The kNN graph is partitioned using Louvain community detection algorithm, discarding spurious edges (denoising). Much faster than [UMAP](#umap). Part of [Scanpy](#scanpy) pipeline. <details>
    <summary>Paper</summary>
    Wolf, F. Alexander, Fiona K. Hamey, Mireya Plass, et al. “PAGA: Graph Abstraction Reconciles Clustering with Trajectory Inference Through a Topology Preserving Map of Single Cells.” Genome Biology 20, no. 1 (2019): 59. https://doi.org/10.1186/s13059-019-1663-x.
</details>

- Review of pseudotime/trajectory inference methods for scRNA-seq. Basic concepts (Boxes). Reference to [dynverse](https://dynverse.org/) for methods comparison. Lineage trees, graph abstraction. Limitations, confounding factors and methods to account for them. <details>
    <summary>Paper</summary>
    Tritschler, Sophie, Maren Büttner, David S. Fischer, et al. “Concepts and Limitations for Learning Developmental Trajectories from Single Cell Genomics.” Development 146, no. 12 (2019): dev170506. https://doi.org/10.1242/dev.170506.
</details>

- <a name="slingshot">[Slingshot](https://github.com/kstreet13/slingshot)</a> - Inferring multiple developmental lineages from single-cell gene expression. Clustering by gene expression, then inferring cell lineage as an ordered set of clusters -minimum spanning tree through the clusters using Mahalanobis distance. Initial state and terminal state specification. Principal curves to draw a path through the gene expression space of each lineage. <details>
    <summary>Paper</summary>
    Street, Kelly, Davide Risso, Russell B. Fletcher, et al. “Slingshot: Cell Lineage and Pseudotime Inference for Single-Cell Transcriptomics.” BMC Genomics 19, no. 1 (2018): 477. https://doi.org/10.1186/s12864-018-4772-0.
</details>

- <a name="graphddp">[GraphDDP](https://github.com/fabriziocosta/GraphEmbed)</a> - combines user-guided clustering and transition of differentiation processes between clusters. Shortcomings of PCA, MDS, t-SNE. Tested on several datasets to improve interpretability of clustering, compared with other methods ([Monocle2](#monocle-2), [SPRING](#spring), [TSCAN](#tscan)). Detailed methods. <details>
    <summary>Paper</summary>
    Costa, Fabrizio, Dominic Grün, and Rolf Backofen. “GraphDDP: A Graph-Embedding Approach to Detect Differentiation Pathways in Single-Cell-Data Using Prior Class Knowledge.” Nature Communications 9, no. 1 (2018): 3685. https://doi.org/10.1038/s41467-018-05988-7.
</details>

- Review of single-cell transcriptomics applications to developmental processes and cell fate decisions. Plate- vs. droplet-based protocols, multi-omic assays (G&T-seq, M&T-seq). Analysis concepts: quality control, confounding factors, cell type identification, trajectories and pseudotime. Examples: cell-to-cell heterogeneity in embryonic stem cells and mouse embryos, developmental trajectories, allele-specific expression (X chromosome inactivation), lineage tracing (CRISPR/Cas9 barcode editing), spatial transcriptomics, perturbation screens. <details>
    <summary>Paper</summary>
    Griffiths, Jonathan A., Antonio Scialdone, and John C. Marioni. “Using Single-Cell Genomics to Understand Developmental Processes and Cell Fate Decisions.” Molecular Systems Biology 14, no. 4 (2018): e8046. https://doi.org/10.15252/msb.20178046.
</details>

- <a name="monocle-2">[Monocle 2](https://github.com/cole-trapnell-lab/monocle-release)</a> - Reversed graph embedding (DDRTree), finding low-dimensional mapping of differential genes while learning the graph in this reduced space. Allows for the selection of root. Compared with [Monocle](#monocle) 1, [Wishbone](#wishbone), Diffusion Pseudotime, SLICER. Code, https://github.com/cole-trapnell-lab/monocle-release, [analysis scripts](https://github.com/cole-trapnell-lab/monocle2-rge-paper). <details>
    <summary>Paper</summary>
    Qiu, Xiaojie, Qi Mao, Ying Tang, et al. “Reversed Graph Embedding Resolves Complex Single-Cell Trajectories.” Nature Methods 14, no. 10 (2017): 979–82. https://doi.org/10.1038/nmeth.4402.
</details>

- <a name="dpt">[DPT](https://theislab.github.io/destiny/)</a> - diffusion pseudotime, arrange cells in the pseudotemporal order. Random-walk-based distance that is computed based on Euclidean distance in the diffusion map space. Weighted nearest neighborhood of the data, probabilities of transitioning to each other cell using random walk, DPT is the Euclidean distance between the two vectors, stored in a transition matrix. Robust to noise and sparsity. Method compared with [Monocle](#monocle), [Wishbone](#wishbone), [Wanderlust](#wanderlust). <details>
    <summary>Paper</summary>
    Haghverdi, Laleh, Maren Büttner, F. Alexander Wolf, Florian Buettner, and Fabian J. Theis. “Diffusion Pseudotime Robustly Reconstructs Lineage Branching.” Nature Methods 13, no. 10 (2016): 845–48. https://doi.org/10.1038/nmeth.3971.
</details>

- <a name="celltree">[cellTree](https://bioconductor.org/packages/cellTree/)</a> - hierarchical tree inference and visualization. Latent Dirichlet Allocation (LDA). Cells are analogous to text documents, discretized gene expression levels replace word frequencies. The LDA model represents topic distribution for each cell, analogous to low-dimensional embedding of the data where similarity is measured with chi-square distance. Fast and precise. <details>
    <summary>Paper</summary>
    duVerle, David A., Sohiya Yotsukura, Seitaro Nomura, Hiroyuki Aburatani, and Koji Tsuda. “CellTree: An R/Bioconductor Package to Infer the Hierarchical Structure of Cell Populations from Single-Cell RNA-Seq Data.” BMC Bioinformatics 17, no. 1 (2016): 363. https://doi.org/10.1186/s12859-016-1175-6.
</details>

- <a name="tscan">[TSCAN](https://bioconductor.org/packages/TSCAN/)</a> - pseudo-time reconstruction for scRNA-seq. Clustering first, then minimum spanning tree over cluster centers. Cells are projected to the tree (PCA) to determine their pseudo-time and order. R package that includes GUI. <details>
    <summary>Paper</summary>
    Ji, Zhicheng, and Hongkai Ji. “TSCAN: Pseudo-Time Reconstruction and Evaluation in Single-Cell RNA-Seq Analysis.” Nucleic Acids Research 44, no. 13 (2016): e117. https://doi.org/10.1093/nar/gkw430.
</details>

- <a name="wishbone">[Wishbone](https://github.com/ManuSetty/wishbone)</a> - ordering scRNA-seq along bifurcating developmental trajectories. Nearest-neighbor graphs to capture developmental distances using shortest paths. Solves short-circuits by low-dimensional projection using diffusion maps. Waypoints as guides for building the trajectory. Detailed and comprehensive Methods description. Supersedes [Wanderlust](#wanderlust). Comparison with [SCUBA](#scuba), [Monocle](#monocle). <details>
    <summary>Paper</summary>
    Setty, Manu, Michelle D. Tadmor, Shlomit Reich-Zeliger, et al. “Wishbone Identifies Bifurcating Developmental Trajectories from Single-Cell Data.” Nature Biotechnology 34, no. 6 (2016): 637–45. https://doi.org/10.1038/nbt.3569.
</details>

- <a name="scuba">[SCUBA](https://github.com/gcyuan/SCUBA)</a> - single-cell clustering using bifurcation analysis. Cells may differentiate in a monolineage manner or may differentiate into multiple cell lineages, which is the bifurcation event - two new lineages. Methods. Matlab code. <details>
    <summary>Paper</summary>
    Marco, Eugenio, Robert L. Karp, Guoji Guo, et al. “Bifurcation Analysis of Single-Cell Gene Expression Data Reveals Epigenetic Landscape.” Proceedings of the National Academy of Sciences 111, no. 52 (2014): E5643–50. https://doi.org/10.1073/pnas.1408993111.
</details>

- <a name="monocle">[Monocle](https://cole-trapnell-lab.github.io/monocle-release/)</a> - Temporal ordering of single cell gene expression profiles. Independent Component Analysis to reduce dimensionality, Minimum Spanning Tree on the reduced representation and the longest path through it. <details>
    <summary>Paper</summary>
    Trapnell, Cole, Davide Cacchiarelli, Jonna Grimsby, et al. “The Dynamics and Regulators of Cell Fate Decisions Are Revealed by Pseudotemporal Ordering of Single Cells.” Nature Biotechnology 32, no. 4 (2014): 381–86. https://doi.org/10.1038/nbt.2859.
</details>

- <a name="wanderlust">Wanderlust</a> - graph-based trajectory detection, orders single cells along a one-dimensional, non-branching developmental trajectory. Starts from a user-defined "early cell". Shortest-path distances on kNN graphs, refined iteratively using random waypoint cells. Averaging over an ensemble of graphs removes short circuits. Tested on synthetic data and applied to mass cytometry (44 markers) of human bone marrow B cell lymphopoiesis. Trajectories are robust to parameters and consistent across individuals. Identifies early B cell progenitor subsets and coordination points of signaling rewiring. <details>
    <summary>Paper</summary>
    Bendall, Sean C., Kara L. Davis, El-ad David Amir, et al. “Single-Cell Trajectory Detection Uncovers Progression and Regulatory Coordination in Human B Cell Development.” Cell 157, no. 3 (2014): 714–25. https://doi.org/10.1016/j.cell.2014.04.005.
</details>

- <a name="stream">[STREAM](https://stream.pinellolab.partners.org/)</a> - trajectory analysis in both single-cell transcriptomic (scRNA-seq) and epigenomic (scATAC-seq) data. Ability to map new cells on reference trajectories. Exploration of cell type composition, relevant genes, TF binding dynamics. Modified Locally Linear Embedding (MLLE, on top PC components or variable genes) which preserves distances within local neighborhoods. Infers trajectories using Elastic Principal Graph implementation ([ElPiGraph](https://github.com/sysbio-curie/ElPiGraph.R)). Allows for setting root point. Compared (four metrics) with 10 trajectory inference methods out of over 50 ([Monocle2](#monocle-2), scTDA, [Wishbone](#wishbone), [TSCAN](#tscan), SLICER, [DPT](#dpt), GPFates, Mpath, [SCUBA](#scuba), [PHATE](#phate)), supplementary tables have methods details. For scATAC-seq, filter the data and focus on variable chromatin regions. [Bioconda](https://bioconda.github.io/recipes/stream/README.html) recipe, [Github](https://github.com/pinellolab/STREAM) - command-line, Jupyter notebook, Docker container. [Web version, visualization of published datasets](http://stream.pinellolab.org/). <details>
    <summary>Paper</summary>
    Chen, Huidong, Luca Albergante, Jonathan Y. Hsu, Caleb A. Lareau, Giosuè Lo Bosco, Jihong Guan, Shuigeng Zhou, et al. “Single-Cell Trajectories Reconstruction, Exploration and Mapping of Omics Data with STREAM.” Nature Communications 10, no. 1 (December 2019): 1903. https://doi.org/10.1038/s41467-019-09670-4.
</details>

- [single-cell-pseudotime](https://github.com/agitter/single-cell-pseudotime) - an overview of single-cell RNA-seq pseudotime estimation algorithms, comprehensive collection of links to software and accompanying papers, by Anthony Gitter

- [Supplementary Table 1 of comparison of 11 trajectory inference methods](Pseudotime_tools.png) from Huidong Chen et al., "Single-Cell Trajectories Reconstruction, Exploration and Mapping of Omics Data with STREAM" https://doi.org/10.1038/s41467-019-09670-4  Nature Communications 10, no. 1 (April 23, 2019)

### Networks

- Benchmarking of 11 scRNA-seq network inference methods. Top performers (PEARSON, PIDC, MERLIN, [SCENIC](#scenic)), middle (Inferelator, SCODE, LEAP, Scribe) and bottom (knnDREMI, SILGGM). Simple correlation works well. Imputation did not benefit network inference. Human, mouse, yeast data, using scRNA-seq and bulk data (minimal performance differences). Brief description of methods, gold standard, evaluation metrics. <details>
    <summary>Paper</summary>
    McCalla, Sunnie Grace, Alireza Fotuhi Siahpirani, Jiaxin Li, et al. “Identifying Strengths and Weaknesses of Methods for Computational Network Inference from Single-Cell RNA-Seq Data.” G3: Genes, Genomes, Genetics 13, no. 3 (2023): jkad004. https://doi.org/10.1093/g3journal/jkad004.
</details>

- Benchmarking of six scRNA-seq network inference methods (GENIE3, GRNBoost2, PPCOR, PIDC, GeneNet, CLR) based on their reproducibility (percentage of intersection, weighted Jaccard similarity) when applied to two independent datasets for the same biological conditions (human retina, T-cells in colorectal cancer, human hematopoiesis, Table 1). Other benchmarking studies: [Chen and Mar 2018](https://doi.org/10.1186/s12859-018-2217-z) and [Pratapa 2020](https://doi.org/10.1038/s41592-019-0690-6). Brief description of each method. For large (up to 100,000 links) networks, GENIE3 and GRNBoost2 perform best. For smaller (100-1000 links), GRNBoost2 and CLR perform best. [scNET Jupyter notebook](https://github.com/ComputationalSystemsBiology/scNET) implementing all analyses. <details>
    <summary>Paper</summary>
    Kang, Yoonjee, Denis Thieffry, and Laura Cantini. “Evaluating the Reproducibility of Single-Cell Gene Regulatory Network Inference Algorithms.” Frontiers in Genetics 12 (2021): 617282. https://doi.org/10.3389/fgene.2021.617282.
</details>

- <a name="hdwgcna">[hdWGCNA](https://github.com/smorabit/hdWGCNA)</a> - high-dimensional WGCNA for co-expression network analysis in scRNA-seq data. Integrates with [Seurat](#seurat) framework. Modules for gene module identification, network visualization, enrichment analysis, more. The concept of "metacell" (combining highly similar scRNA-seq profiles) to reduce sparsity. Module eigengenes (first PCs of the module's gene expression matrix), or alternatives ([UCell](#ucell), Seurat's algorithms). "Metaspots" for spatial transcriptomics. The EGAD neighbor-voting algorithm to predict pathways associated with gene modules. Applied to spatial transcriptomics of the mouse brain, isoform coexpression, autism spectrum disorders, Alzheimer disease. [Detailed documentation and vignettes](https://smorabit.github.io/hdWGCNA/). <details>
    <summary>Paper</summary>
    Morabito, Samuel, Fairlie Reese, Negin Rahimzadeh, Emily Miyoshi, and Vivek Swarup. “hdWGCNA Identifies Co-Expression Networks in High-Dimensional Transcriptomics Data.” Cell Reports Methods 3, no. 6 (June 2023): 100498. https://doi.org/10.1016/j.crmeth.2023.100498.
</details>

- <a name="schumannet">[scHumanNet](https://github.com/netbiolab/scHumanNet)</a> - scRNA-seq reference-guided (HumanNet-XC) network analysis ([SCINET](#scinet) algorithm). Data preprocessing using the ACTIONet package (imputation, transformation, normalization). Compared with five reference-free methods (rawPCC, [MetaCell](#metacell), [SAVER](#saver), GRNboost2, bigSCale2) and one reference-guided method (SCINET). Better defines cell type-specific genes, improves network properties. Differential network analysis. Visualization. Conda, R. <details>
    <summary>Paper</summary>
    Cha, Junha, Jiwon Yu, Jae-Won Cho, Martin Hemberg, and Insuk Lee. “scHumanNet: A Single-Cell Network Analysis Platform for the Study of Cell-Type Specificity of Disease Genes.” Nucleic Acids Research 51, no. 2 (2023): e8. https://doi.org/10.1093/nar/gkac1042.
</details>

- <a name="scira">[SCIRA](https://bioconductor.org/packages/SEPIRA/)</a> - infer tissue-specific regulatory networks using large-scale bulk RNA-seq, estimate regulatory activity. SEPIRA uses a greedy partial correlation framework to infer a regulatory network from GTeX data, TF-specific regulons used as target profiles in a linear regression model framework. Compared against [SCENIC](#scenic). Works even for small cell populations. Tested on three scRNA-seq datasets. A part of SEPIRA R package. <details>
    <summary>Paper</summary>
    Teschendorff, Andrew E., and Ning Wang. “Improved Detection of Tumor Suppressor Events in Single-Cell RNA-Seq Data.” npj Genomic Medicine 5, no. 1 (2020): 43. https://doi.org/10.1038/s41525-020-00151-y.
</details>

- <a name="pyscenic">[pySCENIC, Python fast implementation of single-cell network reconstruction, detailed computational protocol](https://github.com/aertslab/SCENICprotocol)</a>. `loom` format for scRNA-seq data, minimal filtering, network inference, module generation, motif enrichment, interactive visualization via [SCope](#scope). Docker/Singularity images available. Nextflow implementation. <details>
    <summary>Paper</summary>
    Van de Sande, Bram, Christopher Flerin, Kristofer Davie, et al. “A Scalable SCENIC Workflow for Single-Cell Gene Regulatory Network Analysis.” Nature Protocols 15, no. 7 (2020): 2247–76. https://doi.org/10.1038/s41596-020-0336-2.
</details>

- <a name="scinet">[SCINET](https://github.com/shmohammadi86/SCINET)</a> - reconstructing scRNA-seq networks by integrating a global reference interactome (PCNet, integrating 21 network databases and keeping interactions supported by at least two). Data preprocessing: imputation (regression-based), a rank-based inverse normal transformation to make expression levels of different genes comparable, inferring gene interaction likelihood, a subsampling scheme to infer cell population-specific interactions. Applied to snRNA-seq human prefrontal cortex data and scRNA-seq blood cell data. <details>
    <summary>Paper</summary>
    Mohammadi, Shahin, Jose Davila-Velderrain, and Manolis Kellis. “Reconstruction of Cell-Type-Specific Interactomes at Single-Cell Resolution.” Cell Systems 9, no. 6 (2019): 559-568.e4. https://doi.org/10.1016/j.cels.2019.10.007.
</details>

- Benchmarking of 17 association metrics for scRNA-seq (described in Supplementary Note). Functional coherence of gene coexpression networks and other networks. Measures of proportionality (related to the variance of the ratio between log-transformed gene expression vectors) perform best overall. [Code](https://github.com/skinnider/SCT-MoA), [dismay](https://github.com/skinnider/dismay) R package. <details>
    <summary>Paper</summary>
    Skinnider, Michael A., Jordan W. Squair, and Leonard J. Foster. “Evaluating Measures of Association for Single-Cell Transcriptomics.” Nature Methods 16, no. 5 (2019): 381–86. https://doi.org/10.1038/s41592-019-0372-4.
</details>

- <a name="scenic">[SCENIC](https://github.com/aertslab/SCENIC)</a> - single-cell network reconstruction and cell-state identification. Three modules: 1) [GENIE3](https://github.com/aertslab/GENIE3) - connect co-expressed genes and TFs using random forest regression; 2) RcisTarget - Refine them using cis-motif enrichment; 3) [AUCell](https://github.com/aertslab/AUCell) - assign activity scores for each network in each cell type. The R implementation of GENIE3 does not scale well with larger datasets; use arboreto instead, which is a much faster Python implementation. <details>
    <summary>Paper</summary>
    Aibar, Sara, Carmen Bravo González-Blas, Thomas Moerman, et al. “SCENIC: Single-Cell Regulatory Network Inference and Clustering.” Nature Methods 14, no. 11 (2017): 1083–86. https://doi.org/10.1038/nmeth.4463.
</details>

- <a name="sincera">[SINCERA](https://research.cchmc.org/pbge/sincera.html)</a> - identification of major cell types, the corresponding gene signatures and transcription factor networks. Pre-filtering (expression filter, cell specificity filter) improves inter-sample correlation and decreases inter-sample distance. Normalization: per-sample z-score, then trimmed mean across cells. Clustering (centered Pearson for distance, average linkage), and other metrics, permutation to assess clustering significance. Functional enrichment, cell type enrichment analysis, identification of cell signatures. TF networks and their parameters (disruptive fragmentation centrality, disruptive connection centrality, disruptive distance centrality). Example analysis of mouse lung cells at E16.5, Fluidigm, 9 clusters, comparison with [SNN-Cliq](#snn-cliq), [scLVM](#sclvm), SINGuLAR Analysis Toolset. Web-site: https://research.cchmc.org/pbge/sincera.html, [GitHub](https://github.com/xu-lab/SINCERA), [Data](https://lungmap.net/breath-entity-page/?entityType=none&entityId=&entityLabel=&experimentTypes[]=LMXT0000000016). <details>
    <summary>Paper</summary>
    Guo, Minzhe, Hui Wang, S. Steven Potter, Jeffrey A. Whitsett, and Yan Xu. “SINCERA: A Pipeline for Single-Cell RNA-Seq Profiling Analysis.” PLOS Computational Biology 11, no. 11 (2015): e1004575. https://doi.org/10.1371/journal.pcbi.1004575.
</details>

- <a name="rustscenic">[RustScenic](https://github.com/Ekin-Kahraman/rustscenic)</a> - Rust-backed Python toolkit for gene regulatory network inference, motif enrichment and per-cell regulon activity scoring in single-cell RNA-seq and multiome analysis. Accepts AnnData and includes an [interactive endothelial-cell example](https://ekin-kahraman.github.io/rustscenic/demo/endothelial/) using saved results. [API reference](https://ekin-kahraman.github.io/rustscenic/reference/), [validation and output differences](https://ekin-kahraman.github.io/rustscenic/validation/). Available on [PyPI](https://pypi.org/project/rustscenic/); Apache-2.0.

### RNA velocity

- <a name="veloviz">[VeloViz](https://github.com/JEFworks-Lab/veloviz)</a> - scRNA-seq 2D embedding using RNA velocity. R package, several tutorials. <details>
    <summary>Paper</summary>
    Atta, Lyla, Arpan Sahoo, and Jean Fan. “VeloViz: RNA Velocity-Informed Embeddings for Visualizing Cellular Trajectories.” Bioinformatics 38, no. 2 (2022): 391–96. https://doi.org/10.1093/bioinformatics/btab653.
</details>

- [RNA velocity estimation is affected by spliced/unspliced quantification approaches, exon/intron definitions](https://github.com/csoneson/rna_velocity_quant). Technical insights into RNA velocity calculations. Tested [alevin](#alevin), kallisto/bus, starsolo, cellranger for spliced/unspliced abundance estimation, on four public 10X genomics datasets. Large differences in inferred velocities, affecting biological interpretation. alevin_sep_gtr (index built on spliced transcripts and introns, introns extracted separately for each transcript isoform. Joint exonic/intronic quantification) yields results most aligned with expectations. [Code](https://github.com/csoneson/rna_velocity_quant). <details>
    <summary>Paper</summary>
    Soneson, Charlotte, Avi Srivastava, Rob Patro, and Michael B. Stadler. “Preprocessing Choices Affect RNA Velocity Results for Droplet scRNA-Seq Data.” PLOS Computational Biology 17, no. 1 (2021): e1008585. https://doi.org/10.1371/journal.pcbi.1008585.
</details>

- <a name="scvelo">[scVelo](https://scvelo.readthedocs.io/)</a> - more precise estimation of RNA velocity by solving the full transcriptional dynamics of splicing kinetics using a likelihood-based dynamical model. Description of steady-state (original), dynamical, and stochastic models. Ten-fold faster. <details>
    <summary>Paper</summary>
    Bergen, Volker, Marius Lange, Stefan Peidli, F. Alexander Wolf, and Fabian J. Theis. “Generalizing RNA Velocity to Transient Cell States Through Dynamical Modeling.” Nature Biotechnology 38, no. 12 (2020): 1408–14. https://doi.org/10.1038/s41587-020-0591-3.
</details>

- <a name="velocyto">[velocyto](http://velocyto.org/)</a> - RNA velocity, the time derivative of the gene expression state, estimated by the balance of spliced and unspliced mRNAs, and the mRNA degradation, in scRNA-seq (10X, inDrop, SMART-seq2, STRT/C1 protocols). Demonstrated on several datasets. [Brief video tutorial](https://youtu.be/EPTgF4EA2zY). Python and R implementation. <details>
    <summary>Paper</summary>
    La Manno, Gioele, Ruslan Soldatov, Amit Zeisel, et al. “RNA Velocity of Single Cells.” Nature 560, no. 7719 (2018): 494–98. https://doi.org/10.1038/s41586-018-0414-6.
</details>

- [RNA velocity software](https://docs.google.com/spreadsheets/d/1IPe2ozb1Mny8sLvJaSE57RJr3oruiBoSudAVhSH-O8M/edit#gid=586567397) - Google doc collecting references, by @AlbertVilella. [Tweet](https://twitter.com/AlbertVilella/status/1400396034505908226?s=20)

- [RNA velocity in bulk RNA-seq data](https://github.com/praneet1988/Inferring-and-Visualizing-RNA-Velocity-in-Bulk-RNA-SEQ)

- <a name="velociraptor">[velociraptor](https://bioconductor.org/packages/velociraptor/)</a> - an R wrapper of [scVelo](#scvelo). [Tweet](https://twitter.com/BABSBioinformat/status/1339989828742594564?s=20).

## Differential expression

- Differential expression methods developed for bulk RNA-seq work better in scRNA-seq in accounting for between-sample variability. 18 gold standard scRNA-seq datasets with matched bulk RNA-seq. Detailed data description in Methods. 14 DE methods tested, area under the concordance curve. edgeR DESeq2, limma perform best. Wilcoxon and [MAST](#mast) - medium to low performance. [GitHub](https://github.com/neurorestore/DE-analysis). <details>
    <summary>Paper</summary>
    Squair, Jordan W., Matthieu Gautier, Claudia Kathe, Mark A. Anderson, Nicholas D. James, Thomas H. Hutson, Rémi Hudelle, et al. “Confronting False Discoveries in Single-Cell Differential Expression.” Nature Communications 12, no. 1 (September 28, 2021): 5692. https://doi.org/10.1038/s41467-021-25960-2.
</details>

- Comparison of 11 differential gene expression detection methods for scRNA-seq data. Variable performance, poor overlap. Brief description of the statistics of each method. Bulk RNA-seq methods perform well, edgeR is good and fast. [Table 1. Software tools for identifying DE genes using scRNA-seq data](https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-019-2599-6/tables/1). <details>
    <summary>Paper</summary>
    Wang, Tianyu, Boyang Li, Craig E. Nelson, and Sheida Nabavi. “Comparative Analysis of Differential Gene Expression Analysis Tools for Single-Cell RNA Sequencing Data.” BMC Bioinformatics 20, no. 1 (2019): 40. https://doi.org/10.1186/s12859-019-2599-6.
</details>

- [Comparison of 36 differential detection methods in scRNA-seq data](http://imlspenticton.uzh.ch:3838/conquer/). Prefiltering of low expressed genes is important. edgeRQLFDetRate performs best. The conquer database, scRNA-seq datasets as RDS objects. <details>
    <summary>Paper</summary>
    Soneson, Charlotte, and Mark D. Robinson. “Bias, Robustness and Scalability in Single-Cell Differential Expression Analysis.” Nature Methods 15, no. 4 (2018): 255–61. https://doi.org/10.1038/nmeth.4612.
</details>

- <a name="sctrial">[sctrial](https://github.com/TheOmarLab/sctrial)</a> - Python package for participant-level differential analysis of longitudinal scRNA-seq data from clinical trials and translational studies. Matches the estimand to the study design: difference-in-differences for two-arm longitudinal studies, paired within-participant change for single-arm studies, two-group comparison for cross-sectional studies. Cluster-robust and wild cluster bootstrap inference, cell-type abundance testing, gene set enrichment, power analysis. Built on AnnData. [Documentation](https://www.omar-lab.com/sctrial/). <details>
    <summary>Paper</summary>
    Vasanthakumari, Priyanka, Itzel Valencia, Maryam Ranjpour Aghmiouni, Bryan Magana, and Mohamed Omar. “sctrial: Participant-Level Differential Analysis for Longitudinal Single-Cell Experiments.” Preprint, bioRxiv, April 6, 2026. https://doi.org/10.64898/2026.04.02.716219.
</details>

- <a name="waddr">[waddR](https://bioconductor.org/packages/waddR/)</a> - R package for testing distributional differences, using 2-Wasserstein distance, decomposed into change in location, shape, size, proportion of zeros (CMH test). Methods for one/multiple replicates per condition. Compared with [scDD](#scdd), SigEMD. Fast. In real data, detects similar genes to edgeR plus additional revealing new biology. [GitHub](https://github.com/goncalves-lab/waddR). <details>
    <summary>Paper</summary>
    Schefzik, Roman, Julian Flesch, and Angela Goncalves. “Fast Identification of Differential Distributions in Single-Cell RNA-Sequencing Data with waddR.” Bioinformatics 37, no. 19 (2021): 3204–11. https://doi.org/10.1093/bioinformatics/btab226.
</details>

- <a name="muscat">[muscat](https://github.com/HelenaLC/muscat)</a> - differential state (DS) analysis of multi-sample, multi-condition scRNA-seq data, detecting condition-specific expression changes within cell subpopulations. Flexible reference-anchored simulation framework (negative binomial; differential mean, proportion, modality). Benchmarking of 15 DS methods: pseudobulk aggregation (edgeR, limma-voom, limma-trend), cell-level mixed models, Anderson-Darling tests, [scDD](#scdd), [MAST](#mast). Aggregation-based methods are fast and show stable high performance. Mixed models perform similarly but are much slower. Methods comparing full distributions perform poorly. About 100 cells per subpopulation per sample suffice for aggregation methods. Applied to cortex of lipopolysaccharide-treated mice. R package. <details>
    <summary>Paper</summary>
    Crowell, Helena L., Charlotte Soneson, Pierre-Luc Germain, et al. “Muscat Detects Subpopulation-Specific State Transitions from Multi-Sample Multi-Condition Single-Cell Transcriptomics Data.” Nature Communications 11, no. 1 (2020): 6077. https://doi.org/10.1038/s41467-020-19894-4.
</details>

- <a name="singlecellhaystack">[singleCellHaystack](https://cran.r-project.org/web/packages/singleCellHaystack/index.html)</a> - prediction of differentially expressed genes in scRNA-seq data in a multi-dimensional space, without explicit clustering. Grid in a multi-dimensional space, estimation of a reference distribution, comparing gene distribution at each grid point vs. reference using Kullback-Leibler divergence. Permutation to estimate significance. Compared with [DEsingle](#desingle), EMDomics, [scDD](#scdd), edgeR, [Monocle2](#monocle-2), [Seurat](#seurat) on synthetic ([Splatter](#splatter)) and experimental scRNA-seq data ([Tabula Muris](#tabula-muris)), including spatial transcriptomics. Input - binarized expression matrix. Very fast. An R package, [GitHub](https://github.com/alexisvdb/singleCellHaystack). <details>
    <summary>Paper</summary>
    Vandenbon, Alexis, and Diego Diez. “A Clustering-Independent Method for Finding Differentially Expressed Genes in Single-Cell Transcriptome Data.” Nature Communications 11, no. 1 (2020): 4318. https://doi.org/10.1038/s41467-020-17900-3.
</details>

- Logistic regression for scRNA-seq differential analysis. For each gene, predicts cell group labels from transcript quantifications, unifying differential gene expression and differential transcript usage testing, including isoform switching. For 3'-end data, uses transcript compatibility counts (TCCs) from pseudoalignment, a quantification-free analysis (detects CD45 isoform differences in 10x T cell data). Outperforms other scRNA-seq differential expression methods in simulations (compared with [Monocle](#monocle), DESeq2, [MAST](#mast), [SCDE](#scde)). Applied to myoblast differentiation, embryonic, and PBMC data. [Code to reproduce analyses](https://github.com/pachterlab/NYMP_2018). <details>
    <summary>Paper</summary>
    Ntranos, Vasilis, Lynn Yi, Páll Melsted, and Lior Pachter. “A Discriminative Learning Approach to Differential Expression Analysis for Single-Cell RNA-Seq.” Nature Methods 16, no. 2 (2019): 163–66. https://doi.org/10.1038/s41592-018-0303-9.
</details>

- <a name="desingle">[DEsingle](https://bioconductor.org/packages/DEsingle/)</a> - an R package for detecting three types of differentially expressed genes in scRNA-seq data. Using Zero Inflated Negative Binomial distribution to distinguish true zeros from dropouts. Differential expression status (difference in the proportion of real zeros), DE abundance (typical DE without proportion of zeros change), DE general (both DE and proportion of zeros change). The majority of information is in [supplementary material](https://academic.oup.com/bioinformatics/article/34/18/3223/4983067#supplementary-data). <details>
    <summary>Paper</summary>
    Miao, Zhun, Ke Deng, Xiaowo Wang, and Xuegong Zhang. “DEsingle for Detecting Three Types of Differential Expression in Single-Cell RNA-Seq Data.” Bioinformatics 34, no. 18 (2018): 3223–24. https://doi.org/10.1093/bioinformatics/bty332.
</details>

- Comparison of methods for scRNA-seq differential expression analysis: [MAST](#mast), [SCDE](#scde), [Monocle](#monocle), D3E, and bulk DESeq and edgeR. scRNA-seq challenges. Description of each method. [scDD](#scdd) R package to generate simulated data. No method is perfect. Bulk methods (DESeq and edgeR) perform comparably. <details>
    <summary>Paper</summary>
    Dal Molin, Alessandra, Giacomo Baruzzo, and Barbara Di Camillo. “Single-Cell RNA-Sequencing: Assessment of Differential Expression Analysis Methods.” Frontiers in Genetics 8 (2017): 62. https://doi.org/10.3389/fgene.2017.00062.
</details>

- <a name="scdd">[scDD](https://github.com/kdkorthauer/scDD)</a> R package to identify differentially expressed genes in single cell RNA-seq data. Accounts for unobserved data. Four types of differential expression (DE, DP, DM, DB, see paper). <details>
    <summary>Paper</summary>
    Korthauer, Keegan D., Li-Fang Chu, Michael A. Newton, et al. “A Statistical Approach for Identifying Differential Distributions in Single-Cell RNA-Seq Experiments.” Genome Biology 17, no. 1 (2016): 222. https://doi.org/10.1186/s13059-016-1077-y.
</details>

- <a name="mast">[MAST](https://github.com/RGLab/MAST)</a> - scRNA-seq DEG analysis. CDR - the fraction of genes that are detectably expressed in each cell - added to the hurdle model that explicitly parameterizes distributions of expressed and non-expressed genes. Generalized linear model, log2(TPM+1), Gaussian. Regression coeffs are estimated using Bayesian approach. Variance shrinkage, gamma distribution. <details>
    <summary>Paper</summary>
    Finak, Greg, Andrew McDavid, Masanao Yajima, et al. “MAST: A Flexible Statistical Framework for Assessing Transcriptional Changes and Characterizing Heterogeneity in Single-Cell RNA Sequencing Data.” Genome Biology 16, no. 1 (2015): 278. https://doi.org/10.1186/s13059-015-0844-5.
</details>

- <a name="scde">[SCDE](https://hms-dbmi.github.io/scde/index.html)</a> - Stochasticity of gene expression, high drop-out rate. A mixture model of two processes - detected expression and drop-out failure modeled as low-magnitude Poisson. Drop-out rate depends on the expected expression and can be approximated by logistic regression. <details>
    <summary>Paper</summary>
    Kharchenko, Peter V., Lev Silberstein, and David T. Scadden. “Bayesian Approach to Single-Cell Differential Expression Analysis.” Nature Methods 11, no. 7 (2014): 740–42. https://doi.org/10.1038/nmeth.2967.
</details>

- <a name="samstrt">[SAMstrt](https://github.com/shka/R-SAMstrt)</a> - R package for spike-in-based normalization and differential expression in single-cell transcriptomes. Extension of SAMseq (Poisson resampling, nonparametric statistics), with sequencing depth estimated from spike-ins, assuming equal spike-in molecules per cell. Accounts for differences in total transcript counts between cells. Estimates transcripts per cell from the initial spike-in concentration. Input - read count matrix including spike-in rows. Demonstrated on STRT data from mouse embryonic stem cells and fibroblasts, compared with SAMseq. Does not correct for gene length or GC-content bias. <details>
    <summary>Paper</summary>
    Katayama, Shintaro, Virpi Töhönen, Sten Linnarsson, and Juha Kere. “SAMstrt: Statistical Test for Differential Expression in Single-Cell Transcriptome with Spike-in Normalization.” Bioinformatics 29, no. 22 (2013): 2943–45. https://doi.org/10.1093/bioinformatics/btt511.
</details>

### Differential abundance

- <a name="milo">[Milo](https://github.com/MarioniLab/miloR)</a> - an R package for differential abundance testing on scRNA-seq data between two groups or multiple conditions. Building a graph on the first 40 components of PCA, defining neighborhoods using a graph sampling algorithm. Each neighborhood (partially overlapping, in contrast to discrete clustering) contains cells from different conditions - differential abundance is tested using a negative binomial GLM. Tested on simulated datasets (dyntoy), a time course of mouse thymic epithelial cells development, liver cirrhosis analysis. Replicated datasets needed, batch corrected. Competitors: [DA-seq](https://github.com/KlugerLab/DAseq), [Cydar](https://bioconductor.org/packages/cydar/). [Code to reproduce results for the paper](https://github.com/MarioniLab/milo_analysis_2020). <details>
    <summary>Paper</summary>
    Dann, Emma, Neil C. Henderson, Sarah A. Teichmann, Michael D. Morgan, and John C. Marioni. “Differential Abundance Testing on Single-Cell Data Using k-Nearest Neighbor Graphs.” Nature Biotechnology 40, no. 2 (2022): 245–53. https://doi.org/10.1038/s41587-021-01033-z.
</details>

## Downstream analysis

- <a name="irgsea">[irGSEA](https://github.com/chuiqin/irGSEA)</a> - R package for GSEA analysis of scRNA-seq data, differentially expressed genes between clusters. Input - [Seurat](#seurat) object. <details>
    <summary>Paper</summary>
    Fan, Chuiqin, Fuyi Chen, Yuanguo Chen, et al. “irGSEA: The Integration of Single-Cell Rank-Based Gene Set Enrichment Analysis.” Briefings in Bioinformatics 25, no. 4 (2024): bbae243. https://doi.org/10.1093/bib/bbae243.
</details>

- <a name="two-sigma-g">[TWO-SIGMA-G](https://github.com/edvanburen/twosigma)</a> - competitive gene set testing for scRNA-seq. Gene-level statistics from TWO-SIGMA (mixed-effects zero-inflated negative binomial regression; handles covariates, within-sample cell-cell correlation). Set-level Wilcoxon rank-sum test adjusted for inter-gene correlation, estimated from model residuals. Reports directionality (up/down). In simulations, preserves type-I error and has higher power than CAMERA, [MAST](#mast), iDEA, PAGE. Applied to HIV-infected humanized mouse and human Alzheimer's disease brain data. Part of the twosigma R package (twosigmag function). <details>
    <summary>Paper</summary>
    Van Buren, Eric, Ming Hu, Liang Cheng, et al. “TWO-SIGMA-G: A New Competitive Gene Set Testing Framework for scRNA-Seq Data Accounting for Inter-Gene and Cell–Cell Correlation.” Briefings in Bioinformatics 23, no. 3 (2022): bbac084. https://doi.org/10.1093/bib/bbac084.
</details>

- <a name="hotspot">[Hotspot](https://github.com/YosefLab/Hotspot)</a> - a Python package for gene module identification in scRNA-seq data. Graph-based procedure, informative modules from co-variable genes in groups of cells (biological proximity, local autocorrelation within a KNN similarity graph, can be defined using multiple metrics, including spatial). Three steps: compute a similarity map, select informative genes exhibiting non-random variation within the similarity map, group these genes into modules. Benchmarked against WGCRNA and GRNBoost. <details>
    <summary>Paper</summary>
    DeTomaso, David, and Nir Yosef. “Hotspot Identifies Informative Gene Modules across Modalities of Single-Cell Genomics.” Cell Systems 12, no. 5 (May 2021): 446-456.e9. https://doi.org/10.1016/j.cels.2021.04.005.
</details>

- <a name="evasc">[EVAsc](https://github.com/edavis71/scEVA)</a> - Expression Variation Analysis in Single Cells, differential variation of expression in gene sets for scRNA-seq between experimental conditions. Kendall-Tau dissimilarity to detect dysregulated genes, then pathways. <details>
    <summary>Paper</summary>
    Davis-Marcisak, Emily F., Thomas D. Sherman, Pranay Orugunta, et al. “Differential Variation Analysis Enables Detection of Tumor Heterogeneity Using Single-Cell RNA-Sequencing Data.” Cancer Research 79, no. 19 (2019): 5102–12. https://doi.org/10.1158/0008-5472.can-18-3882.
</details>

### CNV

- <a name="chromoscope">[chromoscope](https://github.com/hms-dbmi/chromoscope)</a> - multi-omics circular visualization of cancer genomes. A browser-based application (Python, Jupyter notebook support). Multi-sample view, genome view, variant view, breakpoint view. Implemented using the Gosling library, Python package available. Input: BEDPE (structural variants), TSV (CNVs, driver mutations), VCF, BAM. [Web demo](https://chromoscope.bio/), [Documentation](https://chromoscope.bio/docs/#/). <details>
    <summary>Paper</summary>
    L’Yi, Sehi, Dominika Maziec, Victoria Stevens, et al. “Chromoscope: Interactive Multiscale Visualization for Structural Variation in Human Genomes.” Nature Methods 20, no. 12 (2023): 1834–35. https://doi.org/10.1038/s41592-023-02056-x.
</details>

- <a name="numbat">[Numbat](https://github.com/kharchenkolab/numbat)</a> - Numbat is a haplotype-aware CNV caller from single-cell and spatial transcriptomics data. It integrates signals from gene expression, allelic ratio, and population-derived haplotype information to accurately infer allele-specific CNVs in single cells and reconstruct their lineage relationship. <details>
    <summary>Paper</summary>
    Gao, Teng, Ruslan Soldatov, Hirak Sarkar, et al. “Haplotype-Aware Analysis of Somatic Copy Number Variations from Single-Cell Transcriptomes.” Nature Biotechnology 41, no. 3 (2023): 417–26. https://doi.org/10.1038/s41587-022-01468-y.
</details>

- <a name="scevan">[SCEVAN](https://github.com/AntonioDeFalco/SCEVAN)</a> - R package that automatically classifies the cells in the scRNA data by segregating non-malignant cells of tumor microenvironment from the malignant cells. It also infers the copy number profile of malignant cells, identifies subclonal structures and analyses the specific and shared alterations of each subpopulation. <details>
    <summary>Paper</summary>
    De Falco, Antonio, Francesca Caruso, Xiao-Dong Su, Antonio Iavarone, and Michele Ceccarelli. “A Variational Algorithm to Detect the Clonal Copy Number Substructure of Tumors from scRNA-Seq Data.” Nature Communications 14, no. 1 (February 25, 2023): 1074. https://doi.org/10.1038/s41467-023-36790-9.
</details>

- <a name="copykat">[CopyKAT](https://github.com/navinlabcode/copykat)</a> - CopyKAT (Copynumber Karyotyping of Tumors) is a computational tool using integrative Bayesian approaches to identify genome-wide aneuploidy at 5MB resolution in single cells to separate tumor cells from normal cells, and tumor subclones using high-throughput sc-RNAseq data. <details>
    <summary>Paper</summary>
    Gao, Ruli, Shanshan Bai, Ying C. Henderson, et al. “Delineating Copy Number and Clonal Substructure in Human Tumors from Single-Cell Transcriptomes.” Nature Biotechnology 39, no. 5 (2021): 599–608. https://doi.org/10.1038/s41587-020-00795-2.
</details>

- <a name="casper">[CaSpER](https://github.com/akdess/CaSpER)</a> - identification of CNVs from RNA-seq data, bulk and single-cell (full-transcript only, like SMART-seq). Utilizes multi-scale smoothed global gene expression profile and B-allele frequency (BAF) signal profile, detects concordant shifts in signal using a 5-state HMM (homozygous deletion, heterozygous deletion, neutral, one-copy-amplification, high-copy-amplification). Reconstructs subclonal CNV architecture for scRNA-seq data. Tested on GBM scRNA-seq, TCGA, other. Compared with HoneyBADGER. R code and tutorials. <details>
    <summary>Paper</summary>
    Serin Harmanci, Akdes, Arif O. Harmanci, and Xiaobo Zhou. “CaSpER Identifies and Visualizes CNV Events by Integrative Analysis of Single-Cell or Bulk RNA-Sequencing Data.” Nature Communications 11, no. 1 (2020): 89. https://doi.org/10.1038/s41467-019-13779-x.
</details>

- CNV estimation algorithm in scRNA-seq data - moving 100-gene window, deviation of expression from the chromosome average. Details in Methods. <details>
    <summary>Paper</summary>
    Tirosh, Itay, Andrew S. Venteicher, Christine Hebert, et al. “Single-Cell RNA-Seq Supports a Developmental Hierarchy in Human Oligodendroglioma.” Nature 539, no. 7628 (2016): 309–13. https://doi.org/10.1038/nature20123.
</details>

- <a name="infercnv">[infercnv](https://github.com/broadinstitute/infercnv)</a> - Inferring copy number alterations from tumor single cell RNA-Seq data, as compared with a set of reference normal cells. Positional expression intensity comparison. [Documentation](https://github.com/broadinstitute/inferCNV/wiki).

### SNV

- Allele-specific expression of SNVs from 10X scRNA-seq data. Feasibility of calling SNVs from the 3'-based library preparation. Filtering by expressed genes, minimum number of reads (3, 5, 10). GATK, SeattleSeq for annotation. <details>
    <summary>Paper</summary>
    Prashant, N. M., Hongyu Liu, Pavlos Bousounis, et al. “Estimating the Allele-Specific Expression of SNVs From 10× Genomics Single-Cell RNA-Sequencing Data.” Genes 11, no. 3 (2020): 240. https://doi.org/10.3390/genes11030240.
</details>

- Benchmarking of 7 SNV calling tools (SAMtools, GATK, CTAT, FreeBayes, MuTect2, Strelka2, VarScan2) on simulated and real scRNA-seq data (SMART-seq2, 10x). Performance depends on read depth, variant allele frequency, genomic context. SAMtools is the most sensitive, especially with few reads or low allele frequency, but less specific in introns and high-identity regions. Strelka2 is consistently good with sufficient reads, FreeBayes with high allele frequencies, CTAT handles FASTQ input. Much lower sensitivity on 10x data, where FreeBayes is the most sensitive but less precise. [Code](https://github.com/fenglin0/benchmarking_variant_callers). <details>
    <summary>Paper</summary>
    Liu, Fenglin, Yuanyuan Zhang, Lei Zhang, et al. “Systematic Comparative Analysis of Single-Nucleotide Variant Detection Methods from Single-Cell RNA Sequencing Data.” Genome Biology 20, no. 1 (2019): 242. https://doi.org/10.1186/s13059-019-1863-4.
</details>

- <a name="varclust">[VarClust](https://github.com/fasterius/VarClust)</a> - clustering of single cells by single nucleotide variants called from scRNA-seq data. STAR 2-pass alignment, GATK RNA-seq Best Practices variant calling, snpEff annotation. Genotype-centric pairwise similarity score, hierarchical clustering. Excluding low-impact and dbSNP variants improves clustering. Applied to breast cancer and glioblastoma datasets. Variant-based subpopulations agree with expression-based cell types. Lymph node metastases are less heterogeneous than primary tumors. Neoplastic clusters carry more variable genotypes in driver genes. Complements gene expression analysis of tumor heterogeneity. Python package. <details>
    <summary>Paper</summary>
    Fasterius, Erik, Mathias Uhlén, and Cristina Al-Khalili Szigyarto. “Single-Cell RNA-Seq Variant Analysis for Exploration of Genetic Heterogeneity in Cancer.” Scientific Reports 9, no. 1 (2019): 9524. https://doi.org/10.1038/s41598-019-45934-1.
</details>

- <a name="ssrge">[SSrGE](https://github.com/lanagarmire/SSrGE)</a> - identifying subpopulations and linking genotype to phenotype using single nucleotide variants (SNVs) called from scRNA-seq reads (GATK). LASSO regression of gene expression on SNVs (optionally CNVs) selects effective expressed SNVs (eeSNVs). Five cancer scRNA-seq datasets; clustering (PCA or factor analysis with k-means or agglomerative clustering, [SIMLR](#simlr)) evaluated by adjusted mutual information, ARI, V-measure. eeSNVs separate subpopulations better than gene expression. Bipartite cell-eeSNV graphs for visualization; ranking of eeSNVs and genes (HLA genes top-ranked). Also integrates DNA methylation-derived SNVs with scRNA-seq from the same cells. <details>
    <summary>Paper</summary>
    Poirion, Olivier, Xun Zhu, Travers Ching, and Lana X. Garmire. “Using Single Nucleotide Variations in Single-Cell RNA-Seq to Identify Subpopulations and Genotype-Phenotype Linkage.” Nature Communications 9, no. 1 (2018): 4892. https://doi.org/10.1038/s41467-018-07170-5.
</details>

### Splicing

- <a name="sicilian">[SICILIAN](https://github.com/salzmanlab/SICILIAN)</a> (SIngle Cell precIse spLice estImAtioN) - splice junction from bulk and scRNA-seq data. Deconvolves biochemical and computational noise, uses generalized linear modeling with various read mapping features as predictors. Input: a BAM file from a splice-aware aligner (e.g., STAR). Three steps: (1) assign a statistical score to each junctional read’s alignment to quantify the likelihood that the read alignment is truly from RNA expression; (2) aggregate read scores to summarize the likelihood that a given junction is a true positive; and (3) report single-cell resolved junction expression quantification, corrected for multiple hypotheses testing. Higher accuracy on simulated data, improves concordance between matched scRNA-seq and bulk datasets, biological replicates. Python and R implementation. <details>
    <summary>Paper</summary>
    Dehghannasiri, Roozbeh, Julia Eve Olivieri, Ana Damljanovic, and Julia Salzman. “Specific Splice Junction Detection in Single Cells with SICILIAN.” Genome Biology 22, no. 1 (2021): 219. https://doi.org/10.1186/s13059-021-02434-8.
</details>

### Isoforms, Transposable elements

See [Isoforms, Transposable elements](https://github.com/mdozmorov/RNA-seq_notes#isoforms-transposable-elements) in [RNA-seq_notes](https://github.com/mdozmorov/RNA-seq_notes)

## Annotation, subpopulation identification

- Review of scRNA-seq cell type annotation methods. Table 1 - tools grouped by methods, each described in the text. Table 2 - annotation databases, [CellMarker](#cellmarker) and [PanglaoDB](#panglaodb) are the largest. Table 3 - tools and cell types used for benchmarking. <details>
    <summary>Paper</summary>
    Pasquini, Giovanni, Jesus Eduardo Rojo Arias, Patrick Schäfer, and Volker Busskamp. “Automated Methods for Cell Type Annotation on scRNA-Seq Data.” Computational and Structural Biotechnology Journal 19 (2021): 961–69. https://doi.org/10.1016/j.csbj.2021.01.015.
</details>

- <a name="archmap">[ArchMap](https://www.archmap.bio/#/)</a> - web tool for reference-based annotation and analysis of single-cell datasets. References: Brain, Lung, Immune, Heart, custom support (h5ad format). The scArches query mapping method, other Python tools [scVI](#scvi), scANVI, scPoli. [CellxGene](#cellxgene) plug-in for post-mapping visualization and marker gene identification. Input: rds or h5ad formats. 200K cells limitation but allows for merging the results. Analysis on the secured cloud. Alternatives: [scGPT Hub](https://d2mbe4tl4t5k5v.cloudfront.net/), [CellTypist](https://www.celltypist.org/). [GitHub](https://github.com/theislab/archmap). <details>
    <summary>Paper</summary>
    Lotfollahi, Mohammad, Chelsea Bright, Ronald Skorobogat, et al. “ArchMap Is a Web-Based Platform for Reference-Based Analysis of Single-Cell Datasets.” Nature Genetics 58, no. 10 (2026): 2469–73. https://doi.org/10.1038/s41588-026-02756-y.
</details>

- <a name="pan-human-azimuth">[Pan-human Azimuth](https://github.com/satijalab/panhumanpy)</a> - human cell type annotation (identity and confidence score, also tissue of origin), 8-level hierarchies (Unknown available). Supervised neural network (embedding module 128 dimensions, hierarchically organized classification modules, focal loss suitable for class imbalance), trained on 23 tissues and more than 27 million cells. Outperforms [scGPT](#scgpt), [SCimilarity](#scimilarity), scBaseCamp. Applicable to spatial transcriptomics. Cloud, R, and Python [panhumanpy](https://pypi.org/project/panhumanpy/) interface. <details>
    <summary>Paper</summary>
    Sarkar, Sourav, Zhuoyan Li, Gesmira Molla, et al. “Organism-Scale Annotation with Pan-Human Azimuth.” Preprint, bioRxiv, July 21, 2026. https://doi.org/10.64898/2026.07.16.738997.
</details>

- <a name="mllmcelltype">[mLLMCelltype](https://github.com/cafferychen777/mLLMCelltype)</a> - An iterative multi-LLM consensus framework for cell type annotation in single-cell RNA sequencing data. By leveraging multiple large language models (GPT, Claude, Gemini, Qwen), it significantly improves annotation accuracy while providing transparent uncertainty quantification. Features include structured deliberation process, hallucination reduction through cross-model evaluation, robust performance with imperfect marker gene lists, and seamless integration with [Scanpy](#scanpy)/Seurat workflows. Available in both R and Python implementations. <details>
    <summary>Paper</summary>
    Yang, Chen, Xianyang Zhang, and Jun Chen. “Large Language Model Consensus Substantially Improves the Cell Type Annotation Accuracy for scRNA-Seq Data.” Communications Biology 9, no. 1 (2026): 1577. https://doi.org/10.1038/s42003-026-10420-8.
</details>

- <a name="cytetype">[CyteType](https://github.com/NygenAnalytics/CyteType)</a> - scRNA-seq cell annotation using open and closed-weights LLMs (16 total, Claude, GPT perform best). Five agents: contextualizer, annotator, reviewer, literature and clinical relevance, summarizer. Previous development - CyteOnto, a semantic similarity framework. Outperforms GPTCellType, [CellTypist](#celltypist), [SingleR](#singler). Python (AnnData compatible): https://github.com/NygenAnalytics/CyteType, R ([Seurat](#seurat) compatible): https://github.com/NygenAnalytics/CyteTypeR. <details>
    <summary>Paper</summary>
    Ahuja, Gautam, Alex Antill, Yi Su, et al. “Multi-Agent AI Enables Evidence-Based Cell Annotation in Single-Cell Transcriptomics.” Preprint, bioRxiv, November 7, 2025. https://doi.org/10.1101/2025.11.06.686964.
</details>

- <a name="scimilarity">[SCimilarity](https://github.com/Genentech/scimilarity)</a> - cell type annotation based on SCimilarity score. A deep learning model using one fully connected encoder (reduced dimensionality to 128) and one decoder, reusing the network three times per training triplet, heavy dropout regularization. Optimizing two objectives: a supervised triplet loss function used for embedding and an unsupervised mean squared error loss function for preserving variation across gene expression profiles. Trained on 22.7M cells from 399 10x Genomics scRNA-seq studies. Uses Cell Ontology terms, only normal cells (cancer cells and cell lines excluded). Can be used for data integration, outperforms Harmony, [scVI](#scvi), scArches. Query cells can be matched to the full spectrum of cells, or a tissue-specific subset. [Detailed documentation and tutorial](https://genentech.github.io/scimilarity/index.html), using the pretrained model does not require GPU. <details>
    <summary>Paper</summary>
    Heimberg, Graham, Tony Kuo, Daryle J. DePianto, et al. “A Cell Atlas Foundation Model for Scalable Search of Similar Human Cells.” Nature 638, no. 8052 (2025): 1085–94. https://doi.org/10.1038/s41586-024-08411-y.
</details>

- <a name="hicat">[HiCAT](https://github.com/combio-dku/HiCAT)</a> - hierarchical, marker-based cell-type identifier using gene set analysis for statistical marker scoring. Major-minor-subtype classification as a three-level taxonomy tree. Best for immune-cell annotations. Six steps: 1. PCA and clustering, 2. marker counting and gene set analysis scoring, 3. unknown cluster detection, 4. Gaussian mixture model-based correction, 5. rejecting unclear cells, 6. kNN-based correction. Tested on eight normal and cancer single-cell datasets, including BRCA. Input: cell x gene matrix and taxonomy tree & subset markers. [Cell marker database](https://www.rndsystems.com/resources/cell-markers). Python, [R wrapper](https://github.com/combio-dku/HiCAT). <details>
    <summary>Paper</summary>
    Lee, Joongho, Minsoo Kim, Keunsoo Kang, Chul-Su Yang, and Seokhyun Yoon. “Hierarchical Cell-Type Identifier Accurately Distinguishes Immune-Cell Subtypes Enabling Precise Profiling of Tissue Microenvironment with Single-Cell RNA-Sequencing.” Briefings in Bioinformatics 24, no. 2 (2023): bbad006. https://doi.org/10.1093/bib/bbad006.
</details>

- <a name="tricycle">[tricycle](https://github.com/hansenlab/tricycle)</a> - transfer learning approach to learn cell cycle PCA projections from a reference dataset and project new data on it. Combining the biology of the cell cycle, the mathematical properties of PCA of unimodal periodicity of genes associated with cell cycle. [Tweet](https://twitter.com/loyalgoff/status/1379806742167527427?s=20). <details>
    <summary>Paper</summary>
    Zheng, Shijie C., Genevieve Stein-O’Brien, Jonathan J. Augustin, et al. “Universal Prediction of Cell-Cycle Position Using Transfer Learning.” Genome Biology 23, no. 1 (2022): 41. https://doi.org/10.1186/s13059-021-02581-y.
</details>

- <a name="igrabski-scrnaseq-cell-type">[igrabski/scRNAseq-cell-type](https://github.com/igrabski/scRNAseq-cell-type)</a> - A statistical approach for cell type annotation from scRNA-seq data. Considers all genes, uses a latent variable model to define cell-type-specific barcodes and probabilistically annotates cell type identity, while accounting for batch effects. Methods, modeling gene-specific distribution using off-low, off-high, on states from scRNA expression bimodal distribution. Train the model using reference data from the [PanglaoDB](#panglaodb) https://panglaodb.se/, tested the method on the PBMC, colon, and brain scRNA-seq datasets. Clustering methods tend to overcluster, marker genes are unreliable due to sparsity. Outperforms [scmap](#scmap), CaSTLe, [SingleR](#singler), [Garnett](#garnett), [CellAssign](#cellassign). [R code](https://github.com/igrabski/scRNAseq-cell-type), [Tweet](https://twitter.com/rafalab/status/1341771349254135808?s=20). <details>
    <summary>Paper</summary>
    Grabski, Isabella N., and Rafael A. Irizarry. “A Probabilistic Gene Expression Barcode for Annotation of Cell Types from Single-Cell RNA-Seq Data.” Biostatistics 23, no. 4 (2022): 1150–64. https://doi.org/10.1093/biostatistics/kxac021.
</details>

- <a name="celltypist">[CellTypist](https://www.celltypist.org/)</a> - machine learning tool for precise cell type annotation, immune cell types. Trained on 20 tissues with harmonized cell type labels, hierarchy of 45 cell types. L2-regularized logistic regression, machine learning framework, gradient descent, 30 epochs. [Scanpy](#scanpy) pipeline, batch correction using [bbknn](https://github.com/Teichlab/bbknn), markers detection using [rbcde](https://github.com/Teichlab/rbcde). [GitHub](https://github.com/Teichlab/celltypist). <details>
    <summary>Paper</summary>
    Domínguez Conde, C., C. Xu, L. B. Jarvis, et al. “Cross-Tissue Immune Cell Analysis Reveals Tissue-Specific Features in Humans.” Science 376, no. 6594 (2022): eabl5197. https://doi.org/10.1126/science.abl5197.
</details>

- <a name="azimuth">[Azimuth](https://azimuth.hubmapconsortium.org/)</a> - Mapping query scRNA-seq dataset to multimodal references and assigning cell types. Supervised principal component analysis to identify a projection of the query dataset that maximally captures the structure defined by the WNN graph. Combined with the anchor-based framework, allows projection on the previously defined reference [UMAP](#umap) visualization. Human PBMC, motor cortex, pancreas, mouse motor cortex references. [Online apps](https://azimuth.hubmapconsortium.org/). <details>
    <summary>Paper</summary>
    Hao, Yuhan, Stephanie Hao, Erica Andersen-Nissen, et al. “Integrated Analysis of Multimodal Single-Cell Data.” Cell 184, no. 13 (2021): 3573-3587.e29. https://doi.org/10.1016/j.cell.2021.04.048.
</details>

- <a name="sctyper">[scTyper](https://github.com/omicsCore/scTyper)</a> - cell- or cluster typing analysis of scRNA-seq data. Includes scTyper.db and [CellMarker](#cellmarker) databases with literature-curated 213 cell marker sets (malignant cells, cancer-associated fibroblasts, 149 immune cells). Three enrichment methods (Nearest template prediction NTP, gene set enrichment analysis GSEA, average expression values). DNA copy number inference ([inferCNV](#infercnv), removing gene clusters) for malignant cell typing. Supports 10X Genomics CellRanger and the [Seurat](#seurat) package using the corresponding modules: “QC”, “Cell Ranger”, “Seurat processing”, “cell typing”, and “malignant cell typing”. <details>
    <summary>Paper</summary>
    Choi, Ji-Hye, Hye In Kim, and Hyun Goo Woo. “scTyper: A Comprehensive Pipeline for the Cell Typing Analysis of Single-Cell RNA-Seq Data.” BMC Bioinformatics 21, no. 1 (December 2020): 342. https://doi.org/10.1186/s12859-020-03700-5.
</details>

- <a name="mars">[MARS](https://github.com/snap-stanford/mars)</a> - a meta-learning approach for identifying known and new cell types in scRNA-seq data. Constructs a meta-dataset from experiments with annotated cell types (used to learn the cell type landmarks in the embedding space) and an unannotated experiment (matched to the embedded landmarks). The embedding space and objective function are defined such that cells (annotated and unannotated) embed close to their cell-type landmarks, cell type landmarks are most distinct. Autoencoder with 1000 and 100 neurons, input - all 22.9K genes. Applied to the [Tabula Muris](#tabula-muris) Senis dataset, several others. Significantly outperforms [scVI](#scvi), [SIMLR](#simlr), [Scanpy](#scanpy) and [Seurat](#seurat) on adjusted Rand index, adjusted MI and other metrics. <details>
    <summary>Paper</summary>
    Brbić, Maria, Marinka Zitnik, Sheng Wang, et al. “MARS: Discovering Novel Cell Types Across Heterogeneous Single-Cell Experiments.” Nature Methods 17, no. 12 (2020): 1200–1206. https://doi.org/10.1038/s41592-020-00979-3.
</details>

- <a name="matchscore2">[matchSCore2](https://github.com/elimereu/matchSCore2)</a> - classifying cell types based on reference data. <details>
    <summary>Paper</summary>
    Mereu, Elisabetta, Atefeh Lafzi, Catia Moutinho, et al. “Benchmarking Single-Cell RNA-Sequencing Protocols for Cell Atlas Projects.” Nature Biotechnology 38, no. 6 (2020): 747–55. https://doi.org/10.1038/s41587-020-0469-4.
</details>

- <a name="single-cell-signature-explorer">[Single-Cell Signature Explorer](https://sites.google.com/site/fredsoftwares/products/single-cell-signature-explorer)</a> - scoring (sum of UMIs in a signature over total UMIs in a cell) of gene-set signatures at the single cell level and their visualization using t-SNE or [UMAP](#umap). Contains four successive tools: Scorer (computes signature scores for each cell), Merger (collates score table with t-SNE and UMAP coordinates), Viewer (visualizes signature scores, one at a time), Combiner (arithmetic combination of two signature scores, and visualization). Utilizes [sctransform](#sctransform) normalization. Implemented in Go, with viewers implemented in R/Shiny. Optional noise reduction (Freeman-Tukey transform to stabilize technical noise). Very fast. Compared with [Seurat](#seurat)'s CellCycleScore module and AUCell from [SCENIC](#scenic). Outperforms ssGSEA, GSVA, AutoCompare_SES. [Signature databases](https://sites.google.com/site/fredsoftwares/products/databases) (\~17,000 signatures from MSigDb, KEGG, Reactome). <details>
    <summary>Paper</summary>
    Pont, Frédéric, Marie Tosolini, and Jean J Fournié. “Single-Cell Signature Explorer for Comprehensive Visualization of Single Cell Signatures across scRNA-Seq Datasets.” Nucleic Acids Research 47, no. 21 (December 2, 2019): e133–e133. https://doi.org/10.1093/nar/gkz601.
</details>

- <a name="comet">[COMET](https://github.com/MSingerLab/COMETSC)</a> - a computational framework (Python 3.6) for the identification of candidate marker panels consisting of one or more genes for cell populations of interest identified with scRNA-seq data. Uses the XL-minimal HyperGeometric test (XL-mHG test) to binarize each gene as being expressed in a cluster-specific manner. Input: a gene-by-cell expression matrix, cluster assignments, and visualization coordinates. Output: gene markers most positively and negatively predictive of a cluster membership. [Documentation](https://hgmd.readthedocs.io/en/latest/). <details>
    <summary>Paper</summary>
    Delaney, Conor, Alexandra Schnell, Louis V. Cammarata, et al. “Combinatorial Prediction of Marker Panels from Single-Cell Transcriptomic Data.” Molecular Systems Biology 15, no. 10 (2019): e9005. https://doi.org/10.15252/msb.20199005.
</details>

- <a name="garnett">[Garnett](https://cole-trapnell-lab.github.io/garnett/)</a> - annotating cells in scRNA-seq data. Hierarchy of cell types and their markers should be pre-defined using a markup language. A classifier is trained to classify additional datasets. Trained on cells from one organism, can be applied to different organisms. Pre-trained classifiers available. R-based. <details>
    <summary>Paper</summary>
    Pliner, Hannah A., Jay Shendure, and Cole Trapnell. “Supervised Classification Enables Rapid Annotation of Cell Atlases.” Nature Methods 16, no. 10 (2019): 983–86. https://doi.org/10.1038/s41592-019-0535-3.
</details>

- <a name="cellassign">[CellAssign](https://github.com/irrationone/cellassign)</a> - R package for scRNA-seq cell type inference. Probabilistic graphical model to assign cell type probabilities to single cells using known marker genes (binarized matrix), including "unassigned" categorization. Insensitive to batch- or sample-specific effects. Outperforms [Seurat](#seurat), [SC3](#sc3), [PhenoGraph](#phenograph), densityCut, dynamicTreeCut, scmap-cluster, correlation-based methods, [SCINA](#scina). Applied to delineate the composition of the tumor microenvironment. Built using TensorFlow. <details>
    <summary>Paper</summary>
    Zhang, Allen W., Ciara O’Flanagan, Elizabeth A. Chavez, et al. “Probabilistic Cell-Type Assignment of Single-Cell RNA-Seq for Tumor Microenvironment Profiling.” Nature Methods 16, no. 10 (2019): 1007–15. https://doi.org/10.1038/s41592-019-0529-1.
</details>

- <a name="vision">[VISION](https://github.com/YosefLab/VISION)</a> - functional annotation of scRNA-seq data using gene signatures (Geary's C statistics), unsupervised and supervised. Operates downstream of dimensionality reduction, clustering. A continuation of FastProject. <details>
    <summary>Paper</summary>
    DeTomaso, David, Matthew G. Jones, Meena Subramaniam, Tal Ashuach, Chun J. Ye, and Nir Yosef. “Functional Interpretation of Single Cell Similarity Maps.” Nature Communications 10, no. 1 (2019): 4376. https://doi.org/10.1038/s41467-019-12235-0.
</details>

- <a name="singlecellnet">[SingleCellNet](http://github.com/pcahan1/singleCellNet/)</a> - quantitative cell type annotation. Top-scoring pair transformation to match query and reference datasets. Compared with [SCMAP](#scmap), binary cell type classifier based on correlation. Benchmarked on 12 scRNA-seq datasets, provided in the GitHub repo, http://github.com/pcahan1/singleCellNet/. [Blog post](https://www.rna-seqblog.com/singlecellnet-a-computational-tool-to-classify-single-cell-rna-seq-data-across-platforms-and-across-species/). <details>
    <summary>Paper</summary>
    Tan, Yuqi, and Patrick Cahan. “SingleCellNet: A Computational Tool to Classify Single Cell RNA-Seq Data Across Platforms and Across Species.” Cell Systems 9, no. 2 (2019): 207-213.e2. https://doi.org/10.1016/j.cels.2019.06.004.
</details>

- <a name="scina">[SCINA](https://lce.biohpc.swmed.edu/scina/)</a> - semi-supervised cell annotation algorithm for scRNA-seq data. Uses previously established gene signatures (one or more genes) and an expectation-maximization (EM) algorithm. Assumes bimodal distribution for each signature gene, with higher mode corresponding to the cell type of interest. Cells with overall low signature expression (all signatures) are labeled unknown. Simulated and experimental signatures/data, outperforms K-means clustering, [Seurat](#seurat), [SINCERA](#sincera), [PhenoGraph](#phenograph), robust to noise. [GitHub](https://github.com/jcao89757/SCINA), [R package](https://CRAN.R-project.org/package=SCINA) and a [web-server](https://lce.biohpc.swmed.edu/scina/analysis.php). <details>
    <summary>Paper</summary>
    Zhang, Ze, Danni Luo, Xue Zhong, et al. “SCINA: A Semi-Supervised Subtyping Algorithm of Single Cells and Bulk Samples.” Genes 10, no. 7 (2019): 531. https://doi.org/10.3390/genes10070531.
</details>

- <a name="scpopcorn">[scPopCorn](https://github.com/ncbi/scPopCorn/)</a> - subpopulation identification across scRNA-seq experiments. Identifies shared and unique subpopulations. Joint network of two graphs. First, graphs are built for each experiment using co-expression to identify subpopulations. Second, the correspondence of the identified subpopulations is refined using Google's PageRank algorithm to identify subpopulations. Compared with [Seurat](#seurat) alignment + Louvain, mutual nearest neighbor ([MNN](#mnn)) method, and MNN + Louvain. Several assessment metrics. Tested on pancreatic, kidney cells, healthy brain and glioblastoma scRNA-seq data. Sankey diagrams showing how subpopulation assignment changes. <details>
    <summary>Paper</summary>
    Wang, Yijie, Jan Hoinka, and Teresa M. Przytycka. “Subpopulation Detection and Their Comparative Analysis Across Single-Cell Experiments with scPopCorn.” Cell Systems 8, no. 6 (2019): 506-513.e5. https://doi.org/10.1016/j.cels.2019.05.007.
</details>

- <a name="singler">[SingleR](https://github.com/dviraran/SingleR/)</a> - scRNA-seq cell type assignment by (Spearman) correlating to reference bulk RNA-seq data of pure cell types. Validated on ImmGen data. The package provides Human Primary Cell Atlas data, Blueprint and ENCODE consortium data, ImmGen, three others as a reference. Post-Seurat analysis. [Web tool](http://comphealth.ucsf.edu/SingleR/), that takes SingleR objects, instructions are on GitHub, https://github.com/dviraran/SingleR/. [Example analysis](http://comphealth.ucsf.edu/sample-apps/SingleR/SingleR.MCA.html), [Bioconductor package](https://bioconductor.org/packages/devel/bioc/html/SingleR.html), [Twitter](https://twitter.com/dvir_a/status/1170117086711930880?s=03). <details>
    <summary>Paper</summary>
    Aran, Dvir, Agnieszka P. Looney, Leqian Liu, et al. “Reference-Based Analysis of Lung Single-Cell Sequencing Reveals a Transitional Profibrotic Macrophage.” Nature Immunology 20, no. 2 (2019): 163–72. https://doi.org/10.1038/s41590-018-0276-y.
</details>

- <a name="scmap">[scmap](http://bioconductor.org/packages/scmap)</a> - projecting cells from an scRNA-seq dataset onto cell types (scmap-cluster, cluster centroids) or individual cells (scmap-cell, approximate kNN with product quantizer) of a reference. Dropout-based feature selection (M3Drop-like, 500 features recommended). Cosine similarity, Pearson and Spearman correlations; dissimilar cells labeled unassigned. Compared with random forest and SVM classifiers: much faster reference indexing, fewer false assignments than SVM. Multiple references can be combined. R/Bioconductor package, [web version](http://www.sanger.ac.uk/science/tools/scmap). <details>
    <summary>Paper</summary>
    Kiselev, Vladimir Yu, Andrew Yiu, and Martin Hemberg. “scmap: Projection of Single-Cell RNA-Seq Data Across Data Sets.” Nature Methods 15, no. 5 (2018): 359–62. https://doi.org/10.1038/nmeth.4644.
</details>

### Cell annotation

- Benchmarking study of 41 computational methods for marker gene selection in scRNA-seq data. 10 experimental and over 170 simulated datasets ([splatter](#splatter) R package). [CellMarker](#cellmarker) and [PanglaoDB](#panglaodb) marker gene set databases, [Supplementary tables S1-S4](https://www.biorxiv.org/content/10.1101/2022.05.09.490241v1.supplementary-material) - expert-annotated marker gene sets pbmc3k immune cells, Lawlor pancreatic cells, Zeisel brain cells, Smart-seq3 immune cells, [CSV](data/Pullin_McCarthy_2022.csv). Poor overlap among methods. Wilcoxon test performs best, Student t-test (not Welch) and logistic regression also OK. [Scripts](https://gitlab.svi.edu.au/biocellgen-public/mage_2020_marker-gene-benchmarking/) wrapped in a Snakemake pipeline. <details>
    <summary>Paper</summary>
    Pullin, Jeffrey M., and Davis J. McCarthy. “A Comparison of Marker Gene Selection Methods for Single-Cell RNA Sequencing Data.” Genome Biology 25, no. 1 (2024): 56. https://doi.org/10.1186/s13059-024-03183-0.
</details>

- <a name="act">[ACT](http://xteam.xbio.top/ACT/)</a> - Annotation of Cell Types. ACT was developed based on the structural marker map and the cell type enrichment algorithm, with the aim of efficiently facilitating the process of cell type annotation. Paste cluster-specific lists of genes for annotation analysis. Downloadable signatures. <details>
    <summary>Paper</summary>
    Quan, Fei, Xin Liang, Mingjiang Cheng, et al. “Annotation of Cell Types (ACT): A Convenient Web Server for Cell Type Annotation.” Genome Medicine 15, no. 1 (2023): 91. https://doi.org/10.1186/s13073-023-01249-5.
</details>

- Benchmarking of 10 R packages for cell type annotation of scRNA-seq data ([Seurat](#seurat), [scmap](#scmap), [SingleR](#singler), CHETAH, [SingleCellNet](#singlecellnet), scID, [Garnett](#garnett), [SCINA](#scina), and two methods repurposed from DNA methylation deconvolution, CP and RPC). Public and simulated ([Splatter](#splatter)) datasets, intra- and inter-dataset prediction, gene filtering, similar cell types, rare and unknown populations. Seurat is best at annotating major cell types, followed by SingleR. Seurat, SingleR, and CP are robust to down-sampling. Seurat is weaker on rare and highly similar cell types, where SingleR and CP are better. SingleCellNet and CP are fast and memory efficient among top performers. [Code and data](https://github.com/qianhuiSenn/scRNA_cell_deconv_benchmark). <details>
    <summary>Paper</summary>
    Huang, Qianhui, Yu Liu, Yuheng Du, and Lana X. Garmire. “Evaluation of Cell Type Annotation R Packages on Single-Cell RNA-Seq Data.” Genomics, Proteomics & Bioinformatics 19, no. 2 (2021): 267–81. https://doi.org/10.1016/j.gpb.2020.07.004.
</details>

- <a name="scgenefit">[scGeneFit](https://github.com/solevillar/scGeneFit)</a> - selection of hierarchical gene markers, contrasted with one-vs-all gene selection. MATLAB implementation. <details>
    <summary>Paper</summary>
    Dumitrascu, Bianca, Soledad Villar, Dustin G. Mixon, and Barbara E. Engelhardt. “Optimal Marker Gene Selection for Cell Type Discrimination in Single Cell Analyses.” Nature Communications 12, no. 1 (2021): 1186. https://doi.org/10.1038/s41467-021-21453-4.
</details>

- <a name="ucell">[UCell](https://github.com/carmonalab/UCell)</a> - an R package for gene signature enrichment in scRNA-seq data based on the Mann-Whitney U statistics. Integrates with the [Seurat](#seurat) pipeline. Annotates each cell with signature enrichments. Requires gene lists as signature definitions. <details>
    <summary>Paper</summary>
    Andreatta, Massimo, and Santiago J. Carmona. “UCell: Robust and Scalable Single-Cell Gene Signature Scoring.” Computational and Structural Biotechnology Journal 19 (2021): 3796–98. https://doi.org/10.1016/j.csbj.2021.06.043.
</details>

- Benchmarking of 22 automatic cell identification methods (scRNA-seq-specific and general-purpose classifiers) on 27 datasets. Within- and across-dataset evaluation (median F1-score, percentage of unclassified cells, computation time). Sensitivity to input features, number of cells, and annotation levels. Most classifiers perform well, with lower accuracy for overlapping or deeply annotated populations. General-purpose SVM (with or without rejection option) is best overall. Prior knowledge (marker genes) does not improve performance. [Code and Snakemake workflow](https://github.com/tabdelaal/scRNAseq_Benchmark). <details>
    <summary>Paper</summary>
    Abdelaal, Tamim, Lieke Michielsen, Davy Cats, et al. “A Comparison of Automatic Cell Identification Methods for Single-Cell RNA Sequencing Data.” Genome Biology 20, no. 1 (2019): 194. https://doi.org/10.1186/s13059-019-1795-z.
</details>

- <a name="scmatch">[scMatch](https://github.com/asrhou/scMatch)</a> - Python tool for annotating scRNA-seq cells by their closest match (Spearman, Pearson correlation) in large reference datasets (FANTOM5, [SingleR](#singler), Xena Cancer browser). <details>
    <summary>Paper</summary>
    Hou, Rui, Elena Denisenko, and Alistair R. R. Forrest. “scMatch: A Single-Cell Gene Expression Profile Annotation Tool Using Reference Datasets.” Bioinformatics 35, no. 22 (2019): 4688–95. https://doi.org/10.1093/bioinformatics/btz292.
</details>

- <a name="cancersea">[CancerSEA](http://biocc.hrbmu.edu.cn/CancerSEA/home.jsp)</a> - cancer scRNA-seq studies. [Download](http://biocc.hrbmu.edu.cn/CancerSEA/goDownload) individual studies, as well as gene signatures of 14 states (including stemness, invasion, metastasis, proliferation, EMT, angiogenesis, apoptosis, cell cycle, differentiation, DNA damage, DNA repair, hypoxia, inflammation and quiescence). ssGSEA on each cell. [Supplementary Table S3](https://academic.oup.com/nar/article/47/D1/D900/5133662#supplementary-data) - metastasis-associated genes across all cancers. <details>
    <summary>Paper</summary>
    Yuan, Huating, Min Yan, Guanxiong Zhang, et al. “CancerSEA: A Cancer Single-Cell State Atlas.” Nucleic Acids Research 47, no. D1 (2019): D900–D908. https://doi.org/10.1093/nar/gky939.
</details>

- <a name="cellmarker">[CellMarker](http://xteam.xbio.top/CellMarker/)</a> - cell type-specific markers, human, mouse, single-cell data. 13,605 cell markers of 467 cell types in 158 human tissues/sub-tissues and 9,148 cell markers of 389 cell types in 81 mouse tissues/sub-tissues. [Browse](http://xteam.xbio.top/CellMarker/browse.jsp) signatures for various cell/tissue types. [Search](http://xteam.xbio.top/CellMarker/search.jsp) individual markers. Tab-separated [download](http://xteam.xbio.top/CellMarker/download.jsp) of human, mouse, and single-cell markers. [Enrichment analysis using CellMarker's data](https://yulab-smu.top/biomedical-knowledge-mining-book/universal-api.html). <details>
    <summary>Paper</summary>
    Zhang, Xinxin, Yujia Lan, Jinyuan Xu, Fei Quan, Erjie Zhao, Chunyu Deng, Tao Luo, et al. “CellMarker: A Manually Curated Resource of Cell Markers in Human and Mouse.” Nucleic Acids Research 47, no. D1 (January 8, 2019): D721–28. https://doi.org/10.1093/nar/gky900.
</details>

- <a name="clustermole">[clustermole](https://github.com/igordot/clustermole)</a> - blindly digging for cell types in scRNA-seq clusters. Cell type prediction based on marker genes, cell type prediction based on a full expression matrix, a database of cell type markers. https://github.com/igordot/clustermole, [CRAN](https://cran.r-project.org/web/packages/clustermole/index.html)

- [PanglaoDB](#panglaodb) - Cell type gene expression markers, 178 cell types, 29 tissues.

- [Cell cycle signature](https://github.com/scverse/scanpy_usage/blob/master/180209_cell_cycle/data/regev_lab_cell_cycle_genes.txt) - Cell cycle classification was conducted using [Scanpy](#scanpy)’s "score_genes_cell_cycle" function with gene sets sourced from [the Regev lab cell cycle signature](https://github.com/scverse/scanpy_usage/blob/master/180209_cell_cycle/data/regev_lab_cell_cycle_genes.txt). From https://doi.org/10.1101/2025.02.20.639398

#### Immune markers

See [Immuno_notes, immune-markers](https://github.com/mdozmorov/Immuno_notes#immune-markers)

#### Brain markers

- <a name="mapmycells">[MapMyCells](https://brain-map.org/bkp/analyze/mapmycells)</a> - single cell genomics data (transcriptomics, epigenomics, chromatin, spatial) mapping (correlation, hierarchical, variational autoencoders) to brain cell taxonomies (Brain Initiative Cell Atlas Network, six brain references for human and mouse brain, Alzheimer's disease, aging cohorts) within the Allen Institute for Brain Science Brain Knowledge Platform. [Web](https://brain-map.org/bkp/analyze/mapmycells) version and Python library [GitHub](https://github.com/AllenInstitute/cell_type_mapper), also [R notebook](https://brain-map.org/support/tutorials/mapmycells-use-case-single-cell-genomics-in-mouse). Input: h5ad, CSV. Outperforms [Azimuth](#azimuth), [CellTypist](#celltypist), scArches. <details>
    <summary>Paper</summary>
    Daniel, Scott F., Changkyu Lee, Tyler Mollenkopf, et al. “MapMyCells: High-Performance Mapping of Cell-by-Gene Data to Reference Brain Taxonomies.” Cell Reports Methods, November 2026, 101650. https://doi.org/10.1016/j.crmeth.2026.101650.
</details>

#### Signatures

- <a name="scmalignantfinder">[scMalignantFinder](https://github.com/Jonyyqn/scMalignantFinder)</a> - scMalignantFinder is a Python package designed for analyzing cancer single-cell RNA-seq and spatial transcriptomics datasets to distinguish malignant cells from their normal counterparts. Trained on over 400,000 high-quality single-cell transcriptomes, scMalignantFinder uses curated pan-cancer gene signatures for training set calibration and selects features by taking the union of differentially expressed genes across each dataset. Logistic regression classifier, nine pan-cancer gene signatures (Cell Cycle, DNA damage, DNA repair, Invasion, Evading Growth Suppressors, Enabling Replicative Immortality, Genome Instability and Mutation, Resisting Cell Death, Normal-enriched, [Supplementary Data 2](https://www.nature.com/articles/s42003-025-07942-y#Sec26)), over 400K single-cell transcriptomes (lung, colorectal, liver, and gastric carcinomas), union of DEGs between malignant and normal cells (2707 DEGs, [Supplementary Data 3](https://www.nature.com/articles/s42003-025-07942-y#Sec26)) for training. Feature importance results ([Supplementary Data 4](https://www.nature.com/articles/s42003-025-07942-y#Sec26)). Outperforms PreCanCell, ikarus, Cancer-Finder, [CopyKAT](#copykat). <details>
    <summary>Paper</summary>
    Yu, Qiaoni, Yuan-Yuan Li, and Yunqin Chen. “scMalignantFinder Distinguishes Malignant Cells in Single-Cell and Spatial Transcriptomics by Leveraging Cancer Signatures.” Communications Biology 8, no. 1 (2025): 504. https://doi.org/10.1038/s42003-025-07942-y.
</details>

- <a name="fitdevo">[FitDevo](https://github.com/jumphone/FitDevo/)</a> - developmental potential (DP) score for single-cell data. Sample-specific gene weight (SSGW), generated using a generalized linear model on gene expression and binarized gene weights (BGW) learned from 17 samples with a developmental timepoint label (CytoTRACE datasets). Tested on CCAT datasets. Works with human and mouse data. Outperforms CCAT, CytoTRACE, StemID, cmEntropy, SLICE. <details>
    <summary>Paper</summary>
    Zhang, Feng, Chen Yang, Yihao Wang, et al. “FitDevo: Accurate Inference of Single-Cell Developmental Potential Using Sample-Specific Gene Weight.” Briefings in Bioinformatics 23, no. 5 (2022): bbac293. https://doi.org/10.1093/bib/bbac293.
</details>

## Phylogenetic inference

- <a name="lace">[LACE](https://github.com/BIMIB-DISCo/LACE)</a> - R package for Longitudinal Analysis of Cancer Evolution using mutations called from scRNA-seq data. Input - binary matrix with 1 indicating somatic variants, called using GATK. Boolean matrix factorization solved via exhaustive search or via MCMC. Output - the maximum likelihood clonal tree describing the longitudinal evolution of a tumor. Compared with CALDER, [SCITE](#scite), TRaIT. <details>
    <summary>Paper</summary>
    Ramazzotti, Daniele, Fabrizio Angaroni, Davide Maspero, et al. “LACE: Inference of Cancer Evolution Models from Longitudinal Single-Cell Sequencing Data.” Journal of Computational Science 58 (2022): 101523. https://doi.org/10.1016/j.jocs.2021.101523.
</details>

- Single-cell lineage-tracing technology to study the routes and drivers of metastasis. Cas9 cuts a defined genomic locus resulting in a stable indel allele; as cells divide, they accrue more indels at additional sites that are used to resolve phylogenies of individual cells. Engineered A549 cells (A549-LT) contain luciferase for live imaging, Cas9 for generating heritable indels, 10 uniquely barcoded copies of the target site to record lineage information, sgRNAs to direct Cas9 to target sites. Embedded in Matrigel, implanted in lungs of immunodeficient mice. Out of 5000 cells, 2100 clones can be distinguished, only about 100 engrafted. Investigation of metastatic drivers, heterogeneity. Phylogenies reconstructed using [Cassiopeia](https://yoseflab.github.io/software/cassiopeia/). [Supplementary material](https://doi.org/10.1126/science.abc1944) - tables of metastasis-associated genes identified in the four mouse experiments, including positive and negative metastatic gene signatures. <details>
    <summary>Paper</summary>
    Quinn, Jeffrey J., Matthew G. Jones, Ross A. Okimoto, et al. “Single-Cell Lineages Reveal the Rates, Routes, and Drivers of Metastasis in Cancer Xenografts.” Science 371, no. 6532 (2021): eabc1944. https://doi.org/10.1126/science.abc1944.
</details>

- <a name="scite">[SCITE](https://github.com/cbg-ethz/SCITE)</a> - a stochastic search algorithm to identify the evolutionary history of a tumor from mutation patterns in scRNA-seq data. MCMC to compute the maximum-likelihood mutation history. Accounts for noise and dropouts. Input - Boolean mutation matrix, output - maximum-likelihood-inferred mutation tree. Compared with Kim & Simon approach, BitPhylogeny. <details>
    <summary>Paper</summary>
    Jahn, Katharina, Jack Kuipers, and Niko Beerenwinkel. “Tree Inference for Single-Cell Data.” Genome Biology 17, no. 1 (2016): 86. https://doi.org/10.1186/s13059-016-0936-x.
</details>

- <a name="onconem">[OncoNEM](https://bitbucket.org/edith_ross/onconem/src/master/)</a> (oncogenetic nested effects model) - tumor evolution inference from single cell data from somatic SNPs of single cells. Identifies homogeneous subpopulations and infers their genotypes and phylogenetic tree. Probabilistically accounts for noise in the observed genotypes, allele dropouts, unobserved subpopulations. Input - binary genotype matrix, false positive and negative rates. Output - inferred tumor subpopulations, evolutionary tree, posterior probabilities of mutations. Assessed in simulation studies, outperforms similar methods. Robust to the selection of parameters. <details>
    <summary>Paper</summary>
    Ross, Edith M., and Florian Markowetz. “OncoNEM: Inferring Tumor Evolution from Single-Cell Sequencing Data.” Genome Biology 17, no. 1 (2016): 69. https://doi.org/10.1186/s13059-016-0929-9.
</details>

## Immuno-analysis

- Overview of B-cell receptor development/affinity maturation, sequencing B-cell repertoire, clonal lineage assignment and clustering, somatic hypermutation analysis, challenges. <details>
    <summary>Paper</summary>
    Hoehn, Kenneth B., Anna Fowler, Gerton Lunter, and Oliver G. Pybus. “The Diversity and Molecular Evolution of B-Cell Receptors during Infection.” Molecular Biology and Evolution 33, no. 5 (May 2016): 1147–57. https://doi.org/10.1093/molbev/msw015.
</details>

- <a name="enclone">[enclone](https://10xgenomics.github.io/enclone/)</a> - Accurate and user-friendly computational tool for clonal grouping to study the adaptive immune system. Analyzes 10x Genomics Chromium Single Cell V(D)J data containing B cell receptor (BCR) and T cell receptor (TCR) RNA sequences. [GitHub](https://github.com/10XGenomics/enclone) <details>
    <summary>Paper</summary>
    Jaffe, David B., Payam Shahi, Bruce A. Adams, et al. “enclone: Precision Clonotyping and Analysis of Immune Receptors.” Preprint, bioRxiv, April 22, 2022. https://doi.org/10.1101/2022.04.21.489084.
</details>

- <a name="dali">[DALI](https://github.com/vibscc/DALI)</a> - R-package for the analysis of single-cell TCR/BCR data and scRNA-seq (10X Genomics) in the [Seurat](#seurat) ecosystem. Read10X_vdj reads Cellranger multi data, Interactive_VDJ launches Shiny app. Input - scRNA-seq Seurat object (.rds), and vdj data. [Demo data](https://cloud.irc.ugent.be/public/index.php/s/9ys5czsaNtNQtSd). <details>
    <summary>Paper</summary>
    Verstaen, Kevin, Kevin Ibech, Inés Lammens, et al. “DALI (Diversity AnaLysis Interface): A Novel Tool for the Integrated Analysis of Multimodal Single Cell RNAseq Data and Immune Receptor Profiling.” Preprint, bioRxiv, December 7, 2021. https://doi.org/10.1101/2021.12.07.471549.
</details>

- <a name="trust4">[TRUST4](https://github.com/liulab-dfci/TRUST4)</a> - reconstructing immune repertoires of T- and B cells from bulk and scRNA-seq (10X Genomics 5'). Input: FASTQ or BAM. Faster, more sensitive ([MiXCR](#mixcr), CATT, TRUST3). Uses the international ImmunoGeneTics (IMGT) database. Methods describe all algorithms. [Scripts to reproduce paper](https://github.com/liulab-dfci/TRUST4_manuscript_evaluation). <details>
    <summary>Paper</summary>
    Song, Li, David Cohen, Zhangyi Ouyang, Yang Cao, Xihao Hu, and X. Shirley Liu. “TRUST4: Immune Repertoire Reconstruction from Bulk and Single-Cell RNA-Seq Data.” Nature Methods 18, no. 6 (June 2021): 627–30. https://doi.org/10.1038/s41592-021-01142-2.
</details>

- <a name="screpertoire">[scRepertoire](https://github.com/ncborcherding/scRepertoire)</a> - R package for 10x Genomics Chromium Immune Profiling for both T-cell receptor (TCR) and immunoglobulin (Ig) enrichment data. Clonotype analysis: cdr3 distribution, clonotype calling, proportion, repertoire overlap, diversity. Comparison between samples. Rich visualization capabilities. [Tweet](https://twitter.com/theHumanBorch/status/1218998979247120386?s=20). <details>
    <summary>Paper</summary>
    Borcherding, Nicholas, Nicholas L. Bormann, and Gloria Kraus. “scRepertoire: An R-Based Toolkit for Single-Cell Immune Receptor Analysis.” F1000Research 9 (2020): 47. https://doi.org/10.12688/f1000research.22139.2.
</details>

- <a name="immcantation">[Immcantation](https://immcantation.readthedocs.io)</a> - a start-to-finish analytical ecosystem for high-throughput AIRR-seq (adaptive immune receptor repertoire) datasets. Beginning from raw reads, Python and R packages are provided for pre-processing, population structure determination, and repertoire analysis (pRESTO, Change-O, Alakazam, SHazaM, TIgGER, SCOPer, dowser, RDI, RAbHIT, IgPhyML, sumrep). Pipelines for various technologies, including 10X Genomics. [Tutorials](https://immcantation.readthedocs.io/en/stable/tutorials/tutorials.html). [Introduction to B cell repertoire analysis using the Immcantation framework](https://kleinstein.bitbucket.io/tutorials/intro-lab/index.html) and the [Jupyter notebook](https://bitbucket.org/kleinstein/immcantation/src/master/training/). [10x Genomics VDJ Sequence Analysis Tutorial](https://immcantation.readthedocs.io/en/stable/tutorials/10x_tutorial.html) with the Docker image <details>
    <summary>Paper</summary>
    Gupta, Namita T., Jason A. Vander Heiden, Mohamed Uduman, Daniel Gadala-Maria, Gur Yaari, and Steven H. Kleinstein. “Change-O: A Toolkit for Analyzing Large-Scale B Cell Immunoglobulin Repertoire Sequencing Data.” Bioinformatics 31, no. 20 (2015): 3356–58. https://doi.org/10.1093/bioinformatics/btv359.
</details>

- <a name="mixcr">[MiXCR](https://github.com/milaboratories/mixcr)</a> - a universal software tool designed for the fast and accurate analysis of T-cell and B-cell receptor sequencing data. It is capable of processing various data types, including bulk and single-cell data from protocols like 10x Genomics or any custom protocol. Key features of MiXCR include its ability to perform clonotype assembly, robust PCR and sequencing error correction (with or without UMI/cell barcodes), cell assembly, support for multiple species, comprehensive quality control reporting and various downstream analyses. The software is widely used in both academic and pharmaceutical R&D. [Documentation and tutorials](https://mixcr.com) <details>
    <summary>Paper</summary>
    Bolotin, Dmitriy A., Stanislav Poslavsky, Igor Mitrophanov, et al. “MiXCR: Software for Comprehensive Adaptive Immunity Profiling.” Nature Methods 12, no. 5 (2015): 380–81. https://doi.org/10.1038/nmeth.3364.
</details>

- [TCR-BCR-seq-analysis](https://github.com/crazyhottommy/TCR-BCR-seq-analysis) - 
T/B cell receptor sequencing analysis notes by Ming Tang. Also, [23 tools to work with (single-cell) TCR/BCR-seq immune repertoire data](https://crazyhottommy.blogspot.com/2022/12/23-tools-to-work-with-single-cell.html) by Ming, [Tweet](https://twitter.com/tangming2005/status/1600868620128718848?s=20&t=EzFDzKyBvH1mykAomlahGg).

- <a name="immunarch">[immunarch](https://immunarch.com)</a> - Exploration of Single-cell and Bulk T-cell/Antibody Immune Repertoires in R

## Cell-cell interactions

- Cell-cell communication tools review. Core tools and databases, phylogenetic tree of tools (Fig. 2), deep learning-based tools. Non-protein ligands, transcription factors, cross-condition comparison. Sequencing technologies for tracking cell-cell interactions. [LIANA+](https://liana-py.readthedocs.io/en/latest/) appears most universal. 105 tools, [Supplementary Table 1](https://www.nature.com/articles/s41576-023-00685-8#Sec16). <details>
    <summary>Paper</summary>
    Armingol, Erick, Hratch M. Baghdassarian, and Nathan E. Lewis. “The Diversification of Methods for Studying Cell–Cell Interactions and Communication.” Nature Reviews Genetics 25, no. 6 (2024): 381–400. https://doi.org/10.1038/s41576-023-00685-8.
</details>

- <a name="cellphonedb">[CellPhoneDB](https://www.cellphonedb.org/)</a> - database and a tool for cell-cell communication analysis. Contains ligands, receptors, their interactions (978 proteins, 1396 interactions). Input - annotated scRNA-seq data, also protein expression. Permutation-based comparison of mean expression of receptor-ligand coding genes. Examples how to reformat a [Seurat](#seurat) object, [scanpy](#scanpy) adata. The paper contains full tutorial on using the [cellphonedb Python package](https://github.com/ventolab/CellphoneDB). v5 update includes non-protein ligands (endocrine hormones and GPCRs), a differential expression-based methodology, a scoring methodology to prioritize specific cell-cell interactions utilizing other single-cell modalities such as spatial information of TF activities (CellSign module), visualization using [CellPhoneDBViz](https://github.com/datasome/cellphonedbviz/) (D3). [Raw data](https://github.com/ventolab/CellphoneDB-data), [Documentation](https://cellphonedb.readthedocs.io/en/latest/). <details>
    <summary>Paper</summary>
    Troulé, Kevin, Robert Petryszak, Batuhan Cakir, et al. “CellPhoneDB v5: Inferring Cell–Cell Communication from Single-Cell Multiomics Data.” Nature Protocols 20, no. 12 (2025): 3412–40. https://doi.org/10.1038/s41596-024-01137-1.

    Efremova, Mirjana, Miquel Vento-Tormo, Sarah A. Teichmann, and Roser Vento-Tormo. “CellPhoneDB: Inferring Cell–Cell Communication from Combined Expression of Multi-Subunit Ligand–Receptor Complexes.” Nature Protocols 15, no. 4 (2020): 1484–506. https://doi.org/10.1038/s41596-020-0292-x.
</details>

- <a name="matricom">[MatriCom](https://github.com/Matrisome/MatriCom)</a> - scRNA-seq cell-ECM interaction. Input - [Seurat](#seurat), single-cell experiment objects, [ScanPy](#scanpy)/Loom. Output - communication network (bar graphs summarizing the number of matrisome interactions), network influencers (graph), Enrichment analysis (g:profiler). Table 1 - databases. [Shiny app](https://matrinet.shinyapps.io/matricom/). <details>
    <summary>Paper</summary>
    Lamba, Rijuta, Asia M. Paguntalan, Petar B. Petrov, Alexandra Naba, and Valerio Izzi. “MatriCom, a Single-Cell RNA-Sequencing Data Mining Tool to Infer Cell–Extracellular Matrix Interactions.” Journal of Cell Science 138, no. 13 (2025): jcs263927. https://doi.org/10.1242/jcs.263927.
</details>

- <a name="cellchat-v2">[CellChat](https://github.com/jinworks/CellChat)</a> v2 R protocol. CellChat quantifies the signaling communication probability between two cell groups using a simplified mass action-based model. Three unique features: (i) incorporation of soluble and membrane-bound stimulatory and inhibitory cofactors, (ii) classification of ligand-receptor pairs into functionally related signaling pathways, and (iii) rich annotations of each ligand-receptor pair. Incorporates spatial location of cells, if available. Visualization using CellChat Explorer. Input: gene expression matrix and cell type annotations, from text files, AnnData ([scanpy](#scanpy)) or [Seurat](#seurat) objects. [Data for the protocol](https://figshare.com/projects/Example_data_for_cell-cell_communication_analysis_using_CellChat/157272). <details>
    <summary>Paper</summary>
    Jin, Suoqin, Maksim V. Plikus, and Qing Nie. “CellChat for Systematic Analysis of Cell–Cell Communication from Single-Cell Transcriptomics.” Nature Protocols 20, no. 1 (2025): 180–219. https://doi.org/10.1038/s41596-024-01045-4.
</details>

- <a name="scriabin">[Scriabin](https://github.com/BlishLab/scriabin)</a> (single-cell resolved interaction analysis through binning) - scRNA-seq cell-cell communication analysis. Combines ligand-receptor interaction databases, anchor-based dataset integration, gene network analysis. Each cell is considered as "sender" and "receiver". Cell-cell interaction matrix - the geometric mean of expression of each ligand-receptor pair by each pair of cells. Three separate workflows depending on dataset size. <details>
    <summary>Paper</summary>
    Wilk, Aaron J., Alex K. Shalek, Susan Holmes, and Catherine A. Blish. “Comparative Analysis of Cell–Cell Communication at Single-Cell Resolution.” Nature Biotechnology 42, no. 3 (2024): 470–83. https://doi.org/10.1038/s41587-023-01782-z.
</details>

- <a name="liana">[LIANA](https://github.com/saezlab/liana)</a> - LIgand-receptor ANalysis frAmework for cell-cell communication analysis of scRNA-seq clusters. Comparing 16 resources and 7 methods (Table 1: [CellChat](#cellchat), [CellPhoneDB](#cellphonedb), [Connectome](#connectome), Crosstalk scores, logFC mean, NATMI, SingleCellSignalR, Consensus). Decoupling methods and resources, allowing for combination of any of them. [Website](https://saezlab.github.io/liana/index.html) with several tutorials. R package. <details>
    <summary>Paper</summary>
    Dimitrov, Daniel, Dénes Türei, Martin Garrido-Rodriguez, Paul L. Burmedi, James S. Nagai, Charlotte Boys, Ricardo O. Ramirez Flores, et al. “Comparison of Methods and Resources for Cell-Cell Communication Inference from Single-Cell RNA-Seq Data.” Nature Communications 13, no. 1 (June 9, 2022): 3224. https://doi.org/10.1038/s41467-022-30755-0.
</details>

- <a name="connectome">[Connectome](https://github.com/msraredon/Connectome)</a> - calculation and exploration of cell-cell signaling network topologies (centrality, hub scores, differential connectome) in scRNA-seq data ([Seurat](#seurat) objects). Can be used with any ligand-receptor data. Visualization capabilities. [Website](https://msraredon.github.io/Connectome/) with several tutorials. R package. <details>
    <summary>Paper</summary>
    Raredon, Micha Sam Brickman, Junchen Yang, James Garritano, Meng Wang, Dan Kushnir, Jonas Christian Schupp, Taylor S. Adams, et al. “Computation and Visualization of Cell–Cell Signaling Topologies in Single-Cell Systems Data Using Connectome.” Scientific Reports 12, no. 1 (March 9, 2022): 4187. https://doi.org/10.1038/s41598-022-07959-x.
</details>

- <a name="omnipath">[OmniPath](https://omnipathdb.org/)</a> - database of intra- and extracellular signaling, as well as transcriptional and post-transcriptional regulation. Combining [over 100 resources](https://omnipathdb.org/info). Human data, converted to mouse and rat via homology. [OmnipathR](https://github.com/saezlab/OmnipathR) [Bioconductor](https://bioconductor.org/packages/OmnipathR/) R package, [omnipath](https://github.com/saezlab/omnipath) Python client, [Cytoscape](https://apps.cytoscape.org/apps/omnipath) plugin. [Code used in paper](https://github.com/saezlab/omnipath_analysis). <details>
    <summary>Paper</summary>
    Türei, Dénes, Alberto Valdeolivas, Lejla Gul, et al. “Integrated Intra- and Intercellular Signaling Knowledge for Multicellular Omics Analysis.” Molecular Systems Biology 17, no. 3 (2021): e9923. https://doi.org/10.15252/msb.20209923.
</details>

- <a name="cellchat">[CellChat](http://www.cellchat.org/)</a> - web tool and R package for cell-cell communication network inference from scRNA-seq. Predicts signaling inputs and outputs using network analysis and pattern recognition (graph theory). Comparative analysis of signaling pathways between datasets. Visualization (hierarchical plot, circle and bubble plots). At the heart - manually curated CellChatDB. Other methods: SingleCellSignalR, iTALK, NicheNet, [CellPhoneDB](#cellphonedb). Demonstrated on mouse and human skin datasets. [GitHub](https://github.com/sqjin/CellChat). <details>
    <summary>Paper</summary>
    Jin, Suoqin, Christian F. Guerrero-Juarez, Lihua Zhang, et al. “Inference and Analysis of Cell-Cell Communication Using CellChat.” Nature Communications 12, no. 1 (2021): 1088. https://doi.org/10.1038/s41467-021-21246-9.
</details>

## Simulation

- <a name="scdesign3">[scDesign3](https://github.com/SONGDONGYUAN1994/scDesign3)</a> - scRNA-seq data generator. Learn parameters from real data. Outperforms [ZINB-WaVE](#zinb-wave), SPARSIM, scGAN. Parameters can be tweaked. <details>
    <summary>Paper</summary>
    Song, Dongyuan, Qingyang Wang, Guanao Yan, Tianyang Liu, Tianyi Sun, and Jingyi Jessica Li. “scDesign3 Generates Realistic in Silico Data for Multimodal Single-Cell and Spatial Omics.” Nature Biotechnology 42, no. 2 (2024): 247–52. https://doi.org/10.1038/s41587-023-01772-1.
</details>

- <a name="scdesign">[scDesign](https://github.com/Vivianstats/scDesign)</a> - scRNA-seq data simulator and statistical framework to assess experimental design for differential gene expression analysis. Gamma-Normal mixture model better fits scRNA-seq data, accounts for dropout events (Methods describe step-wise statistical derivations). Single- or double-batch sequencing scenarios. Comparable or superior performance to simulation methods `splat`, `powsimR`, `scDD`, Lun et al. method. DE tested using t-test. Applications include DE methods evaluation, dimensionality reduction testing. <details>
    <summary>Paper</summary>
    Li, Wei Vivian, and Jingyi Jessica Li. “A Statistical Simulator scDesign for Rational scRNA-Seq Experimental Design.” Bioinformatics 35, no. 14 (2019): i41–i50. https://doi.org/10.1093/bioinformatics/btz321.
</details>

- <a name="cancerinsilico">[CancerInSilico](http://bioconductor.org/packages/CancerInSilico/)</a> - simulation of time course bulk and scRNA-seq data with known ground truth for benchmarking. Couples mathematical cell-based models of cellular growth (off-lattice Drasdo-Höhme model, cell types with different cell cycle lengths) with user-defined pathway activity driving gene expression. Platform-specific error models: normal (microarray), negative binomial (bulk RNA-seq), error and dropout models from [Splatter](#splatter) (scRNA-seq). Example: sensitivity of ICA to overlapping pathways. R/Bioconductor package with C++ backend. <details>
    <summary>Paper</summary>
    Sherman, Thomas D., Luciane T. Kagohara, Raymon Cao, et al. “CancerInSilico: An R/Bioconductor Package for Combining Mathematical and Statistical Modeling to Simulate Time Course Bulk and Single Cell Gene Expression Data in Cancer.” PLOS Computational Biology 14, no. 4 (2019): e1006935. https://doi.org/10.1371/journal.pcbi.1006935.
</details>

- <a name="splatter">[Splatter](https://github.com/Oshlack/splatter)</a> - scRNA-seq simulator and pre-defined differential expression. 6 methods, description of each. Issues with scRNA-seq data - dropouts, zero inflation, proportion of zeros, batch effect. Negative binomial for simulation. No simulation is perfect. <details>
    <summary>Paper</summary>
    Zappia, Luke, Belinda Phipson, and Alicia Oshlack. “Splatter: Simulation of Single-Cell RNA Sequencing Data.” Genome Biology 18, no. 1 (2017): 174. https://doi.org/10.1186/s13059-017-1305-0.
</details>

### Power

- <a name="scpower">[scPower](https://github.com/heiniglab/scPower)</a> - an R package for power calculation for single-cell RNA-seq studies. Estimates power of differential expression and eQTLs using zero-inflated negative binomial distribution. Also, power to detect rare cell types. Figure 1 shows the dependence among experimental design parameters. Tested on several datasets, generalizes well across technologies. [GitHub](https://github.com/heiniglab/scPower) and [Shiny app](http://scpower.helmholtz-muenchen.de/). <details>
    <summary>Paper</summary>
    Schmid, Katharina T., Barbara Höllbacher, Cristiana Cruceanu, et al. “scPower Accelerates and Optimizes the Design of Multi-Sample Single Cell Transcriptomic Studies.” Nature Communications 12, no. 1 (2021): 6625. https://doi.org/10.1038/s41467-021-26779-7.
</details>

- <a name="scopit">[SCOPIT](https://alexdavisscs.shinyapps.io/scs_power_multinomial/)</a> - Shiny app for estimating the number of cells that must be sequenced to observe cell types in a single-cell sequencing experiment. By Alexander Davis <details>
    <summary>Paper</summary>
    Davis, Alexander, Ruli Gao, and Nicholas E. Navin. “SCOPIT: Sample Size Calculations for Single-Cell Sequencing Experiments.” BMC Bioinformatics 20, no. 1 (2019): 566. https://doi.org/10.1186/s12859-019-3167-9.
</details>

- <a name="powsimr">[powsimR](https://github.com/bvieth/powsimR)</a> - an R package for simulating scRNA-seq datasets and assessing performance of differential analysis methods. Supports Poisson, Negative Binomial, and zero inflated NB, or estimates parameters from user-provided data. Simulates differential expression with pre-defined fold changes, estimates power, TPR, FDR, sample size, and for the user-provided dataset. <details>
    <summary>Paper</summary>
    Vieth, Beate, Christoph Ziegenhain, Swati Parekh, Wolfgang Enard, and Ines Hellmann. “powsimR: Power Analysis for Bulk and Single Cell RNA-Seq Experiments.” Bioinformatics 33, no. 21 (2017): 3486–88. https://doi.org/10.1093/bioinformatics/btx435.
</details>

- Power analysis of scRNA-seq using pre-defined concentrations of spike-in controls. Two metrics - sensitivity, accuracy. UMIs do not fully remove amplification bias. 1M reads per sample. Tools for UMI counting, [umis](https://github.com/vals/umis/). <details>
    <summary>Paper</summary>
    Svensson, Valentine, Kedar Nath Natarajan, Lam-Ha Ly, et al. “Power Analysis of Single-Cell RNA-Sequencing Experiments.” Nature Methods 14, no. 4 (2017): 381–87. https://doi.org/10.1038/nmeth.4220.
</details>

- <a name="how-many-cells">[How many cells](https://satijalab.org/howmanycells)</a> do we need to sample so that we see at least n cells of each type. By Satija's lab.

### Benchmarking

- <a name="cellbench">[CellBench](https://bioconductor.org/packages/CellBench/)</a> - an R package for benchmarking of scRNA-seq analysis pipelines. Simulated datasets using mixtures of either cells or RNA from five cancer cell lines, dilution series, ERCC spike-in controls. Four technologies. Methods: normalization, imputation, clustering, trajectory analysis, data integration. Evaluation metrics: silhouette width, correlations, others. Best performers: Normalization - Linnorm, scran, scone; Imputation - kNN, DrImpute; Clustering - all methods are OK, [Seurat](#seurat) performs well; Trajectory - [Slingshot](#slingshot) and [Monocle2](#monocle-2). [Processed datasets used for the analysis](https://github.com/LuyiTian/sc_mixology), [GitHub](https://github.com/Shians/CellBench). <details>
    <summary>Paper</summary>
    Tian, Luyi, Xueyi Dong, Saskia Freytag, et al. “Benchmarking Single Cell RNA-Sequencing Analysis Pipelines Using Mixture Control Experiments.” Nature Methods 16, no. 6 (2019): 479–87. https://doi.org/10.1038/s41592-019-0425-8.
</details>

## Deep learning

- <a name="save">[SAVE](https://github.com/fdu-wangfeilab/sc-save)</a> - a unified multi-condition generative framework for scRNA-seq built on LLM-guided Semantic Gene Blocks (GenePT embeddings + iterative balanced Optimal Transport clustering), a Gene-Block Attention VAE, and a latent DiT Conditional Optimal-Transport Flow Matching model with multi-condition classifier-free guidance. Grouping ~20,000 unordered genes into balanced pathway-coherent blocks collapses self-attention from O(G²) to O(L²) (191× single-GPU training speedup) while recovering biologically interpretable pathway attention. Supports 1–5 covariate conditional cell generation (including unseen combinations), zero-shot batch effect correction (up to 0.83 scIB), and leave-one-cell-type-out perturbation prediction (0.96 avg PCC / 0.86 R²). Benchmarked against [scVI](#scvi), CFGen, scDiffusion, Harmony, [Scanorama](#scanorama), trVAE, scGEN, and CellOT across 8 benchmarks. Python (PyTorch, AnnData/Scanpy), MIT license, installable via `pip install sc-save`. [Project Page](https://save.argonx.dev), [PyPI](https://pypi.org/project/sc-save/), [Demo](https://huggingface.co/spaces/ArGoN1/sc-save-demo). <details>
    <summary>Paper</summary>
    Li, Jiahao, Jiayi Dong, Peng Ye, Xiaochi Zhou, Haohai Lu, and Fei Wang. “SAVE: A Generalizable Framework for Multi-Condition Single-Cell Generation with Gene Block Attention.” International Conference on Learning Representations (ICLR), 2026. https://openreview.net/forum?id=l7QEoK4uDP. https://doi.org/10.48550/arXiv.2604.16776.
</details>

- <a name="cellwhisperer">[Cellwhisperer](https://cellwhisperer.bocklab.org)</a> - chat-based interrogation of human scRNA-seq data. Multimodal embedding of transcriptomes (Geneformer) and their textual annotation (preprocessed, BioBERT) (contrastive learning, CLIP method developed for multimodal embedding of images and text). Trained on GEO (bulk, processed by ARCHS4, and single-cell) and [CELLxGENE](#cellxgene-discover) census (over a million RNA-seq - text pairs). MetaSRA for text annotations. Mixtral 8x7B open-weights LLM for chat queries. Outperforms other sc Foundational Models ([scGPT](#scgpt), UCE for transcriptome embedding, BioGPT for text embedding) in predicting cell characteristics, marker gene identification. Benchmarked on human development scRNA-seq, [Tabula Sapiens](#tabula-sapiens), ImmGen, Pancreas, Colonic scRNA-seq, more. Integrated with [CELLxGENE](https://cellxgene.cziscience.com/docs/01__CellxGene) browser, [GEO datasets](https://cellwhisperer.bocklab.org/geo/). API to 1) chat queries to retrieve information about cells, and 2) get Cellwhisperer scores for queries. [GitHub](https://github.com/epigen/cellwhisperer). <details>
    <summary>Paper</summary>
    Schaefer, Moritz, Peter Peneder, Daniel Malzl, et al. “Multimodal Learning Enables Chat-Based Exploration of Single-Cell Data.” Nature Biotechnology, ahead of print, November 11, 2025. https://doi.org/10.1038/s41587-025-02857-9.
</details>

- <a name="sctranslator">[scTranslator](https://github.com/TencentAILabHealthcare/scTranslator)</a> - a pre-trained large language model for translating single-cell transcriptome to proteome. Transformer-based, Fast Attention Via positive Orthogonal Random features approach (FAVOR+), details on implementation. Trained on bulk and scRNA-seq data paired with proteomics (TCGA, CPTAC, others). Benchmarked against [cTP-Net](https://github.com/zhouzilu/ctpnetpy/tree/master/ctpnet), [sciPENN](https://github.com/jlakkis/sciPENN). Python (Pytorch), Jupyter, in Docker, GPU required. <details>
    <summary>Paper</summary>
    Liu, Linjing, Wei Li, Fang Wang, et al. “A Pre-Trained Large Generative Model for Translating Single-Cell Transcriptomes to Proteomes.” Nature Biomedical Engineering 10, no. 8 (2025): 1672–91. https://doi.org/10.1038/s41551-025-01528-z.
</details>

- <a name="scgpt">[scGPT](https://github.com/bowang-lab/scGPT/tree/main)</a> - a generative pre-trained transformer for scRNA-seq gene and cell embedding analyses (cell type annotation, multi-batch and multi-omics integration, genetic perturbation prediction, gene network inference). Gene tokens are analogous to word tokens, same for cell tokens, condition tokens. Flash-Attention accelerated self-attention implementation. Pre-trained on over 33 million cells (whole human), as well as on brain, blood, pancreas, lung, heart, kidney, intestine datasets. The pre-trained model parameters can be fine-tuned on new data, improving performance. Benchmarked against transformer-based methods TOSICA and [scBert](#scbert) (for cell annotations), [scVI](#scvi), [Seurat](#seurat), Harmony (for batch integration), scGLUE and Seurat (for multi-omics integration). Many datasets used for benchmarking. Pytorch, GPU. [Documentation](https://scgpt.readthedocs.io/en/latest/index.html). <details>
    <summary>Paper</summary>
    Cui, Haotian, Chloe Wang, Hassaan Maan, et al. “scGPT: Toward Building a Foundation Model for Single-Cell Multi-Omics Using Generative AI.” Nature Methods 21, no. 8 (2024): 1470–80. https://doi.org/10.1038/s41592-024-02201-0.
</details>

- <a name="scover">[scover](https://github.com/jacobhepkema/scover)</a> - de novo identification of regulatory motifs and their cell type-specific importance from scRNA-seq or scATAC-seq data. Shallow convolutional neural network on one-hot encoded sequence data, k-fold training and selecting most optimal network, extracting motifs from convolutional filters, cluster them, matching with motifs, associating with peak strength/gene expression. Application for human kidney scRNA-seq data, [Tabula Muris](#tabula-muris), mouse cerebral cortex SNARE-seq data. [Docs](https://scover.readthedocs.io/en/latest/), [Tweet](https://twitter.com/jhepkema/status/1332444937493897216?s=20). <details>
    <summary>Paper</summary>
    Hepkema, Jacob, Nicholas Keone Lee, Benjamin J. Stewart, et al. “Predicting the Impact of Sequence Motifs on Gene Regulation Using Single-Cell Data.” Genome Biology 24, no. 1 (2023): 189. https://doi.org/10.1186/s13059-023-03021-9.
</details>

- <a name="scbert">[scBERT](https://github.com/TencentAILabHealthcare/scBERT)</a> - a pretrained deep neural network, single-cell bidirectional encoder representations from transformers model, for cell type annotation of scRNA-seq data. Gene embeddings are obtained from gene2vec (binned gene expression); such embeddings capture the co-expression similarity (analogous to semantic similarity). Performer to allow for over 16,000 gene inputs. Benchmarked against marker-based ([SCINA](#scina), [Garnett](#garnett), scSorter), correlation-based ([Seurat](#seurat), [SingleR](#singler), scmap_cell, scmap_cluster, Cell_ID), and machine learning methods (SciBet, scNym). Robust to class imbalance, performs well across cohorts and organs, discovers novel cell types. <details>
    <summary>Paper</summary>
    Yang, Fan, Wenchuan Wang, Fang Wang, Yuan Fang, Duyu Tang, Junzhou Huang, Hui Lu, and Jianhua Yao. “scBERT as a Large-Scale Pretrained Deep Language Model for Cell Type Annotation of Single-Cell RNA-Seq Data.” Nature Machine Intelligence 4, no. 10 (September 26, 2022): 852–66. https://doi.org/10.1038/s42256-022-00534-z.
</details>

- <a name="scdha">scDHA</a> - single-cell Decomposition using Hierarchical Autoencoder. Two modules: non-negative kernel autoencoder to remove insignificant genes/components, stacked Bayesian self-learning network (modified variational autoencoder) to project data into low-dimensional space. Clustering, dimensionality reduction and visualization, cell classification, pseudotime inference. Tested on 24 scRNA-seq datasets. Outperforms [SC3](#sc3), [Seurat](#seurat), [SINCERA](#sincera), [CIDR](#cidr), k-means (clustering), PCA, t-SNE, [UMAP](#umap) (visualization), XGBoost, Random Forest, Deep Learning, Gradient Boosted Machine (classification), [Monocle](#monocle) (pseudotime). Fast and scalable. <details>
    <summary>Paper</summary>
    Tran, Duc, Hung Nguyen, Bang Tran, Carlo La Vecchia, Hung N. Luu, and Tin Nguyen. “Fast and Precise Single-Cell Data Analysis Using a Hierarchical Autoencoder.” Nature Communications 12, no. 1 (2021): 1029. https://doi.org/10.1038/s41467-021-21312-2.
</details>

- <a name="dusc">[DUSC](https://github.com/KorkinLab/DUSC)</a> - deep unsupervised clustering of scRNA-seq data. Denoising autoencoder with the number of latent features estimated by PCA (components capturing 95% of variance), followed by expectation-maximization clustering. Tested on five mouse and human datasets (8,055 cells; embryos, sensory neurons, mouse cortex, melanoma). Outperforms (accuracy) K-means, EM, and PCA, ICA, t-SNE, [SIMLR](#simlr) feature learning, approaching supervised random forest in several cases. Python (Theano). <details>
    <summary>Paper</summary>
    Srinivasan, Suhas, Anastasia Leshchyk, Nathan T. Johnson, and Dmitry Korkin. “A Hybrid Deep Clustering Approach for Robust Cell Type Profiling Using Single-Cell RNA-Seq Data.” RNA 26, no. 10 (2020): 1303–19. https://doi.org/10.1261/rna.074427.119.
</details>

- <a name="saucie">[SAUCIE](https://github.com/KrishnaswamyLab/SAUCIE/)</a> - a regularized autoencoder for scRNA-seq data denoising, batch correction, low-dimensional representation and clustering. Three encoding layers (512, 256, 128 neurons), an embedding layer (two dimensional), three decoding layers. Information dimension (ID) regularization encourages binarizable activation of the neurons (helps clustering). A maximal mean discrepancy (MMD) to penalize differences between probability distributions of internal activations of samples (for batch correction across samples). Outperforms many clustering methods, scalable. <details>
    <summary>Paper</summary>
    Amodio, Matthew, David van Dijk, Krishnan Srinivasan, William S. Chen, Hussein Mohsen, Kevin R. Moon, Allison Campbell, et al. “Exploring Single-Cell Data with Deep Multitasking Neural Networks.” Nature Methods, October 7, 2019. https://doi.org/10.1038/s41592-019-0576-7.
</details>

- <a name="scscope">[scScope](https://github.com/AltschulerWu-Lab/scScope)</a> - for extracting informative representations, clustering and analysing cell type composition. Recurrent neural network architecture, variable number of recurrent steps (at step = 1, the architecture is standard autoencoder). Tested on simulated data ([Splatter](#splatter), [SIMLR](#simlr)) and four experimental scRNA-seq datasets, at different sparsity levels, rare subpopulation fractions. Compared with PCA, [ZINB-WaVE](#zinb-wave), [scVI](#scvi), others. Multi-GPU Python, TensorFlow, numpy, scikit-learn implementation. <details>
    <summary>Paper</summary>
    Deng, Yue, Feng Bao, Qionghai Dai, Lani F. Wu, and Steven J. Altschuler. “Scalable Analysis of Cell-Type Composition from Single-Cell Transcriptomics Using Deep Recurrent Learning.” Nature Methods, March 18, 2019. https://doi.org/10.1038/s41592-019-0353-7.
</details>

- <a name="scvi">[scVI](https://github.com/YosefLab/scVI)</a> - low-dimensional representation of scRNA-seq data used for batch correction, imputation, clustering, differential expression. Deep neural networks to approximate the distribution that underlie observed expression values. Zero-inflated negative binomial distribution conditioned on the batch annotation and unobserved random variables. Compared with [DCA](#dca), [ZINB-WAVE](#zinb-wave) on simulated and real large and small datasets. [Perspective by Way & Greene](https://www.nature.com/articles/s41592-018-0230-9). <details>
    <summary>Paper</summary>
    Lopez, Romain, Jeffrey Regier, Michael B. Cole, Michael I. Jordan, and Nir Yosef. “Deep Generative Modeling for Single-Cell Transcriptomics.” Nature Methods 15, no. 12 (2018): 1053–58. https://doi.org/10.1038/s41592-018-0229-2.
</details>

- [Solo](#solo) - semi-supervised deep learning for doublet identification. Variational autoencoder ([scVI](#scvi)) followed by a classifier to detect doublets. Compared with [Scrublet](#scrublet) and [DoubletFinder](#doubletfinder), improves area under the precision-recall curve.

## Spatial transcriptomics

- Overview of spatial technologies. Table 1 - comparison of in situ capture-based technologies, imaging-based, and region of interest-based. Table 2 - tools for all inclusive analysis, deconvolution, CNV inference, cellular interaction, deep learning. Cellular architecture of tumor microenvironment, clinical use. <details>
    <summary>Paper</summary>
    Chen, Julia, Ludvig Larsson, Alexander Swarbrick, and Joakim Lundeberg. “Spatial Landscapes of Cancers: Insights and Opportunities.” Nature Reviews Clinical Oncology 21, no. 9 (September 2024): 660–74. https://doi.org/10.1038/s41571-024-00926-7.
</details>

- [Spatial transcriptomics analysis and tools](https://htmlpreview.github.io/?https://github.com/drieslab/awesome-spatial-data-analysis/blob/main/review_spat_trns_methods.html) review. Commercial technologies (10X Visium, NanoString GeoMx). Cell type annotation, deconvolution, mapping annotations to spatial coordinates, spatial segmentation of transcriptomic profiles. Cell-cell communication, integrative approaches, spatial visualization. Software tools/packages for each analysis, brief description of each. [GitHub: Awesome Spatial transcriptomics methods](https://github.com/drieslab/awesome-spatial-data-analysis). <details>
    <summary>Paper</summary>
    Dries, Ruben, Jiaji Chen, Natalie del Rossi, Mohammed Muzamil Khan, Adriana Sistig, and Guo-Cheng Yuan. “Advances in Spatial Transcriptomic Data Analysis.” Genome Research 31, no. 10 (2021): 1706–18. https://doi.org/10.1101/gr.275224.121.
</details>

- Review of spatial single-cell transcriptomics technologies. Categorized as 1) microdissection-based, 2) in situ hybridization, 3) in situ sequencing, 4) in situ capturing, 5) in silico reconstruction. Timeline (Figure 1), summary of technologies (Table 1), details of each technology, studies, illustrations. <details>
    <summary>Paper</summary>
    Asp, Michaela, Joseph Bergenstråhle, and Joakim Lundeberg. “Spatially Resolved Transcriptomes—Next Generation Tools for Tissue Exploration.” BioEssays 42, no. 10 (2020): 1900221. https://doi.org/10.1002/bies.201900221.
</details>

- [10x Visium spatial transcriptomics tutorial](https://github.com/j-gillespie-dna/STanalysis). R-based ([Seurat](#seurat), SPARK, [CellChat](#cellchat)), starting with the [SpaceRanger](#space-ranger)'s generated hdf5 file, QC, spatial visualization, clustering, annotation with [Sc-Type](https://sctype.app/) (Other options: [singleR](https://bioconductor.org/packages/SingleR/), [Azimuth](https://azimuth.hubmapconsortium.org/)), spatially variable genes (SVGs) detection with SPARK-X (Other options: [SpatialDE](https://github.com/Teichlab/SpatialDE), [nnSVG](https://github.com/lmweber/nnSVG), [SOMDE](https://pypi.org/project/somde/)), cell-cell communication with [CellChat](https://github.com/jinworks/CellChat). <details>
    <summary>Paper</summary>
    Gillespie, Jessica, Juan Xie, Kyeong Joo Jung, Gary Hardiman, Maciej Pietrzak, and Dongjun Chung. “A Gentle Introduction to Spatial Transcriptomic Analysis with 10× Visium Data.” In Tumor Profiling, 297–311. Methods in Molecular Biology. Springer US, 2027. https://doi.org/10.1007/978-1-0716-5711-9_17.
</details>

- <a name="deepspot-m-kidney">[DeepSpot-M kidney (KPMP)](https://github.com/ratschlab/projects2026-kidney-kpmp-analysis)</a> - [DeepSpot-M](#deepspot-m) extended beyond oncology to non-cancerous kidney disease: transcriptome-wide virtual spatial transcriptomics from H&E for KPMP kidney biopsies, linking histopathology to molecular programs of kidney injury, repair, fibrosis and kidney function. <details>
    <summary>Paper</summary>
    Nonchev, Kalin, Yunsu Jang, Stellor Nlandu Khodo, Viktor H. Koelzer, Gunnar Rätsch, and Matthias B. Moor. “Virtual Spatial Transcriptomics Links Kidney Histopathology to Disease-Associated Molecular Programs.” Preprint, medRxiv, November 19, 2026. https://doi.org/10.64898/2026.11.17.26368273.
</details>

- <a name="aestetik">[AESTETIK](https://github.com/ratschlab/aestetik)</a> - Representation learning for multi-modal spatially resolved transcriptomics data (image + expression clustering / domains). <details>
    <summary>Paper</summary>
    Nonchev, Kalin, Sonali Andani, Joanna Ficek-Pascual, et al. “Representation Learning for Multi-Modal Spatially Resolved Transcriptomics Data.” Bioinformatics 42, no. 7 (2026): btag316. https://doi.org/10.1093/bioinformatics/btag316.
</details>

- <a name="deepspot-m">[DeepSpot-M](https://github.com/ratschlab/DeepSpotM)</a> - Multimodal foundation model for transcriptome-wide virtual spatial transcriptomics from histology. <details>
    <summary>Paper</summary>
    Nonchev, Kalin, Sebastian Dawo, Karina Silina, Viktor H. Koelzer, and Gunnar Rätsch. “DeepSpot-M: A Multimodal Foundation Model for Transcriptome-Wide Virtual Spatial Transcriptomics from Histology.” Preprint, medRxiv, June 22, 2026. https://doi.org/10.64898/2026.06.19.26356060.
</details>

- <a name="chatspatial">[ChatSpatial](https://github.com/cafferychen777/ChatSpatial)</a> - MCP server enabling spatial transcriptomics analysis via natural language. Integrates 60+ methods including SpaGCN, STAGATE, [Cell2location](#cell2location), [RCTD](#spacexr), Tangram, [LIANA](#liana)+, [CellRank](#cellrank) for spatial domains, deconvolution, cell communication, and trajectory analysis. Supports Visium, Xenium, MERFISH, Slide-seq. Python package on [PyPI](https://pypi.org/project/chatspatial/). [Documentation](https://cafferyang.com/ChatSpatial/). <details>
    <summary>Paper</summary>
    Yang, Chen, Xianyang Zhang, and Jun Chen. “ChatSpatial: Schema-Enforced Agentic Orchestration for Reproducible and Cross-Platform Spatial Transcriptomics.” Preprint, bioRxiv, March 1, 2026. https://doi.org/10.64898/2026.02.26.708361.
</details>

- <a name="mosaik">[MOSAIK](https://github.com/anthbapt/MOSAIK)</a> (Multi-Origin Spatial Transcriptomics Analysis and Integration Kit), a Python package for processing of spatial transcriptomics data from Nanostring [CosMX](#cosmx) and 10x Xenium. A unified workflow for quality control, normalization, and cross-platform alignment. [SpatialData](#spatialdata) format stored in a Zarr file. Integrates segmentation (Cellpose for CosMx, Voronoi for Xenium). [Single Cell Spatial Transcriptomics Tools](https://github.com/anthbapt/Spatial-Biology-Tools). <details>
    <summary>Paper</summary>
    Baptista, Anthony, Diane Cruiziat, Rosamond Nuamah, Ciro Chiappini, and Anita Grigoriadis. “MOSAIK: Multi-Origin Spatial Transcriptomics Analysis and Integration Kit.” Journal of Open Source Software 11, no. 117 (2026): 8795. https://doi.org/10.21105/joss.08795.
</details>

- <a name="flashdeconv">[FlashDeconv](https://github.com/cafferychen777/flashdeconv)</a> - a high-performance spatial transcriptomics deconvolution method using structure-preserving randomized sketching for atlas-scale and subcellular-resolution platforms (Visium HD, [Stereo-seq](#stereo-seq), Xenium). Employs leverage-score importance sampling to preserve transcriptomically distinct markers, preventing rare cell type signal loss. Processes 1 million spots in ~3 minutes with linear O(N) scaling for both time and memory. No GPU required. Benchmarking on Spotless suite shows Pearson correlation of 0.944, matching top-tier Bayesian methods while accelerating inference by orders of magnitude. Python implementation, scanpy-compatible API. [PyPI](https://pypi.org/project/flashdeconv/). <details>
    <summary>Paper</summary>
    Yang, Chen, Xianyang Zhang, and Jun Chen. “FlashDeconv Reveals Resolution Horizons in Atlas-Scale Spatial Transcriptomics.” Preprint, bioRxiv, December 25, 2025. https://doi.org/10.64898/2025.12.22.696108.
</details>

- <a name="deepspot2cell">[DeepSpot2Cell](https://github.com/ratschlab/DeepSpot2Cell)</a> - Python package for virtual single-cell spatial transcriptomics prediction from H&E images using spot-level supervision. [NeurIPS 2025 Imageomics](https://openreview.net/forum?id=ofCkwXQKaz). <details>
    <summary>Paper</summary>
    Nonchev, Kalin, Glib Manaiev, Viktor H. Koelzer, and Gunnar Rätsch. “DeepSpot2Cell: Predicting Virtual Single-Cell Spatial Transcriptomics from H&E Images Using Spot-Level Supervision.” Preprint, bioRxiv, September 25, 2025. https://doi.org/10.1101/2025.09.23.678121.
</details>

- <a name="spatialmnn">[spatialMNN](https://github.com/Pixel-Dream/spatialMNN)</a> - mutual nearest neighbors algorithm to align multiple spatial transcriptomics samples, their kNN graphs. Compared with BASS, PRECAST, BayesSpace, [BANKSY](#banksy), SLAT, MENDER. Fast, memory-efficient. <details>
    <summary>Paper</summary>
    Zhou, Haowen, Pratibha Panwar, Boyi Guo, Caleb Hallinan, Shila Ghazanfar, and Stephanie C. Hicks. “Spatial Mutual Nearest Neighbors for Spatial Transcriptomics Data.” Bioinformatics 41, no. 8 (2025): btaf403. https://doi.org/10.1093/bioinformatics/btaf403.
</details>

- <a name="sthd">[STHD](https://github.com/yi-zhang/STHD)</a> (probabilistic cell typing of single Spots in whole Transcriptome spatial data with High Definition) - a machine learning method for probabilistic cell typing of single spots in whole-transcriptome high-resolution spatial transcriptomics data (10x VisiumHD). Directly models gene expression at single-spot level to infer cell type identities without cell segmentation or spot aggregation. Addresses sparsity by modeling count statistics, incorporating neighbor similarities, and leveraging reference single-cell RNA-seq data. Two-component loss function - optimizes log likelihood of spot gene counts (Poisson distribution) with the latent cell type variable (reference annotated scRNA-seq dataset required), and denoises sparsity using cross entropy loss based on neighborhood similarity in cell type probabilities. Outputs cell type probabilities and labels for each high-resolution spot. Outperforms six cell typing methods (the deconvolution-based cell typing tools [RCTD](https://github.com/dmcable/spacexr), [CARD](https://yma-lab.github.io/CARD/documentation/04_CARD_Example.html), [Cell2Location](https://cell2location.readthedocs.io/en/latest/notebooks/cell2location_tutorial.html), [Celloscope](https://github.com/szczurek-lab/Celloscope), [Stereoscope](https://github.com/almaan/stereoscope), and the unsupervised method [Banksy](https://github.com/prabhakarlab/Banksy_py/blob/main/slideseqv2_analysis.ipynb)) on simulated and public experimental data. Interactive [STHDviewer](https://yi-zhang-compbio-lab.github.io/STHDviewer_colon_cancer_hd/STHDviewer_crchd.html). <details>
    <summary>Paper</summary>
    Sun, Chuhanwen, and Yi Zhang. “STHD: Probabilistic Cell Typing of Single Spots in Whole Transcriptome Spatial Data with High Definition.” Genome Biology 26, no. 1 (2025): 213. https://doi.org/10.1186/s13059-025-03608-4.
</details>

- <a name="omiclip">OmiCLIP</a> - a transcriptomic-image dual-encoder foundation model for H&E images and transcriptomics (scRNA-seq, bulk and gene markers, Visium data). The ST-bank - training dataset of 2.2M paired images and transcriptomics across 32 organs. Projects data modalities into a shared embedding space. Loki platform with five modules (tissue alignment, annotation via bulk RNA sequencing or marker genes, cell-type decomposition, image-transcriptomics retrieval and spatial transcriptomics gene expression prediction from H&E images). Robust to image noise, sequencing depth. Benchmarked against 22 models (CLIP, CoCa, DeCLIP). [GitHub](https://github.com/GuangyuWangLab2021/Loki) and [Documentation](https://guangyuwanglab2021.github.io/Loki/) with links to data and Python notebooks. [Model](https://huggingface.co/WangGuangyuLab/Loki), needs access approval. <details>
    <summary>Paper</summary>
    Chen, Weiqing, Pengzhi Zhang, Tu N. Tran, et al. “A Visual–Omics Foundation Model to Bridge Histopathology with Spatial Transcriptomics.” Nature Methods 22, no. 7 (2025): 1568–82. https://doi.org/10.1038/s41592-025-02707-1.
</details>

- <a name="kodama">[KODAMA](https://github.com/tkcaccia/KODAMA)</a> algorithm for spatial transcriptomics. Dimensionality reduction considering spatial information (X, Y coordinates attached to gene expression matrix). Cross-validation of spatial label predictions and refinement over several iterations. SVM to refine spatial boundaries. Outperforms BASS, BayesSpace, [BANKSY](#banksy), PRECAST, Louvain, Leiden, Walktrap. Integrated with [Seurat](#seurat), [SpatialExperiment](#spatialexperiment), [Giotto](#giotto). Additional [GitHub](https://github.com/tkcaccia/KODAMAextra), [website](https://tkcaccia.github.io/KODAMA-Analysis/). <details>
    <summary>Paper</summary>
    Abdel-Shafy, Ebtesam A., Moussa Kassim, Alessia Vignoli, et al. “KODAMA Enables Self-Guided Weakly Supervised Learning in Spatial Transcriptomics.” Preprint, bioRxiv, June 1, 2025. https://doi.org/10.1101/2025.05.28.656544.
</details>

- <a name="deepspot">[DeepSpot](https://github.com/ratschlab/DeepSpot)</a> - Python package for predicting spatial transcriptomics from H&E histology images using spatial context. <details>
    <summary>Paper</summary>
    Nonchev, Kalin, Sebastian Dawo, Karina Silina, et al. “DeepSpot: Leveraging Spatial Context for Enhanced Spatial Transcriptomics Prediction from H&E Images.” Preprint, medRxiv, February 12, 2025. https://doi.org/10.1101/2025.02.09.25321567.
</details>

- <a name="spatialdata">[SpatialData](https://github.com/scverse/spatialdata-notebooks)</a> - a community standards-based framework to store, process and annotate multi-platform spatial data. Handles larger-than-memory data and transformations, Zarr file format. Demo on multi-modal Xenium and Visium breast cancer study. Python implementation, integrates with other multi-omics ecosystems (Squidpy, [Scanpy](#scanpy), MONAI, scvi-tools). [Documentation](https://spatialdata.scverse.org/en/latest/index.html). <details>
    <summary>Paper</summary>
    Marconato, Luca, Giovanni Palla, Kevin A. Yamauchi, et al. “SpatialData: An Open and Universal Data Framework for Spatial Omics.” Nature Methods 22, no. 1 (2025): 58–62. https://doi.org/10.1038/s41592-024-02212-x.
</details>

- <a name="xenomake">[Xenomake](https://github.com/qianzhulab/Xenomake)</a> - Snakemake pipeline for processing and sorting xenograft reads from spatial transcriptomics (10x Visium). Paired-end FASTQ input; spatial barcode/UMI tagging, separate STAR alignment to host (mouse) and graft (human) genomes, Xengsort k-mer classification of reads aligned to both, rescue of ambiguous reads by alignment location. Outputs host and graft spot-by-gene matrices. Tested on triple-negative breast cancer and medulloblastoma PDX data. Compared with [Space Ranger](#space-ranger) (integrated human-mouse genome), assigns more reads per gene, detects more genes per spot, with higher cell type specificity of stromal genes. [TNBC PDX data](https://zenodo.org/record/8313189). <details>
    <summary>Paper</summary>
    Strope, Benjamin S., Katherine E. Pendleton, William Z. Bowie, Gloria V. Echeverria, and Qian Zhu. “Xenomake: A Pipeline for Processing and Sorting Xenograft Reads from Spatial Transcriptomic Experiments.” Bioinformatics 40, no. 11 (2024): btae608. https://doi.org/10.1093/bioinformatics/btae608.
</details>

- <a name="sopa">[Sopa](https://github.com/gustaveroussy/sopa)</a> - a technology-invariant, memory-efficient pipeline with a unified visualizer for all image-based spatial omics. Includes segmentation, multi-level annotation, spatial statistics, niche geometry analysis. [SpatialData](#spatialdata) object structure. Output compatible with the Xenium Explorer. Benchmarked on two spatial transcriptomics (MERSCOPE, Xenium) and two multiplex imaging technologies (PhenoCycler, MACSima). Implemented as a Snakemake pipeline, CLI, Python API. <details>
    <summary>Paper</summary>
    Blampey, Quentin, Kevin Mulder, Margaux Gardet, et al. “Sopa: A Technology-Invariant Pipeline for Analyses of Image-Based Spatial Omics.” Nature Communications 15, no. 1 (2024): 4981. https://doi.org/10.1038/s41467-024-48981-z.
</details>

- <a name="stq">[STQ](https://github.com/TheJacksonLaboratory/STQ)</a> - PDX spatial transcriptomics Nextflow pipeline. 10x Genomics Visium with matched H&E images. Xenome read classification, spatial gene expression with [Space Ranger](#space-ranger), extraction of B-allele frequencies (can be used for CNV inference), splicing quantification with [Velocyto](#velocyto), image segmentation with Inception, StarDist, or HoVer-Net CNN. Can be applied to one-species samples. Optimized for SLURM HPC. <details>
    <summary>Paper</summary>
    Domanskyi, Sergii, Anuj Srivastava, Jessica Kaster, et al. “Nextflow Pipeline for Visium and H&E Data from Patient-Derived Xenograft Samples.” Cell Reports Methods 4, no. 5 (2024): 100759. https://doi.org/10.1016/j.crmeth.2024.100759.
</details>

- <a name="banksy">[BANKSY](https://github.com/prabhakarlab/Banksy)</a> (Building Aggregates with a Neighborhood Kernel
and Spatial Yardstick) - highly scalable spatial transcriptomics analysis tool to define both cell types and tissue domains. Embeds cells in a product space of their own and the local neighbourhood transcriptome (cell state and microenvironment). Uses a pair of spatial kernels to encode the transcriptomic structure of the microenvironment, one using the weighted mean of gene expression in each cell's neighborhood and the other using an azimuthal Gabor filter (AGF, capturing the gradient of gene expression in each cell's neighborhood). A single hyperparameter (mixing parameter) can be used to switch between calling cell types or tissue domains. Can be used to find spatial niche-specific cell states, denoise clustering results, run in multisample mode to do spatially informed batch correction, and for domain finding. Applied to various technologies (Slide-seq v1, v2, MERSCOPE, [CosMx](#cosmx), VeraFISH, 10x Visium, spatial proteomics), it detects undescribed biological features. Outperforms the MERINGUE, SpaGCN, [Giotto](#giotto), BayesSpace, SpiceMix, FICT, GraphST, STAGATE methods. Fast, scalable, robust to parameter estimation. [R](https://github.com/prabhakarlab/Banksy) and [Python](https://github.com/prabhakarlab/Banksy_py) implementations, [Seurat wrapper](https://github.com/satijalab/seurat-wrappers/blob/master/docs/banksy.md). [Scripts](https://zenodo.org/records/10258795) to reproduce results. <details>
    <summary>Paper</summary>
    Singhal, Vipul, Nigel Chou, Joseph Lee, et al. “BANKSY Unifies Cell Typing and Tissue Domain Segmentation for Scalable Spatial Omics Data Analysis.” Nature Genetics 56, no. 3 (2024): 431–41. https://doi.org/10.1038/s41588-024-01664-3.
</details>

- <a name="cellcharter">[CellCharter](https://github.com/CSOgroup/cellcharter)</a> - detecting cellular niches in spatial data (Gaussian Mixture Model clustering, Fowlkes-Mallows Index for number of clusters selection), characterize (cluster proportions, cell type enrichment, significant spatial proximity - cluster neighborhood enrichment) and compare them (differential cluster NE). Cluster properties include curl, elongation, linearity, purity. Dimensionality reduction, batch effect correction (VAE, [scVI](#scvi)). Multiple technologies (Visium, [CosMx](#cosmx), MERFISH, multi-omics) support (Squidpy methods for network construction, Delaunay triangulation). Tested on spatial proteomics (CODEX), brain spatial transcriptomics (10x Visium), cancer data. Outperforms (ARI) six methods (DR-SC, UTAG, SOTIP, SEDR, BayesSpace, STAGATE), intro in them. Computationally efficient. <details>
    <summary>Paper</summary>
    Varrone, Marco, Daniele Tavernari, Albert Santamaria-Martínez, Logan A. Walsh, and Giovanni Ciriello. “CellCharter Reveals Spatial Cell Niches Associated with Tissue Remodeling and Cell Plasticity.” Nature Genetics 56, no. 1 (2024): 74–84. https://doi.org/10.1038/s41588-023-01588-4.
</details>

- <a name="tacco">[tacco](https://github.com/simonwm/tacco)</a> - TACCO: Transfer of Annotations to Cells and their COmbinations. <details>
    <summary>Paper</summary>
    Mages, Simon, Noa Moriel, Inbal Avraham-Davidi, et al. “TACCO Unifies Annotation Transfer and Decomposition of Cell Identities for Single-Cell and Spatial Omics.” Nature Biotechnology 41, no. 10 (2023): 1465–73. https://doi.org/10.1038/s41587-023-01657-3.
</details>

- <a name="celery">[CeLEry](https://github.com/QihuangZhang/CeLEry)</a> (Cell Location recovEry) - spatial location prediction from scRNA-seq data. A feed-forward deep neural network trained on scRNA-seq and spatial transcriptomics. Data augmentation (variational autoencoder) improves performance. Logistic loss or rank-consistent logistic loss function (Methods). Tested on 10x Visium data ([LIBD](http://research.libd.org/spatialLIBD/) data), other human and mouse brain data obtained with different technologies, human liver cancer (MERSCOPE), also a HER2-positive, ESR1-positive, and PGR-negative breast tumor dataset obtained from the 10x Xenium platform. Benchmarked against Tangram, spaOTsc, [novoSpaRc](#novosparc). <details>
    <summary>Paper</summary>
    Zhang, Qihuang, Shunzhou Jiang, Amelia Schroeder, Jian Hu, Kejie Li, Baohong Zhang, David Dai, Edward B. Lee, Rui Xiao, and Mingyao Li. “Leveraging Spatial Transcriptomics Data to Recover Cell Locations in Single-Cell RNA-Seq with CeLEry.” Nature Communications 14, no. 1 (July 8, 2023): 4050. https://doi.org/10.1038/s41467-023-39895-3.
</details>

- <a name="celloscope">[Celloscope](https://github.com/szczurek-lab/Celloscope)</a> - marker gene-based cell type deconvolution in spatial transcriptomics data. A Bayesian probabilistic graphical model. Binary matrix of marker gene x cell type as prior knowledge. Cell type counts in each spot as prior for the hidden variable for the total number of cells. Considers unknown cell type. Outperforms Stereoscope, [RCTD](#spacexr), SpatialDWLS, [CellAssign](#cellassign) and immune deconvolution methods ABIS, EPIC, quanTIseq, xCell on simulated data, spatially distinguishes brain structures, dissects immune microenvironment in prostate gland tissue. Robust to noise, marker gene selection, fast. Python. <details>
    <summary>Paper</summary>
    Geras, Agnieszka, Shadi Darvish Shafighi, Kacper Domżał, et al. “Celloscope: A Probabilistic Model for Marker-Gene-Driven Cell Type Deconvolution in Spatial Transcriptomics Data.” Genome Biology 24, no. 1 (2023): 120. https://doi.org/10.1186/s13059-023-02951-8.
</details>

- <a name="cosmx">[CosMx spatial molecular imaging technology](https://nanostring.com/products/cosmx-spatial-molecular-imager/single-cell-imaging-overview/)</a> for spatial profiling of more than 1,000 RNA and 64 proteins at single-cell level. XYZ coordinates. Highly correlated with scRNA-seq. Fresh-frozen and paraffin-embedded. [Human liver and non-small lung cancer data](https://nanostring.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/). <details>
    <summary>Paper</summary>
    He, Shanshan, Ruchir Bhatt, Carl Brown, Emily A. Brown, Derek L. Buhr, Kan Chantranuvatana, Patrick Danaher, et al. “High-Plex Imaging of RNA and Proteins at Subcellular Resolution in Fixed Tissue by Spatial Molecular Imaging.” Nature Biotechnology 40, no. 12 (December 2022): 1794–1806. https://doi.org/10.1038/s41587-022-01483-z.
</details>

- <a name="spatiallibd">[spatialLIBD](https://bioconductor.org/packages/spatialLIBD/)</a> - an R package for 10X Visium spatial transcriptomics data manipulation and visualization. Can handle multiple samples, in contrast to Loupe and [Giotto](#giotto) pipelines. Includes demo data. Integrates with Bioconductor via [SpatialExperiment](#spatialexperiment) class. [Shiny app](http://spatial.libd.org/spatialLIBD/). <details>
    <summary>Paper</summary>
    Pardo, Brenda, Abby Spangler, Lukas M. Weber, et al. “spatialLIBD: An R/Bioconductor Package to Visualize Spatially-Resolved Transcriptomics Data.” BMC Genomics 23, no. 1 (2022): 434. https://doi.org/10.1186/s12864-022-08601-w.
</details>

- <a name="spatialpca">[SpatialPCA](https://github.com/shangll123/SpatialPCA)</a> - spatially aware dimension reduction method, a low dimensional representation of the spatial transcriptomics data with biological signal and preserved spatial correlation structure. Used for spatial domain detection. Outperforms BayesSpace, SpaGCN, HMRF, PCA, NMF in simulation study, better spatial continuity and smoothness, ARI, CHAOS, LISI coefficients. [Code to reproduce the paper](https://github.com/shangll123/SpatialPCA_analysis_codes). [Tutorials](https://lulushang.org/SpatialPCA_Tutorial/index.html). <details>
    <summary>Paper</summary>
    Shang, Lulu, and Xiang Zhou. “Spatially Aware Dimension Reduction for Spatial Transcriptomics.” Nature Communications 13, no. 1 (November 23, 2022): 7203. https://doi.org/10.1038/s41467-022-34879-1.
</details>

- <a name="stellar">[STELLAR](http://snap.stanford.edu/stellar/)</a> (SpaTial cElL LeARning) - a geometric deep learning method for cell-type discovery and identification in spatially resolved single-cell datasets. Input - annotated spatially-resolved single-cell dataset. Graph convolutional network learns latent low-dimensional cell representations spatially and molecularly close. Transfers learned representations on an unannotated dataset. Compared with baseline methods XGBoost, SVM, RF, AdaBoost, as well as single-cell annotation baselines [Seurat](#seurat), scNym, scANVI, outperforms all (Seurat and scNym perform poorly). Robust to normalization strategies, noise, missing values. PyTorch implementation, [GitHub](https://github.com/snap-stanford/stellar). <details>
    <summary>Paper</summary>
    Brbić, Maria, Kaidi Cao, John W. Hickey, Yuqi Tan, Michael P. Snyder, Garry P. Nolan, and Jure Leskovec. “Annotation of Spatially Resolved Single-Cell Data with STELLAR.” Nature Methods 19, no. 11 (November 2022): 1411–18. https://doi.org/10.1038/s41592-022-01651-8.
</details>

- <a name="spatialexperiment">[SpatialExperiment](https://bioconductor.org/packages/SpatialExperiment)</a> - R/Bioconductor package providing data infrastructure (S4 class) for spatial transcriptomics data. Intro into spot-based and molecule-based spatial transcriptomics technologies. `read10xVisium()` reads in SpaceRanger-processed data. Example datasets and visualization tools in the [STexampleData](https://github.com/lmweber/STexampleData), [TENxVisiumData](https://github.com/HelenaLC/TENxVisiumData), and [ggspavis](https://github.com/lmweber/ggspavis) packages. <details>
    <summary>Paper</summary>
    Righelli, Dario, Lukas M. Weber, Helena L. Crowell, et al. “SpatialExperiment: Infrastructure for Spatially-Resolved Transcriptomics Data in R Using Bioconductor.” Bioinformatics 38, no. 11 (2022): 3128–31. https://doi.org/10.1093/bioinformatics/btac299.
</details>

- <a name="cell2location">[cell2location](https://github.com/BayraktarLab/cell2location/)</a> - resolving cell types in spatial transcriptomics by integrating reference scRNA-seq data. Bayesian model accounting for technical variation and borrows information across location. Decomposes spatially resolved multi-cell RNA count matrices into reference signatures. Tested on simulated data (49 cell types from mouse brain scRNA-seq, 2,500 locations by combining cell type patterns and spatial distributions). Outperforms Stereoscope, [Seurat](#seurat), [RCTD](#spacexr), NNLS, SpotLIGHT. Applied to real data, defined 10 astrocyte subtypes (Figure S15B). Input: reference cell type matrix from scRNA-seq and spatial transcriptomics data. <details>
    <summary>Paper</summary>
    Kleshchevnikov, Vitalii, Artem Shmatko, Emma Dann, et al. “Cell2location Maps Fine-Grained Cell Types in Spatial Transcriptomics.” Nature Biotechnology 40, no. 5 (2022): 661–71. https://doi.org/10.1038/s41587-021-01139-4.
</details>

- <a name="stereo-seq">[Stereo-seq](https://db.cngb.org/stomics/mosta/stereo.seq.html)</a> spatial transcriptomics technology. Combines DNA nanoball-patterned (DNB) arrays (random barcodes on a patterned array so each DNB contains the coordinate identity) and tissue RNA capture, achieves cellular resolution. Generates the [mouse organogenesis spatiotemporal transcriptomic atlas (MOSTA)](https://db.cngb.org/stomics/mosta/) to map the spatiotemporal transcriptomic dynamics of the developing mouse embryo. [Raw data](https://db.cngb.org/search/project/CNP0001543/). [SAW](https://github.com/BGIResearch/SAW) - Workflow for analyzing Stereo-seq transcriptomic data. <details>
    <summary>Paper</summary>
    Chen, Ao, Sha Liao, Mengnan Cheng, Kailong Ma, Liang Wu, Yiwei Lai, Xiaojie Qiu, et al. “Spatiotemporal Transcriptomic Atlas of Mouse Organogenesis Using DNA Nanoball-Patterned Arrays.” Cell 185, no. 10 (May 2022): 1777-1792.e21. https://doi.org/10.1016/j.cell.2022.04.003.
</details>

- <a name="paste">[PASTE](https://github.com/raphael-group/paste)</a> - Probabilistic Alignment of Spatial Transcriptomics Experiments, to align and integrate ST data across adjacent tissue slices. Uses spatial coordinate and transcriptomic similarity. Fused Gromov-Wasserstein Optimal Transport, NMF, methodological. <details>
    <summary>Paper</summary>
    Zeira, Ron, Max Land, Alexander Strzalkowski, and Benjamin J. Raphael. “Alignment and Integration of Spatial Transcriptomics Data.” Nature Methods 19, no. 5 (2022): 567–75. https://doi.org/10.1038/s41592-022-01459-6.
</details>

- <a name="spacexr">[spacexr](https://github.com/dmcable/spacexr)</a> - Spatial-eXpression-R: Cell type identification (including cell type mixtures) and cell type-specific differential expression for spatial transcriptomics. <details>
    <summary>Paper</summary>
    Cable, Dylan M., Evan Murray, Luli S. Zou, et al. “Robust Decomposition of Cell Type Mixtures in Spatial Transcriptomics.” Nature Biotechnology 40, no. 4 (2022): 517–26. https://doi.org/10.1038/s41587-021-00830-w.
</details>

- <a name="spatialdecon">[SpatialDecon](https://bioconductor.org/packages/SpatialDecon/)</a> - cell type deconvolution of spatial gene expression (Nanostring GeoMx platform). Log-normal regression instead of the least squares regression, performs better than four other methods. [Supplementary Data S1](https://www.nature.com/articles/s41467-022-28020-5#Sec39) - gene markers for immune and stromal cell types. [GitHub](https://github.com/Nanostring-Biostats/SpatialDecon). <details>
    <summary>Paper</summary>
    Danaher, Patrick, Youngmi Kim, Brenn Nelson, Maddy Griswold, Zhi Yang, Erin Piazza, and Joseph M. Beechem. “Advances in Mixed Cell Deconvolution Enable Quantification of Cell Types in Spatial Transcriptomic Data.” Nature Communications 13, no. 1 (January 19, 2022): 385. https://doi.org/10.1038/s41467-022-28020-5.
</details>

- <a name="giotto">[Giotto](http://spatial.rc.fas.harvard.edu/)</a> - an R framework for spatial transcriptomics analysis pipeline. Two modules, analysis and visualization. Custom S4 data structure. QC, preprocessing, feature selection, dimensionality reduction, clustering, marker gene identification, spatial grid and neighborhood networks, HMRF for spatial gene expression patterns detection. Visualization using tSNE, physical, physicalsimple panels (figures in the paper). Applied to the seqFISH+ dataset with 10K genes profiled in 913 cells. <details>
    <summary>Paper</summary>
    Dries, Ruben, Qian Zhu, Rui Dong, et al. “Giotto: A Toolbox for Integrative Analysis and Visualization of Spatial Expression Data.” Genome Biology 22, no. 1 (2021): 78. https://doi.org/10.1186/s13059-021-02286-2.
</details>

- <a name="clustermap">ClusterMap</a> - clustering of single-cell spatial gene expression data. Multidimensional (neighborhood gene composition) coordinates, considering gene expression profiles in a circular window over each RNA spot, integrated with physical coordinates. Density Peak Clustering (DPC) as the core method. Applied to the mouse primary cortex [STARmap](#starmap) dataset. Better outlines cell/tissue boundaries, morphology. <details>
    <summary>Paper</summary>
    He, Yichun, Xin Tang, Jiahao Huang, et al. “ClusterMap for Multi-Scale Clustering Analysis of Spatial Gene Expression.” Nature Communications 12, no. 1 (2021): 5909. https://doi.org/10.1038/s41467-021-26044-x.
</details>

- Review of methods for integrating scRNA-seq with spatial transcriptomics. Technology (high-plex RNA imaging, spatial barcoding), spatial transcriptomics experimental focuses (tissue homeostasis, development, microenvironment), example studies. Table 3 - spatial integration strategies (deconvolution, mapping, ligand-receptor analysis), tools and their output. <details>
    <summary>Paper</summary>
    Longo, Sophia K., Margaret G. Guo, Andrew L. Ji, and Paul A. Khavari. “Integrating Single-Cell and Spatial Transcriptomics to Elucidate Intercellular Tissue Dynamics.” Nature Reviews Genetics 22, no. 10 (2021): 627–44. https://doi.org/10.1038/s41576-021-00370-8.
</details>

- <a name="novosparc">[NovoSpaRc](https://pypi.org/project/novosparc/)</a> Python package and protocol for reconstruction of spatial positioning of scRNA-seq data. Structural correspondence hypothesis (optimal transport), cells in physical proximity share similar expression profiles. Reference atlas is optional and improves the spatial reconstruction. Input: gene expression matrix and a target space (1D, 2D, or 3D coordinates of the physical space, defaults available). Reference atlas expression is optional. Calculates three cost matrices (cell-cell, location-location, reference atlas), outputs a transport matrix (probabilistic mapping of cells onto the target locations) and the inferred gene expression over the target space. Table 1 - comparison with [Seurat](#seurat), DistMap, Perler, Tangram, CSOmap. Application demo, Python code. [GitHub](https://github.com/rajewsky-lab/novosparc). <details>
    <summary>Paper</summary>
    Moriel, Noa, Enes Senel, Nir Friedman, Nikolaus Rajewsky, Nikos Karaiskos, and Mor Nitzan. “NovoSpaRc: Flexible Spatial Reconstruction of Single-Cell Gene Expression with Optimal Transport.” Nature Protocols 16, no. 9 (2021): 4177–200. https://doi.org/10.1038/s41596-021-00573-7.

    Nitzan, Mor, Nikos Karaiskos, Nir Friedman, and Nikolaus Rajewsky. “Gene Expression Cartography.” Nature 576, no. 7785 (2019): 132–37. https://doi.org/10.1038/s41586-019-1773-3.
</details>

- **GeoMx Whole Transcriptome Atlas (WTA)** - NanoString Digital Spatial Profiling technology for transcriptome-wide spatial profiling of FFPE tissues. In situ hybridization of photocleavable UMI-tagged probes against >18,000 genes, probe collection from user-defined or image-segmented regions, sequencing readout. [CountCorrect](https://github.com/BayraktarLab/CountCorrect) background correction (negative control probes, Poisson sampling noise, NMF). Integration with scRNA-seq ([cell2location](https://github.com/BayraktarLab/cell2location)-WTA model) to map cell types. Applied to the developing human neocortex (16 and 21 gestational weeks): spatial cell type mapping, enrichment of autism genes in deep cortical layers. <details>
    <summary>Paper</summary>
    Roberts, Kenny, Alexander Aivazidis, Vitalii Kleshchevnikov, et al. “Transcriptome-Wide Spatial RNA Profiling Maps the Cellular Architecture of the Developing Human Neocortex.” Preprint, bioRxiv, March 20, 2021. https://doi.org/10.1101/2021.03.20.436265.
</details>

- <a name="stutility">[STUtility](https://github.com/jbergenstrahle/STUtility)</a> - an R package for visualization and analysis of spatial transcriptomics data (10X Visium). Seurat-compatible. [Website](https://ludvigla.github.io/STUtility_web_site/index.html) with tutorials and walkthroughs. <details>
    <summary>Paper</summary>
    Bergenstråhle, Joseph, Ludvig Larsson, and Joakim Lundeberg. “Seamless Integration of Image and Molecular Analysis for Spatial Transcriptomics Workflows.” BMC Genomics 21, no. 1 (2020): 482. https://doi.org/10.1186/s12864-020-06832-3.
</details>

- <a name="stereoscope">[stereoscope](https://github.com/almaan/stereoscope)</a> - Spatial transcriptomics deconvolution using scRNA-seq data. New framework for proportion estimation of each cell type at every capture location. Uses negative binomial distribution for both spatial and scRNA-seq data, parameters estimation from data. Utilizes complete expression profiles instead of marker genes. Input: scRNA-seq matrix, annotations, spatial data matrix (paired data not required). Applied to [mouse brain](http://mousebrain.org/) and human developmental heart spatial data. Tested on synthetic data, modelled after experimental, outperforms [DWLS](https://github.com/dtsoucas/DWLS) and [deconSeq](https://github.com/rosedu1/deconvSeq). [Scripts and data for analyses](https://zenodo.org/record/3951884). Python implementation. <details>
    <summary>Paper</summary>
    Andersson, Alma, Joseph Bergenstråhle, Michaela Asp, Ludvig Bergenstråhle, Aleksandra Jurek, José Fernández Navarro, and Joakim Lundeberg. “Single-Cell and Spatial Transcriptomics Enables Probabilistic Inference of Cell Type Topography.” Communications Biology 3, no. 1 (December 2020): 565. https://doi.org/10.1038/s42003-020-01247-y.
</details>

- **CODEX** - DNA barcoding-based multiplexed imaging technique using multiplex tissue antigen staining (30 surface antigens). Single-cell architecture of mouse spleen, normal and autoimmune (lupus, MRL/lpr mice). Niche concept, neighbor cells interacting with index cells, interactions change in autoimmunity. [GitHub](https://github.com/nolanlab/CODEX), [Data on Mendeley](https://data.mendeley.com/datasets/zjnpwh8m5b/1) - expression of 30 surface antigens and connectivity graph. <details>
    <summary>Paper</summary>
    Goltsev, Yury, Nikolay Samusik, Julia Kennedy-Darling, et al. “Deep Profiling of Mouse Splenic Architecture with CODEX Multiplexed Imaging.” Cell 174, no. 4 (2018): 968-981.e15. https://doi.org/10.1016/j.cell.2018.07.010.
</details>

- <a name="seurat">[Seurat](http://satijalab.org/seurat/)</a> - single-cell RNA-seq for spatial cellular localization, using in situ RNA patterns as a reference. Impute landmark genes, relate them to the reference map. [Tutorial](https://satijalab.org/seurat/pbmc3k_tutorial.html), and [Dave Tang notes](https://davetang.org/muse/2017/08/01/getting-started-seurat/). <details>
    <summary>Paper</summary>
    Satija, Rahul, Jeffrey A. Farrell, David Gennert, Alexander F. Schier, and Aviv Regev. “Spatial Reconstruction of Single-Cell Gene Expression Data.” Nature Biotechnology 33, no. 5 (2015): 495–502. https://doi.org/10.1038/nbt.3192.
</details>

- [awesome_spatial_omics](https://github.com/crazyhottommy/awesome_spatial_omics) - tools and notes for spatial omics, by Ming Tang

- [PrinciplesSTA](https://github.com/lmweber/PrinciplesSTA) - "Principles of Spatial Transcriptomics Analysis with Bioconductor" book, [web version](https://lmweber.org/PrinciplesSTA/devel/)

- [spatialomics.net](http://spatialomics.net/) - Zoom/recorded seminar series on spatial transcriptomics

- Analysis and visualization of spatial transcriptomics data using [scanpy](#scanpy), 10X Genomics Visium and MERFISH data, [Jupyter notebook](https://nbviewer.jupyter.org/github/theislab/scanpy-tutorials/blob/master/analysis-visualization-spatial.ipynb), [Tweet by Fabian Theis](https://twitter.com/fabian_theis/status/1224741146242572289?s=20)

- <a name="brainmapr">[brainmapr](https://github.com/hms-dbmi/brainmapr)</a> - R package to infer spatial location of neuronal subpopulations within the developing mouse brain by integrating single-cell RNA-seq data with in situ RNA patterns from the Allen Developing Mouse Brain Atlas.

- <a name="space-ranger">[Spatial Gene Expression, Space Ranger by 10X Genomics](https://support.10xgenomics.com/spatial-gene-expression/software/overview/welcome)</a>

## Technology

- Review of single-cell sequencing technologies, individual and combined, technical details of each. Combinatorial indexing. Genomic DNA, methylomes, histone modifications, open chromatin, 3D genomics, proteomics, spatial transcriptomics. Table 1 - multiomics technologies, summary. Areas of application, in cancer and cell atlases. Future development, e.g., single-cell metabolomics. <details>
    <summary>Paper</summary>
    Chappell, Lia, Andrew J. C. Russell, and Thierry Voet. “Single-Cell (Multi)omics Technologies.” Annual Review of Genomics and Human Genetics 19, no. 1 (2018): 15–41. https://doi.org/10.1146/annurev-genom-091416-035324.
</details>

- Comparison of six scRNA-seq technologies (CEL-seq2, Drop-seq, MARS-seq, SCRB-seq, Smart-seq, and Smart-seq2) using mouse ESCs. Description of each technology, UMI-based and full length. Power, sensitivity analysis. Table 1 compares TPR, FDR, number of cells, library cost factor. Drop-seq is the cheapest at the expense of higher FDR. <details>
    <summary>Paper</summary>
    Ziegenhain, Christoph, Beate Vieth, Swati Parekh, Björn Reinius, Amy Guillaumet-Adkins, Martha Smets, Heinrich Leonhardt, Holger Heyn, Ines Hellmann, and Wolfgang Enard. “Comparative Analysis of Single-Cell RNA Sequencing Methods.” Molecular Cell 65, no. 4 (February 16, 2017): 631-643.e4. https://doi.org/10.1016/j.molcel.2017.01.023.
</details>

- Comparison of scRNA-seq technologies from Parse Biosciences and 10x Genomics. Description of split-pool and droplet technologies. Shifted-CLR normalization for Parse. Tested on paired PBMC samples. Parse captures more nuclear content (loses cytoplasmic content), has GC bias. Inter-platform variance exceeds biological variance. Ribosomal protein-coding RNA is depleted in Parse relative to 10x. 10x libraries are of higher quality by several measures, regardless of priming strategy. Transcriptome mapping rate is substantially lower for Parse, a larger fraction of Parse reads originate from intronic sequence. Parse exhibits RNA contamination of magnitude comparable to 10x. [GitHub](https://github.com/mcaskey6/10XvParse). <details>
    <summary>Paper</summary>
    Caskey, Maya, and Ingileif Hallgrimsdottir. “A Unified Comparison of 10X Genomics and Parse Biosciences scRNA-Seq Technologies.” Preprint, bioRxiv, October 11, 2026. https://doi.org/10.64898/2026.10.09.758116.
</details>

- **snmCAT-seq** - single-nucleus methylcytosine, chromatin accessibility, and transcriptome sequencing.
Table 1 - other multi-omics technologies. [Protocol](https://www.protocols.io/view/snmcat-v1-n92ld914xg5b/v1). Applied to human brain cortical cell types, 4,358 cells. Diverse correlation between mCH and gene expression (3 types), best for cell type specific expression. Pathway analysis using [SynGO](https://www.syngoportal.org/). Correlation of TF binding with hyper and hypomethylated regions is also diverse. Identification of open chromatin regions from methylation using [gNOMePeaks](https://github.com/karl616/gNOMePeaks). snATAC-seq data processing with [SnapATAC](https://github.com/r3fang/SnapATAC). Excellent Methods for multi-modal data integration/fusion, concatenation of informative PCs from individual modality PCA, then [UMAP](#umap). Non-CG methylation best distinguishes cell types, followed by CG methylation, RNA abundance. Detailed strategies for clustering and manifold learning (consensus clustering on concatenated PCs, evaluating clustering reproducibility and removing outliers, resolution choice). Integration with snRNA-seq using a mutual nearest neighbor approach. Clustering with cross-validation, clustering DNA methylation at different resolution, testing how well it is supported by transcriptomics, 20-50 clusters most optimal. Co-embedding details, intuition, Cross-modality k-partner graph in the shared low dimensional space, distance calculations. Over- and undersplitting scores, [analysis](https://github.com/FangmingXie/mctseq_over_under_splitting/blob/master/over-under-splitting-analysis.ipynb). New data fusion method [SingleCellFusion](https://github.com/mukamel-lab/SingleCellFusion), for multi-omics integration (DNA methylation, ATAC-seq, RNA-seq data). Four steps: preprocessing, within-modality smoothing, cross-modality imputation, clustering and visualization. Outperforms [Scanorama](#scanorama), Harmony, [LIGER](#liger), comparable with [Seurat](#seurat). <details>
    <summary>Paper</summary>
    Luo, Chongyuan, Hanqing Liu, Fangming Xie, et al. “Single Nucleus Multi-Omics Identifies Human Cortical Cell Regulatory Genome Diversity.” Cell Genomics 2, no. 3 (2022): 100107. https://doi.org/10.1016/j.xgen.2022.100107.
</details>

- **SPARC** (Single-Cell Protein And RNA Co-profiling) - combines scRNA-seq (improved Smart-seq2 protocol) with proximity extension assays (PEA) to simultaneously measure global mRNA and 89 intracellular proteins in individual cells. Description of PEA - a proximity-based assay that requires two binding events to generate a DNA reporter molecule (Figure 1). Applied to human embryonic stem cells following directed neural induction (from 0h to 48h). mRNA data highly correlate with regular Smart-seq2 data, not so with protein expression. Temporal reconstruction using mRNA and protein-based profiles produces similar results, suggesting that protein changes follow mRNA changes. [Raw](https://doi.org/10.17044/scilifelab.14207462) and [processed](https://doi.org/10.17044/scilifelab.14207909) data at SciLifeLab Data Repository. [GitHub](https://github.com/b97jre/SPARC). <details>
    <summary>Paper</summary>
    Reimegård, Johan, Marcel Tarbier, Marcus Danielsson, Jens Schuster, Sathishkumar Baskaran, Styliani Panagiotou, Niklas Dahl, Marc R. Friedländer, and Caroline J. Gallant. “A Combined Approach for Single-Cell mRNA and Intracellular Protein Expression Analysis.” Communications Biology 4, no. 1 (December 2021): 624. https://doi.org/10.1038/s42003-021-02142-w.
</details>

- **SHARE-seq** - simultaneous profiling of scRNA-seq and sc-ATAC-seq from the same cells. Built upon SPLiT-seq, a combinatorial indexing method. Confirmed by separate scRNA-seq and scATAC-seq datasets. Lineage-determining genes are marked by domains of regulatory chromatin (DORCs). Chromatin accessibility at DORCs precedes gene expression. [Visualization of SHARE-seq skin data](https://buenrostrolab.shinyapps.io/skinnetwork/) <details>
    <summary>Paper</summary>
    Ma, Sai, Bing Zhang, Lindsay M. LaFave, Andrew S. Earl, Zachary Chiang, Yan Hu, Jiarui Ding, et al. “Chromatin Potential Identified by Shared Single-Cell Profiling of RNA and Chromatin.” Cell 183, no. 4 (November 2020): 1103-1116.e20. https://doi.org/10.1016/j.cell.2020.09.056.
</details>

- Comparison of scRNA-seq technologies (Smart-seq2, CEL-seq2, 10X Chromium, Drop-seq, Seq-Well, inDrops, sci-RNA-seq). Many assessment metrics described. 10X data perform best. [scumi](https://bitbucket.org/jerry00/scumi-dev/src/master/) Python package for uniform scRNA-seq data processing irrespective of technology. <details>
    <summary>Paper</summary>
    Ding, Jiarui, Xian Adiconis, Sean K. Simmons, et al. “Systematic Comparison of Single-Cell and Single-Nucleus RNA-Sequencing Methods.” Nature Biotechnology 38, no. 6 (2020): 737–46. https://doi.org/10.1038/s41587-020-0465-8.
</details>

- Comparative analysis of scRNA-seq on BGISEQ-500 and Illumina HiSeq platforms. Overview of BGISEQ-500 technology, combinatorial probe-anchor synthesis. Assessment of sensitivity (the minimum number of spike-ins detected per single cell) and accuracy (correlation between the estimated abundances of input spike-ins and the detected ones). Highly comparable performance, but BGISEQ-500 is cheaper. Dataset: mouse embryonic stem cells (mESCs) and human K562 cells, RNA spike-ins (ERCCs, SIRVs), single- and paired-end reads (50 and 100bp), SMARTer and Smart-seq2 protocols - available on ArrayExpress, BioProject, SRA. <details>
    <summary>Paper</summary>
    Natarajan, Kedar Nath, Zhichao Miao, Miaomiao Jiang, et al. “Comparative Analysis of Sequencing Technologies for Single-Cell Transcriptomics.” Genome Biology 20, no. 1 (2019): 70. https://doi.org/10.1186/s13059-019-1676-5.
</details>

- Review of scRNA-seq experimental design, from experimental to bioinformatics steps. Cell isolation (FACS, microfluidics, droplet-based), mRNA capture, RT and amplification (poly-A tails, template switching, IVT), quantitative standards (spike-ins, UMIs), transcript quantification, normalization, batch effect removal, visualization. <details>
    <summary>Paper</summary>
    Dal Molin, Alessandra, and Barbara Di Camillo. “How to Design a Single-Cell RNA-Sequencing Experiment: Pitfalls, Challenges and Perspectives.” Briefings in Bioinformatics 20, no. 4 (2019): 1384–94. https://doi.org/10.1093/bib/bby007.
</details>

- Review (tutorial) of the experimental design of scRNA-seq studies. Four phases: sample preparation, sequencing, data processing, data analysis. Tissue-specific dissociation enzymes, sample preservation (cryopreservation, methanol fixation, nuclei), required cell numbers, doublets, capture efficiency, costs. Compares microtiter-plate-based (Smart-seq2, CEL-seq2, etc.), microfluidic (integrated fluidic circuits, nanowells, droplets), and split-pool barcoding (SPLiT-seq, sci-RNA-seq) methods (Table 3). Overview of alignment, quantification, normalization, batch correction, imputation, clustering, DE, and trajectory tools. <details>
    <summary>Paper</summary>
    Lafzi, Atefeh, Catia Moutinho, Simone Picelli, and Holger Heyn. “Tutorial: Guidelines for the Experimental Design of Single-Cell RNA Sequencing Studies.” Nature Protocols 13, no. 12 (2018): 2742–57. https://doi.org/10.1038/s41596-018-0073-y.
</details>

- <a name="sci-car">[Sci-CAR, single-cell RNA- and ATAC-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117089)</a>. Two experiments: 1) Lung adenocarcinoma A549 cells, dexamethasone treatment over 3 timepoints. 2) Mixture of HEK293T (human) and NIH3T3 (mouse) cells. Differential gene expression, accessibility analysis, clustering. Linking distal open chromatin to genes, 44% map to nearest, 21% to the second nearest. Gene expression counts and ATAC-seq peaks, https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117089 <details>
    <summary>Paper</summary>
    Cao, Junyue, Darren A. Cusanovich, Vijay Ramani, et al. “Joint Profiling of Chromatin Accessibility and Gene Expression in Thousands of Single Cells.” Science 361, no. 6409 (2018): 1380–85. https://doi.org/10.1126/science.aau0730.
</details>

- **snmC-seq2** - single-cell DNA methylation, improved read mapping, reduced artifacts, enhanced throughput, library complexity, coverage over previously developed snmC-seq. Uses random primers with A/T/C nucleotides. Protocol in the [supplementary methods](https://www.nature.com/articles/s41467-018-06355-2#Sec15). Raw data on [GSE112471](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE112471), [Data visualization](http://neomorph.salk.edu/snmC-eq2.php). Code on [GitHub](https://github.com/zhoujt1994/Luo2018_ncomm). <details>
    <summary>Paper</summary>
    Luo, Chongyuan, Angeline Rivkin, Jingtian Zhou, Justin P. Sandoval, Laurie Kurihara, Jacinta Lucero, Rosa Castanon, et al. “Robust Single-Cell DNA Methylome Profiling with snmC-Seq2.” Nature Communications 9, no. 1 (December 2018): 3824. https://doi.org/10.1038/s41467-018-06355-2.
</details>

- Review of the development of scRNA-seq technologies, focused on the exponential increase in the number of cells profiled per study, from a few cells to hundreds of thousands in under a decade. Key advances: whole-transcriptome amplification (PCR, in vitro transcription), sample multiplexing and barcoding, integrated fluidic circuits, liquid-handling robotics, nanodroplets, picowells, in situ combinatorial barcoding (Figure 1). Limitations: large cell suspension volumes, tissue dissociation and storage, sequencing cost, loss of spatial context. <details>
    <summary>Paper</summary>
    Svensson, Valentine, Roser Vento-Tormo, and Sarah A. Teichmann. “Exponential Scaling of Single-Cell RNA-Seq in the Past Decade.” Nature Protocols 13, no. 4 (2018): 599–604. https://doi.org/10.1038/nprot.2017.149.
</details>

- **REAP-seq** (RNA expression and protein sequencing assay) - simultaneous quantification of proteins and transcripts in single cells. Antibodies conjugated to DNA barcodes (8-bp, poly(dA)), droplet microfluidics (10x Genomics). Up to 82 antibodies and >20,000 genes in one workflow. Protein measurements agree with flow cytometry (PBMCs), more sensitive than mRNA for several markers, can distinguish isoforms (CD45RA, CD45RO) missed by 3' sequencing. Applied to assess costimulatory effects of a CD27 agonist on CD8+ T cells and to characterize an unknown cell type. Data: [GSE100501](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100501), [code](https://github.com/kelvinxz/RS_aligner). <details>
    <summary>Paper</summary>
    Peterson, Vanessa M., Kelvin Xi Zhang, Namit Kumar, et al. “Multiplexed Quantification of Proteins and Transcripts in Single Cells.” Nature Biotechnology 35, no. 10 (2017): 936–39. https://doi.org/10.1038/nbt.3973.
</details>

- <a name="scirna-seq">[sciRNA-seq](http://atlas.gs.washington.edu/hub/)</a> - single-cell combinatorial indexing RNA-seq technology and sequencing of C. elegans, ~49,000 cells, 27 cell types. Data and R code. <details>
    <summary>Paper</summary>
    Cao, Junyue, Jonathan S. Packer, Vijay Ramani, et al. “Comprehensive Single-Cell Transcriptional Profiling of a Multicellular Organism.” Science 357, no. 6352 (2017): 661–67. https://doi.org/10.1126/science.aam8940.
</details>

- **Drop-seq technology** - single cells encapsulated in lipid droplets with nanoparticles with cell- and UMI barcodes. Barcoding strategy, "split-and-pool" synthesis cycles to synthesize 12bp cell barcodes, then 8bp UMI synthesis (Figure 1). Majority of droplets are empty, doublets depend on initial cell concentration. Example on a mixture of 589 human HEK and 412 mouse 3T3 cells. Expression profiles from 49,300 retinal cells profiled using Drop-seq. 13,155 largest libraries, reduce dimensionality by PCA to 32 components (decided by permutation), tSNE for visualization. 39 clusters matched to known cell types. [GEO GSE63473](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63473). <details>
    <summary>Paper</summary>
    Macosko, Evan Z., Anindita Basu, Rahul Satija, et al. “Highly Parallel Genome-Wide Expression Profiling of Individual Cells Using Nanoliter Droplets.” Cell 161, no. 5 (2015): 1202–14. https://doi.org/10.1016/j.cell.2015.05.002.
</details>

- **inDrop** - droplet single-cell technology. Each drop hosts a hydrogel with photocleavable combinatorially barcoded primers (photo-cleavable spacer - T7 RNAP promoter - sequencing adaptor - cell barcode - UMI - polyT). Tested on a 50/50% mixture of mouse ES and human K562 cells. Low barcoding error rate (4%), multiplet rate up to 10%, sensitivity (the likelihood of detecting an expressed gene) 7%. PCA distinguishes cell populations. <details>
    <summary>Paper</summary>
    Klein, Allon M., Linas Mazutis, Ilke Akartuna, et al. “Droplet Barcoding for Single-Cell Transcriptomics Applied to Embryonic Stem Cells.” Cell 161, no. 5 (2015): 1187–201. https://doi.org/10.1016/j.cell.2015.04.044.
</details>

- Review of single-cell DNA and RNA sequencing technologies and applications. Single-cell isolation methods for abundant and rare cells, with advantages and disadvantages (Table 1). Whole-genome (DOP-PCR, MDA, MALBAC) and whole-transcriptome (oligo dT-anchor, template switching) amplification methods (Figure 2). Technical errors of amplification (Table 2). Applications in cancer, microbiology, neurobiology, tissue mosaicism, germline transmission, embryogenesis, organogenesis, immunology, prenatal genetic diagnosis (Figure 3). Computational analysis challenges, alternatives to single-cell sequencing. <details>
    <summary>Paper</summary>
    Wang, Yong, and Nicholas E. Navin. “Advances and Applications of Single-Cell Sequencing Technologies.” Molecular Cell 58, no. 4 (2015): 598–609. https://doi.org/10.1016/j.molcel.2015.05.005.
</details>

- **Unique molecular identifiers (UMIs)** - quantitative scRNA-seq by counting molecules tagged with random sequences (5-bp) during reverse transcription. UMIs nearly eliminate amplification noise, provide an absolute expression scale. Microfluidic sample preparation (Fluidigm C1) and optimized reagents give a fivefold improvement in mRNA capture efficiency (48%, ERCC spike-ins). Mouse embryonic stem cells: most genes show noise close to the Poisson limit, 118 significantly noisy genes, coexpression reveals epiblast-like and pluripotent-like substates. Data: [GSE46980](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE46980). <details>
    <summary>Paper</summary>
    Islam, Saiful, Amit Zeisel, Simon Joost, et al. “Quantitative Single-Cell RNA-Seq with Unique Molecular Identifiers.” Nature Methods 11, no. 2 (2014): 163–66. https://doi.org/10.1038/nmeth.2772.
</details>

- [Collections of library structure and sequence of popular single cell genomic methods](https://teichlab.github.io/scg_lib_structs/) from Sarah Teichmann's group. [GitHub](https://github.com/Teichlab/scg_lib_structs)

### 10X Genomics

- 10X technology. Details of each wet-lab step, sequencing, and basic computational analysis. Calling SNPs from scRNA-seq data. Reduce dimensionality with PCA (50 PCs), K-means to assign cluster labels, visualizing with tSNE. [Code for the paper](https://github.com/10XGenomics/single-cell-3prime-paper). [scRNA-Seq dataset of 3000 peripheral blood mononuclear cells (PBMCs)](https://support.10xgenomics.com/single-cell-gene-expression/datasets) <details>
    <summary>Paper</summary>
    Zheng, Grace X. Y., Jessica M. Terry, Phillip Belgrader, et al. “Massively Parallel Digital Transcriptional Profiling of Single Cells.” Nature Communications 8, no. 1 (2017): 14049. https://doi.org/10.1038/ncomms14049.
</details>

- [10X Genomics list of publications](https://www.10xgenomics.com/resources/publications/), categorized by species, tissue types, journals, technology

- [Cell Ranger, Loupe Cell Browser software download](https://support.10xgenomics.com/single-cell-gene-expression/software/downloads/latest), 10X Genomics

- [Cell Ranger R kit](https://support.10xgenomics.com/single-cell-gene-expression/software/pipelines/latest/rkit) by 10X Genomics

- [Getting started with Cell Ranger](https://davetang.org/muse/2018/08/09/getting-started-with-cell-ranger/) by Dave Tang

- [An R script for importing the fragments file from the CellRanger output and making a SummarizedExperiment](https://github.com/caleblareau/scATAC_10X_raw_to_kmers/blob/master/example_kmers.R), by Caleb Lareau.

#### 10X QC

- <a name="10xqc">[10xqc.com](https://10xqc.com/)</a> - Submit your 10X Cell Ranger® report and compare to data from 155 other reports, contributed by other users from across the globe. This tool was developed to allow users of 10X Genomics single-cell 3'mRNA-seq technology to share their experiences. Requires `web_summary.html` upload. [GitHub](https://github.com/s-andrews/10XQC).

- <a name="bxcheck">[bxcheck](https://github.com/pd3/bxcheck)</a> - Toolset for QC and processing 10x genomics data. https://github.com/pd3/bxcheck

- [What is sequencing saturation?](https://kb.10xgenomics.com/hc/en-us/articles/115005062366-What-is-sequencing-saturation-) by 10X Genomics

## Data

- <a name="scbasecount">[scBaseCount](https://github.com/ArcInstitute/arc-virtual-cell-atlas)</a> - AI-curated uniformly processed 10x scRNA-seq data repository. Over 230 million cells spanning 21 organisms and 72 tissues. [SRAgent](https://github.com/ArcInstitute/SRAgent) agentic workflow built with [LangGraph](https://github.com/langchain-ai/langgraph) to scan eSearch, eSummary, eFetch, eLink, NCBI HTML scraping, SRA BigQuery, sra-stat, and fastq-dump. [scRecounter](https://github.com/ArcInstitute/scRecounter) Nextflow pipeline, 10x references, STARsolo. All STARsolo count matrices are located on Google Cloud Storage at gs://arc-ctc-scBaseCount/2025-02-25. [Documentation](https://github.com/ArcInstitute/arc-virtual-cell-atlas/blob/main/scBaseCount/README.md). <details>
    <summary>Paper</summary>
    Youngblut, Nicholas D., Christopher Carpenter, Arshia Nayebnazar, et al. “scBaseCount: An AI Agent-Curated, Standardized, Auto-Updated Single-Cell Data Repository.” Cell 189, no. 19 (2026): 5932-5944.e6. https://doi.org/10.1016/j.cell.2026.08.025.
</details>

- <a name="scperturb">[scPerturb](https://projects.sanderlab.org/scperturb/)</a> - integration of 44 public scRNA-seq/scATAC-seq data. Energy statistics (E-statistics) for quantification of perturbation strength on dimensionality-reduced data (20 PCs from PCA on 2000 highly variable genes), similarity among perturbations, significance testing (10K permutations). Bias-correcting variant of E-distances that improves performance in low cell count regimes. Robust to asymmetric sample size. Various technologies, processing with [Scanpy](#scanpy) (scRNA-seq), ArchR (scATAC-seq). Methods for the E-distance statistics calculation. [Data explorer](https://projects.sanderlab.org/scperturb/datavzrd/scPerturb_vzrd_v1/dataset_info/index_1.html), [RNA and protein](https://zenodo.org/records/13350497) h5ad files, [ATAC-seq](https://zenodo.org/records/7058382) counts.mtx and .csv annotations. [GitHub](https://github.com/sanderlab/scPerturb). [scperturb](https://pypi.org/project/scperturb/) Python package for E-statistics calculation. <details>
    <summary>Paper</summary>
    Peidli, Stefan, Tessa D. Green, Ciyue Shen, et al. “scPerturb: Harmonized Single-Cell Perturbation Data.” Nature Methods 21, no. 3 (2024): 531–40. https://doi.org/10.1038/s41592-023-02144-y.
</details>

- <a name="single-cell-expression-atlas">[Single Cell Expression Atlas](https://www.ebi.ac.uk/gxa/sc/home)</a> at EMBL-EBI. Human, mouse, drosophila, zebrafish, chicken, rat. Transcriptomics, protein expression (Mass-Spectrometry). Aggregates data from other repositories, [Tabula Sapiens](#tabula-sapiens)/Muris, Human Lung Cell Atlas, GTEx, others. 
Metadata, Cell Type Wheel, an interactive visualization tool. <details>
    <summary>Paper</summary>
    George, Nancy, Silvie Fexova, Alfonso Munoz Fuentes, Pedro Madrigal, Yalan Bi, Haider Iqbal, Upendra Kumbham, et al. “Expression Atlas Update: Insights from Sequencing Data at Both Bulk and Single Cell Level.” Nucleic Acids Research 52, no. D1 (January 5, 2024): D107–14. https://doi.org/10.1093/nar/gkad1021.
</details>

- <a name="singlecellmultimodal">[SingleCellMultiModal](https://bioconductor.org/packages/SingleCellMultiModal/)</a> - an R data package with landmark datasets from important single-cell multimodal protocols, including CITE-Seq, ECCITE-Seq, SCoPE2, scNMT, 10X Multiome, seqFISH, and G&T. RNA, protein, open chromatin, methylation, spatial data modalities. Data in MultiAssayExperiment format. Mouse, human. Blood, brain, fibroblast cells. <details>
    <summary>Paper</summary>
    Eckenrode, Kelly B., Dario Righelli, Marcel Ramos, Ricard Argelaguet, Christophe Vanderaa, Ludwig Geistlinger, Aedin C. Culhane, et al. “Curated Single Cell Multimodal Landmark Datasets for R/Bioconductor.” Edited by Mingyao Li. PLOS Computational Biology 19, no. 8 (August 25, 2023): e1011324. https://doi.org/10.1371/journal.pcbi.1011324.
</details>

- <a name="celllandscape">[CellLandscape](https://bis.zju.edu.cn/cellatlas/)</a> - integrated online portal of a cross-species (2.6 million cells from mice, zebrafish, drosophila, Microwell-seq technology) cell landscape throughout the lifespan. Intro about multi-organism scRNA-seq databases. 177 cell types in mouse, 143 cell types in zebrafish, 85 cell types in drosophila. Biological characterization. MCA ([Mouse Cell Atlas](#mouse-cell-atlas)), over 1M cells from over 10 tissues, differentiation, development and ageing processes. Includes human cell landscape (>700,000 cells from over 50 tissues), axolotl, xenopus, earthworm, monkey, rat, other organisms. Gene search/expression in various cell types, cell type mapping from lists of genes, age-associated genes. <details>
    <summary>Paper</summary>
    Wang, Renying, Peijing Zhang, Jingjing Wang, Lifeng Ma, Weigao E, Shengbao Suo, Mengmeng Jiang, et al. “Construction of a Cross-Species Cell Landscape at Single-Cell Level.” Nucleic Acids Research 51, no. 2 (January 25, 2023): 501–16. https://doi.org/10.1093/nar/gkac633.
</details>

- <a name="ucsc-cell-browser">[UCSC cell browser](http://cells.ucsc.edu/)</a> - web interface, Python pipeline and Javascript scatter plot library for single-cell datasets visualization. Static HTML/CSS files for visualizing via a local server. Scripts for data import (cbImportCellranger, scImportSeurat, cbImportScanpy, etc.), or for building from text files (expression matrix, cell metadata with cluster definition, cell coordinates). Pre-processing of an expression matrix by filtering, PCA, nearest-neighbors, clustering, t-SNE and [UMAP](#umap). Many pre-built datasets are available, including several landmark datasets. [Documentation](https://cellbrowser.readthedocs.io/en/master/), [GitHub](https://github.com/maximilianh/cellBrowser). <details>
    <summary>Paper</summary>
    Speir, Matthew L., Aparna Bhaduri, Nikolay S. Markov, et al. “UCSC Cell Browser: Visualize Your Single-Cell Data.” Bioinformatics 37, no. 23 (2021): 4578–80. https://doi.org/10.1093/bioinformatics/btab503.
</details>

- <a name="sceiad">[scEiaD](https://plae.nei.nih.gov)</a> - scRNA-seq data of the eye. 1.2 million single-cell back of the eye transcriptomes across 28 studies, 18 publications, and 3 species. <details>
    <summary>Paper</summary>
    Swamy, Vinay S., Temesgen D. Fufa, Robert B. Hufnagel, and David M. McGaughey. “Building the Mega Single-Cell Transcriptome Ocular Meta-Atlas.” GigaScience 10, no. 10 (2021): giab061. https://doi.org/10.1093/gigascience/giab061.
</details>

- <a name="muscdata">[muscData](https://bioconductor.org/packages/muscData/)</a> - Multi-sample multi-group scRNA-seq data R package <details>
    <summary>Paper</summary>
    Crowell, Helena L., Charlotte Soneson, Pierre-Luc Germain, et al. “muscat Detects Subpopulation-Specific State Transitions from Multi-Sample Multi-Condition Single-Cell Transcriptomics Data.” Nature Communications 11, no. 1 (2020): 6077. https://doi.org/10.1038/s41467-020-19894-4.
</details>

- [A list of scRNA-seq studies](http://www.nxn.se/single-cell-studies/). List of scRNA-seq databases (The Human Cell Atlas, JingleBells, conquer, [PanglaoDB](#panglaodb), the EMBL-EBI [Single Cell Expression Atlas](#single-cell-expression-atlas), [Single Cell Portal](#broad-single-cell-portal), [scRNASeqDB](#scrnaseqdb)). Number of cell types is directly proportional to the number of cells analyzed. [The single cell studies database](https://docs.google.com/spreadsheets/d/1En7-UV0k0laDiIfjFkdn7dggyR7jIk3WH8QgXaMOZF0/edit#gid=935747368), over 1000 studies, Google Sheet. [Tweet by Valentine Svensson](https://twitter.com/vallens/status/1263477436513206273?s=20). <details>
    <summary>Paper</summary>
    Svensson, Valentine, Eduardo da Veiga Beltrame, and Lior Pachter. “A Curated Database Reveals Trends in Single-Cell Transcriptomics.” Database 2020 (2020): baaa073. https://doi.org/10.1093/database/baaa073.
</details>

- <a name="fuma">[FUMA](https://github.com/Kyoko-wtnb/FUMA_scRNA_data)</a> - Functional Mapping and Annotation of GWAS using 43 scRNA-seq datasets (human and mouse). MAGMA Cell type-specific enrichment. [Applied to 26 GWAS disorders](https://fuma.ctglab.nl/). Processed data and instructions for self-download. <details>
    <summary>Paper</summary>
    Watanabe, Kyoko, Maša Umićević Mirkov, Christiaan A. de Leeuw, Martijn P. van den Heuvel, and Danielle Posthuma. “Genetic Mapping of Cell Type Specificity for Complex Traits.” Nature Communications 10, no. 1 (2019): 3222. https://doi.org/10.1038/s41467-019-11181-1.
</details>

- <a name="panglaodb">[PanglaoDB](https://panglaodb.se/)</a> - a web server for exploration of mouse and human single-cell RNA sequencing data. 10X Genomics, Chromium, Smart-seq2 data processed using a unified computational pipeline. [Search](https://panglaodb.se/search.html) for gene, browse and visualize [studies](https://panglaodb.se/samples.html), explore cell type gene expression [markers](https://panglaodb.se/markers.html?cell_type=%27choose%27), raw and RData [data download](https://panglaodb.se/bulk.html). <details>
    <summary>Paper</summary>
    Franzén, Oscar, Li-Ming Gan, and Johan L. M. Björkegren. “PanglaoDB: A Web Server for Exploration of Mouse and Human Single-Cell RNA Sequencing Data.” Database 2019 (2019): baz046. https://doi.org/10.1093/database/baz046.
</details>

- <a name="scportalen">[SCPortalen](http://single-cell.clst.riken.jp/)</a> - database of scRNA-seq datasets from the International Nucleotide Sequence Database Collaboration (INSDC). Manually curated datasets with metadata, QC's, processed, PCA and tSNE coordinates, FPKM gene expression. <details>
    <summary>Paper</summary>
    Abugessaisa, Imad, Shuhei Noguchi, Michael Böttcher, et al. “SCPortalen: Human and Mouse Single-Cell Centric Database.” Nucleic Acids Research 46, no. D1 (2018): D781–D787. https://doi.org/10.1093/nar/gkx949.
</details>

- <a name="scrnaseqdb">[scRNASeqDB](https://bioinfo.uth.edu/scrnaseqdb/)</a> - a human-oriented scRNA-seq database. 38 studies, 200 cell types. <details>
    <summary>Paper</summary>
    Cao, Yuan, Junjie Zhu, Peilin Jia, and Zhongming Zhao. “scRNASeqDB: A Database for RNA-Seq Based Gene Expression Profiles in Human Single Cells.” Genes 8, no. 12 (2017): 368. https://doi.org/10.3390/genes8120368.
</details>

- <a name="broad-single-cell-portal">[Broad Single Cell Portal](https://singlecell.broadinstitute.org/single_cell)</a> - scRNA-seq data from human, mouse, and more. Description, download

- <a name="cellxgene-discover">[CZ CELLxGENE Discover](https://cellxgene.cziscience.com/)</a> - single cell data collections, datasets, gene expression. Downloadable. [CuratedAtlasQueryR](https://github.com/stemangiola/CuratedAtlasQueryR) - an R package for the programmatic exploration and retrieval of the harmonised, curated and reannotated CELLxGENE single-cell human cell atlas. Data can be retrieved at cell, sample, or dataset levels based on filtering criteria.

- [10X Genomics Visium spatial transcriptomics data](https://support.10xgenomics.com/spatial-gene-expression/datasets) - adult human/mouse brain, human breast cancer

- [Detailed description of 9 datasets and download links](https://github.com/JinmiaoChenLab/Batch-effect-removal-benchmarking), from Tran et al. "[A Benchmark of Batch-Effect Correction Methods for Single-Cell RNA Sequencing Data](https://doi.org/10.1186/s13059-019-1850-9)" study. Dataset 1: human dendritic cells, Dataset 2: mouse cell atlas, Dataset 3: simulation, Dataset 4: human pancreas, Dataset 5: human peripheral blood mononuclear cell (PBMC), Dataset 6: cell line, Dataset 7: mouse retina, Dataset 8: mouse brain, Dataset 9: human cell atlas

- [Conquer DB of scRNA-seq datasets as R MultiAssayExperiment objects](http://imlspenticton.uzh.ch:3838/conquer/).

- [10X Genomics datasets](https://support.10xgenomics.com/single-cell-gene-expression/datasets)

- <a name="immunogenomics">[Immunogenomics.io](https://immunogenomics.io/)</a> - immunology and genomics data, visualization and download.

- <a name="scrnaseq">[scRNAseq](https://bioconductor.org/packages/scRNAseq/)</a> - Collection of Public Single-Cell RNA-Seq Datasets, to play with in R

- [CellBench data](https://github.com/LuyiTian/CellBench_data), single cell RNA-seq benchmarking, R SingleCellExperiment object.

- [SingleCellExperiment data](https://hemberg-lab.github.io/scRNA.seq.datasets/), human and mouse, brain, embryo development, embryo stem cells, hematopoietic stem cells, pancreas, retina, other tissues. [GitHub](https://github.com/hemberg-lab/scRNA.seq.datasets)

- [12 scRNA-seq datasets](http://github.com/pcahan1/singleCellNet/) ([Tabula Muris](#tabula-muris), Microwell-Seq, Baron pancreas, Xin pancreas, Segerstolpe pancreas, Murano pancreas, Zheng PBMC, Darmanis brain, Zeisel brain, Tasic cortex) processed in the [SingleCellNet](#singlecellnet) study.

### Human

- [KPMP virtual spatial transcriptomics atlas](https://huggingface.co/datasets/ratschlab/KPMP_virtual_spatial_transcriptomics_atlas) - [DeepSpot-M](#deepspot-m) predicted transcriptome-wide spatial transcriptomics for 1,534 H&E whole-slide images of kidney biopsies from 476 KPMP participants. 19,338 genes in each of ~5.46M spots, linked clinical and histopathological annotations. Gated, CC BY-NC-SA 4.0. <details>
    <summary>Paper</summary>
    Nonchev, Kalin, Yunsu Jang, Stellor Nlandu Khodo, Viktor H. Koelzer, Gunnar Rätsch, and Matthias B. Moor. “Virtual Spatial Transcriptomics Links Kidney Histopathology to Disease-Associated Molecular Programs.” Preprint, medRxiv, November 19, 2026. https://doi.org/10.64898/2026.11.17.26368273.
</details>

- [KPMP Xenium virtual spatial transcriptomics](https://huggingface.co/datasets/ratschlab/KPMP_Xenium_virtual_spatial_transcriptomics) - [DeepSpot-M](#deepspot-m) predicted transcriptome-wide spatial transcriptomics for 49 H&E sections of KPMP 10x Xenium kidney biopsies. 19,338 genes in each of ~1.64M cells, includes the measured Xenium panel. Gated, CC BY-NC-SA 4.0. <details>
    <summary>Paper</summary>
    Nonchev, Kalin, Yunsu Jang, Stellor Nlandu Khodo, Viktor H. Koelzer, Gunnar Rätsch, and Matthias B. Moor. “Virtual Spatial Transcriptomics Links Kidney Histopathology to Disease-Associated Molecular Programs.” Preprint, medRxiv, November 19, 2026. https://doi.org/10.64898/2026.11.17.26368273.
</details>

- <a name="cellnexus">[cellNexus](https://cellnexus.org/)</a> - scRNA-seq harmonized Human Cell Atlas data and access [R](https://github.com/MangiolaLaboratory/cellNexus)/[Python](https://github.com/MangiolaLaboratory/cellNexusPy) API (anndata, SingleCellExperiment, [Seurat](#seurat), or pseudobulk matrices). [Continuous integration](https://github.com/MangiolaLaboratory/HPCell) with [CELLxGENE](#cellxgene-discover). Data description, QC, unified annotation with sex, ethnicity, cell types. <details>
    <summary>Paper</summary>
    Shen, Mengyuan, Yingnan Gao, Ning Liu, et al. “cellNexus: Quality Control, Annotation, Aggregation and Analytical Layers for the Human Cell Atlas Data.” Preprint, bioRxiv, April 17, 2026. https://doi.org/10.64898/2026.04.14.718336.
</details>

- <a name="tahoe-100m">[Tahoe-100M](https://arcinstitute.org/tools/virtualcellatlas)</a> - scRNA-seq data from over 100M cells (The Mosaic platform, the Parse GigaLab kit, Ultima Genomics for sequencing). 60K conditions and 1200 drug treatments across 50 tumor models. Genetic demultiplexing to reduce batch effect, [scVI](#scvi) processing, [E-distance](https://pmc.ncbi.nlm.nih.gov/articles/PMC9380471/) to evaluate the magnitude of the treatment effect. Primary goal - build AI models of human cells to predict how diseased cells interact with potential drug molecules. Gene set (differential) expression scores with [Vision](http://www.github.com/YosefLab/VISION). [News 1](https://www.parsebiosciences.com/news/vevo-therapeutics-partners-with-the-parse-biosciences-gigalab-to-generate-100m-cell-atlas-for-ai-powered-drug-discovery/), [News 2](https://arcinstitute.org/news/news/arc-vevo), [GitHub](https://github.com/ArcInstitute/arc-virtual-cell-atlas/). <details>
    <summary>Paper</summary>
    Zhang, Jesse, Airol A. Ubas, Richard de Borja, et al. “Tahoe-100M: A Giga-Scale Single-Cell Perturbation Atlas for Context-Dependent Gene Function and Cellular Modeling.” Preprint, bioRxiv, February 24, 2025. https://doi.org/10.1101/2025.02.20.639398.
</details>

- <a name="single-cell-atlas">[Single Cell Atlas (SCA)](https://www.singlecellatlas.org/)</a> - data from five single-cell omics (scRNA-seq, scATAC-seq, scImmune, CyTOF, flow cytometry, [GitHub code for processing](https://github.com/eudoraleer/sca)), spatial transcriptomics, and two bulk omics across 125 healthy adult and fetal tissues. Selected multi-omics datasets. Strict QC. [Download](https://www.singlecellatlas.org/download) processed data. <details>
    <summary>Paper</summary>
    Pan, Lu, Paolo Parini, Roman Tremmel, Joseph Loscalzo, Volker M. Lauschke, Bradley A. Maron, Paola Paci, et al. “Single Cell Atlas: A Single-Cell Multi-Omics Human Cell Encyclopedia.” Genome Biology 25, no. 1 (April 19, 2024): 104. https://doi.org/10.1186/s13059-024-03246-2.
</details>

- <a name="curatedatlasqueryr">[CuratedAtlasQueryR](https://stemangiola.github.io/CuratedAtlasQueryR/)</a> - human immune system single-cell atlas (29M cells) across different organs (45 anatomical sites), age, sex, and ethnicity. Detailed analysis of age-, sex-, and ethnicity changes (Tregs are particularly affected), figures. [sccomp](https://github.com/MangiolaLaboratory/sccomp/tree/multilevel) - R package for compositional analysis of single-cell data. <details>
    <summary>Paper</summary>
    Mangiola, S., M. Milton, N. Ranathunga, et al. “A Multi-Organ Map of the Human Immune System Across Age, Sex and Ethnicity.” Preprint, bioRxiv, June 8, 2023. https://doi.org/10.1101/2023.06.08.542671.
</details>

- <a name="hlca">[HLCA](https://beta.fastgenomics.org/p/hlca)</a> - Human Lung Cell Atlas. 46 datasets, over 2.2 million cells from 44 individuals. Integrated with best performing scANVI. [scRNAseq_pipelines](https://github.com/LungCellAtlas/scRNAseq_pipelines) - the HLCA pipeline for processing of sequencing data to count matrices. [HLCA_reproducibility](https://github.com/LungCellAtlas/HLCA_reproducibility) - code used for the HLCA project. [mapping_data_to_the_HLCA](https://github.com/LungCellAtlas/mapping_data_to_the_HLCA) - code for users to map new data to the HLCA core. [HLCA reference model, embedding and extended models](https://zenodo.org/record/6337966#.Yid5Vi9Q28U). [Data](https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293). <details>
    <summary>Paper</summary>
    Sikkema, Lisa, Ciro Ramírez-Suástegui, Daniel C. Strobl, et al. “An Integrated Cell Atlas of the Lung in Health and Disease.” Nature Medicine 29, no. 6 (2023): 1563–77. https://doi.org/10.1038/s41591-023-02327-2.
</details>

- **Multi-tissue human single-cell atlas**, 209,126 snRNA-seq profiles, 8 tissue types, annotated with 43 broad and 74 fine categories. Lipid-associated (LAM) macrophages. Raw sequence data are available at [AnVIL](https://anvil.terra.bio/#workspaces/anvil-datastorage/AnVIL_GTEx_V9_hg38); dbGaP accession phs000424. Gene expression matrices are available from the [GTEx Portal](https://www.gtexportal.org) and the [Single Cell Portal](https://singlecell.broadinstitute.org/single_cell/study/SCP1479). The Jupyter notebooks are available at [Zenodo](https://zenodo.org/records/5775379). <details>
    <summary>Paper</summary>
    Eraslan, Gökcen, Eugene Drokhlyansky, Shankara Anand, Evgenij Fiskin, Ayshwarya Subramanian, Michal Slyper, Jiali Wang, et al. “Single-Nucleus Cross-Tissue Molecular Reference Maps toward Understanding Disease Gene Function.” Science 376, no. 6594 (May 13, 2022): eabl4290. https://doi.org/10.1126/science.abl4290.
</details>

- <a name="tabula-sapiens">[Tabula Sapiens](https://tabula-sapiens.sf.czbiohub.org/)</a> - human scRNA-seq reference database. 500,000 cells from 24 organs of 15 normal human subjects. Visualization and exploratory analysis of all and organ-specific datasets. [scVI](#scvi) low-dimensional representation, [UMAP](#umap) visualization, [cellxgene](#cellxgene) for cell annotation, [SICILIAN](#sicilian) to identify splice junctions. [GitHub](https://github.com/czbiohub/tabula-sapiens), Raw data on [Registry of Open Data on AWS](https://registry.opendata.aws/tabula-sapiens/). Processed data on [FigShare](https://figshare.com/articles/dataset/Tabula_Sapiens_release_1_0/14267219) and [GEO GSE149590](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149590). <details>
    <summary>Paper</summary>
    The Tabula Sapiens Consortium. “The Tabula Sapiens: A Multiple-Organ, Single-Cell Transcriptomic Atlas of Humans.” Science 376, no. 6594 (2022): eabl4896. https://doi.org/10.1126/science.abl4896.
</details>

- Integrative scRNA-seq (SmartSeq2) and scATAC-seq analysis of human developmental hematopoiesis. Over 8,000 immunophenotypic blood cells from matched fetal liver and bone marrow (17-22 post-conception weeks). Differentiation trajectory, three oligopotent progenitor populations downstream of HSCs/MPPs. Gene regulatory networks ([SCENIC](#scenic)), TF motif accessibility (chromVAR), Seurat-based integration of the two modalities. HSCs/MPPs show extensive epigenetic, but not transcriptional, priming before lineage commitment. Refined sorting strategy (~90% HSC/MPP enrichment). [Code and analyzed data](https://gitlab.com/cvejic-group/integrative-scrna-scatac-humanfoetal#data), raw data E-MTAB-9067 (scRNA-seq), E-MTAB-9068 (scATAC-seq). <details>
    <summary>Paper</summary>
    Ranzoni, Anna Maria, Andrea Tangherloni, Ivan Berest, et al. “Integrative Single-Cell RNA-Seq and ATAC-Seq Analysis of Human Developmental Hematopoiesis.” Cell Stem Cell 28, no. 3 (2021): 472-487.e7. https://doi.org/10.1016/j.stem.2020.11.015.
</details>

- Normal lung scRNA-seq data, human and mouse. 58 cell populations, 41 known and 14 unknown. Unknown cell types are replicated in humans, absent in mice. 10X Genomics V2, CellRanger, [Seurat](#seurat). [Counts/UMI tables on Synapse](https://www.synapse.org/#!Synapse:syn21041850/wiki/600865), [online browser](https://hlca.ds.czbiohub.org/), [code and data GitHub repo](https://github.com/krasnowlab/HLCA). [Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2922-4/MediaObjects/41586_2020_2922_MOESM3_ESM.xlsx) - canonical gene markers of 45 lung cell types, [Supplementary Table 4](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2922-4/MediaObjects/41586_2020_2922_MOESM6_ESM.xlsx) - markers of all cell populations, for each cluster. <details>
    <summary>Paper</summary>
    Travaglini, Kyle J., Ahmad N. Nabhan, Lolita Penland, et al. “A Molecular Cell Atlas of the Human Lung from Single-Cell RNA Sequencing.” Nature 587, no. 7835 (2020): 619–25. https://doi.org/10.1038/s41586-020-2922-4.
</details>

- [Nine PBMC datasets](https://genome.med.nyu.edu/results/external/iCellR/data/) provided by the Broad institute to test batch effect, data in text and .rda formats. <details>
    <summary>Paper</summary>
    Khodadadi-Jamayran, Alireza, Joseph Pucella, Hua Zhou, et al. “iCellR: Combined Coverage Correction and Principal Component Alignment for Batch Alignment in Single-Cell Sequencing Analysis.” Preprint, bioRxiv, April 1, 2020. https://doi.org/10.1101/2020.03.31.019109.
</details>

- <a name="developmental-heart-atlas">[Developmental heart atlas](https://hdca-sweden.scilifelab.se/a-study-on-human-heart-development/)</a> - spatiotemporal gene expression and cell atlas of the human embryonic heart at 4.5-5, 6.5, and 9 post-conception weeks. Combines spatial transcriptomics (3,115 spots), scRNA-seq (10x Genomics, 3,717 cells, 15 clusters), and in situ sequencing (69-gene panel, probabilistic cell mapping with pciSeq). Spatial expression patterns are established early and maintained; differences between anatomical regions are larger than between time points. Identifies Myoz2-enriched cardiomyocytes. 2D and 3D web viewer. [GitHub](https://github.com/MickanAsp/Developmental_heart). Raw data: EGAS00001003996. <details>
    <summary>Paper</summary>
    Asp, Michaela, Stefania Giacomello, Ludvig Larsson, et al. “A Spatiotemporal Organ-Wide Gene Expression and Cell Atlas of the Developing Human Heart.” Cell 179, no. 7 (2019): 1647-1660.e19. https://doi.org/10.1016/j.cell.2019.11.025.
</details>

- Pediatric Cell Atlas concept paper, to be part of the Human Cell Atlas. Description of pilot organ systems, analysis strategy. [Call for participation](https://www.humancellatlas.org/pca/), [Data](https://toppcell.cchmc.org/). <details>
    <summary>Paper</summary>
    Taylor, Deanne M., Bruce J. Aronow, Kai Tan, et al. “The Pediatric Cell Atlas: Defining the Growth Phase of Human Development at Single-Cell Resolution.” Developmental Cell 49, no. 1 (2019): 10–29. https://doi.org/10.1016/j.devcel.2019.03.001.
</details>

- [14,039 human PBMCs](https://www.nature.com/articles/nbt.4096#supplementary-information) from eight patients split into two groups: one stimulated with interferon-beta (IFN-β) and a culture-matched control. Eight clusters. [Data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583). <details>
    <summary>Paper</summary>
    Kang, Hyun Min, Meena Subramaniam, Sasha Targ, et al. “Multiplexed Droplet Single-Cell RNA-Sequencing Using Natural Genetic Variation.” Nature Biotechnology 36, no. 1 (2018): 89–94. https://doi.org/10.1038/nbt.4042.
</details>

- scRNA-seq of human embryos and embryonic stem cells. 124 cells at different stages of development. Clustering, PCA. Expression of novel genes and de novo assembly of other transcripts, including lncRNAs. [Data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36552). <details>
    <summary>Paper</summary>
    Yan, Liying, Mingyu Yang, Hongshan Guo, et al. “Single-Cell RNA-Seq Profiling of Human Preimplantation Embryos and Embryonic Stem Cells.” Nature Structural & Molecular Biology 20, no. 9 (2013): 1131–39. https://doi.org/10.1038/nsmb.2660.
</details>

- [Human Cell Atlas Preview Datasets](https://preview.data.humancellatlas.org/). Massive amount of data. [HCAData](https://github.com/federicomarini/HCAData) - an R package to access this data is being developed. [Galaxy interface to HCA data analysis](https://humancellatlas.usegalaxy.eu/)

- [Single Cell Immune Profiling Datasets](https://support.10xgenomics.com/single-cell-vdj/datasets). \~150,000 CD8+ T cells from 4 human donors across a highly multiplexed panel of 44 distinct, specific peptide–MHC (pMHC) multimers.

#### Cancer

- scRNA-seq of >25K normal human breast epithelial cells from seven individuals. Three cell populations, one basal and two luminal (secretory L1 and hormone-responsive L2). Within luminal L1, three cell states (milk production, secretory, epithelial keratin expression), but the combined analysis reports L1_1 and L1_2 signatures. Fluidigm, 10X Genomics, [Seurat](#seurat), [Monocle](#monocle) analyses. [GitHub](https://github.com/kessenbrocklab/Nguyen_Pervolarakis_Nat_Comm_2018), [GEO GSE113197](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113197). [Supplementary Data 2](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-018-04334-1/MediaObjects/41467_2018_4334_MOESM5_ESM.xlsx) - myoepithelial gene signature to stratify basal cells into either "Basal" or "Myoepithelial" grouping; scRNA-seq derived "Basal", "Basal_myoepithelial", "L1_1", "L1_2", "L_2", "Unclassified" signatures; Metabric-derived LumA and LumB signatures. <details>
    <summary>Paper</summary>
    Nguyen, Quy H., Nicholas Pervolarakis, Kerrigan Blake, et al. “Profiling Human Breast Epithelial Cells Using Single Cell RNA Sequencing Identifies Cell Diversity.” Nature Communications 9, no. 1 (2018): 2028. https://doi.org/10.1038/s41467-018-04334-1.
</details>

- Spatial (Slide-seq, MERFISH, ExSEQ, CODEX) and cellular (scRNA-seq, snRNA-seq) multi-omics of 67 tumor biopsies. Malignant cells grouped by patient, non-malignant - by cell type. Raw Data on [HTAN](https://humantumoratlas.org/publications/hta1_2024_nature-medicine_johanna-klughammer), controlled access. Processed data on [SingleCell portal](https://singlecell.broadinstitute.org/single_cell/study/SCP2702/htapp-mbc) and [CELLxGENE](https://cellxgene.cziscience.com/collections/a96133de-e951-4e2d-ace6-59db8b3bfb1d). [GitHub](https://github.com/klarman-cell-observatory/HTAPP-Pipelines/tree/master/HTAPP_MBC). <details>
    <summary>Paper</summary>
    Klughammer, Johanna, Daniel L. Abravanel, Åsa Segerstolpe, et al. “A Multi-Modal Single-Cell and Spatial Expression Map of Metastatic Breast Cancer Biopsies across Clinicopathological Features.” Nature Medicine 30, no. 11 (2024): 3236–49. https://doi.org/10.1038/s41591-024-03215-z.
</details>

- [10x Xenium Human Breast Tumors Explorer](https://www.10xgenomics.com/products/xenium-in-situ/human-breast-dataset-explorer) - interactive zoomable explorer of Xenium In Situ spatial plots. Single-cell spatial transcriptomics of the breast cancer tumor microenvironment, FFPE tissue. FFPE-compatible single cell gene expression workflow (Chromium Fixed RNA Profiling; scFFPE-seq), spatial transcriptomics (Visium CytAssist), and automated microscopy-based in situ technology using a 313-plex gene panel (Xenium In Situ). Xenium description, can be scaled to 1000 gene panel, area up to 2.8cm^2, non-destructive, allows for post-Xenium immunofluorescence and H&E analysis, more sensitive than scFFPE. 17 different cell types, Xenium resolved them with single cell resolution. Integrative analysis across technologies identified three tumor subtypes (low- and high-grade ductal carcinoma in situ, invasive carcinoma). Standalone [Xenium explorer](https://www.10xgenomics.com/support/software/xenium-explorer/downloads), [tutorials](https://www.10xgenomics.com/support/software/xenium-explorer/tutorials). [Downloadable datasets](https://www.10xgenomics.com/products/xenium-in-situ/preview-dataset-human-breast). <details>
    <summary>Paper</summary>
    Janesick, Amanda, Robert Shelansky, Andrew D. Gottscho, et al. “High Resolution Mapping of the Tumor Microenvironment Using Integrated Single-Cell, Spatial and in Situ Analysis.” Nature Communications 14, no. 1 (2023): 8353. https://doi.org/10.1038/s41467-023-43458-x.
</details>

- <a name="3ca">[3CA Curated Cancer Cell Atlas](https://www.weizmann.ac.il/sites/3CA/)</a> - Collected, annotated and analyzed cancer scRNA-seq datasets. Expression matrix, cell/gene names, copy number alterations, [UMAP](#umap) coordinates. [Tweet](https://twitter.com/TiroshLab/status/1473366146665623557?s=20&t=9axW_HQgFoZLXejUwjo7lg) <details>
    <summary>Paper</summary>
    Gavish, Avishai, Michael Tyler, Alissa C. Greenwald, et al. “Hallmarks of Transcriptional Intratumour Heterogeneity Across a Thousand Tumours.” Nature 618, no. 7965 (2023): 598–606. https://doi.org/10.1038/s41586-023-06130-4.
</details>

- Short-term TGFBR inhibition (mimicking decrease in TGFB pathway activity after pregnancy, p27+ progenitors) of prepubertal ACI inbred and Sprague Dawley outbred rats prevents estrogen- and carcinogen-induced breast cancer by likely increasing and depleting the pool of epithelial subpopulation of secretory basal cells (SBCs) with progenitor features. Bulk, scRNA-seq (10X Genomics, CellRanger, [Seurat](#seurat), monocle3, liana, more methods), SBC signature (336 genes, [Supplementary Data 7](https://www.nature.com/articles/s41467-022-35043-5#Sec27)), reanalysis of [GSE106273](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106273) and [GSE161529](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161529). [GitHub](https://github.com/csimona/tumor-prevention-rat-scRNAseq), scRNA-seq data at [GSE184095](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184095), R data object at [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.7293642.svg)](https://doi.org/10.5281/zenodo.7293642). Great [Tweetorial](https://twitter.com/simocristea/status/1600578512578035733?s=20&t=CgDFM9JAFhVjliIps8QucQ) by [Simona Cristea](https://twitter.com/simocristea). <details>
    <summary>Paper</summary>
    Alečković, Maša, Simona Cristea, Carlos R. Gil Del Alcazar, Pengze Yan, Lina Ding, Ethan D. Krop, Nicholas W. Harper, et al. “Breast Cancer Prevention by Short-Term Inhibition of TGFβ Signaling.” Nature Communications 13, no. 1 (December 7, 2022): 7558. https://doi.org/10.1038/s41467-022-35043-5.
</details>

- [ScBrAtlas](#scbratlas) scRNA-seq data (R data objects and code) of normal and tumorigenic (ER+, HER2+, and TNBC) human breast tissue. Approx. 430K cells from 69 tissue specimens from 55 patients. 10X genomics, CellRanger, hg38, [Seurat](#seurat) processing (custom settings), R objects. Differential expression/abundance/copy number variation analysis, KEGG enrichment analysis (limma::kegga), gene signature of luminal progenitor, mature luminal and stromal cell populations. Raw data at [GSE161529](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161529). [FigShare](https://figshare.com/s/c584dda937d346cc9a80), [GitHub](https://github.com/yunshun/HumanBreast10X). <details>
    <summary>Paper</summary>
    Chen, Yunshun, Bhupinder Pal, Geoffrey J. Lindeman, Jane E. Visvader, and Gordon K. Smyth. “R Code and Downstream Analysis Objects for the scRNA-Seq Atlas of Normal and Tumorigenic Human Breast Tissue.” Scientific Data 9, no. 1 (December 2022): 96. https://doi.org/10.1038/s41597-022-01236-2.
</details>

- Multi-omics single-cell analysis of breast cancer. >130K scRNA-seq across 11 ER+, 5 HER2+ and 10 TNBC primary breast tumors. Immunophenotyping by CITE-seq. 10X Visium Spatial transcriptomics. SCSubtype signatures - subtype classification (Basal, Her2E, LumA, LumB), Supplementary Table 4. Recurrent gene modules (GMs) driving neoplastic cell heterogeneity. Supplementary Table 5 - gene lists for 7 GMs. DScore (BIRC5, CCNB1, CDC20, NUF2, CEP55, NDC80, MKI67, PTTG1, RRM2, TYMS and UBE2C) and proliferation score. The cytotoxic gene list containing effector cytotoxic proteins (GZMA, GZMB, GZMH, GZMK, GZMM, GNLY, PRF1 and FASLG) and cytotoxic T cell activation markers (IFNG, TNF, IL2R and IL2). Bioinformatics methods: [inferCNV](#infercnv), Stereoscope, CIBERSORTx, [Monocle 2](#monocle-2), CITE-seq-Count, DWLS. Code for all tools on [GitHub](https://github.com/Swarbricklab-code/BrCa_cell_atlas). [Supplementary Tables](https://www.nature.com/articles/s41588-021-00911-1#Sec39), [Processed data](https://singlecell.broadinstitute.org/single_cell/study/SCP1039/a-single-cell-and-spatially-resolved-atlas-of-human-breast-cancers), [GEO GSE176078](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176078), [Spatially resolved transcriptomics data](https://zenodo.org/record/4739739). <details>
    <summary>Paper</summary>
    Wu, Sunny Z., Ghamdan Al-Eryani, Daniel Lee Roden, et al. “A Single-Cell and Spatially Resolved Atlas of Human Breast Cancers.” Nature Genetics 53, no. 9 (2021): 1334–47. https://doi.org/10.1038/s41588-021-00911-1.
</details>

- <a name="sctime-portal">[scTIME Portal](http://sctime.sklehabc.com/unicellular/home)</a> - a database and an exploration/analysis portal for single cell transcriptomes of tumor immune microenvironment. Cell clusters, expression of selected genes, data/image download. Links to other portals/databases. <details>
    <summary>Paper</summary>
    Hong, Fang, Qianqian Meng, Weiyu Zhang, et al. “Single-Cell Analysis of the Pan-Cancer Immune Microenvironment and scTIME Portal.” Cancer Immunology Research 9, no. 8 (2021): 939–51. https://doi.org/10.1158/2326-6066.cir-20-1026.
</details>

- [Interactive mammary cell gene expression atlas](https://cells.ucsc.edu/?ds=mouse-mammary-epithelium-integrated) - Integrated 50K mouse and 24K human mammary epithelial cell atlases, scRNA-seq. Consensus lineage trajectory - embryonic stem cells differentiate into three epithelial lineages (Basal, luminal hormone-sensing L-Hor, luminal alveolar L-Alv). Integration of four public and one new datasets. Harmony, [LIGER](#liger), [scALIGN](#scalign) for integration. [STREAM](#stream) for lineage tracing. ssGSVA for gene set enrichment. [Supplementary Data](https://www.nature.com/articles/s42003-021-02201-2#Sec35): Supplementary Data 4 - mouse gene signatures of MaSC (mammary stem cells), Basal, LA-Pro (Luminal Alveolar progenitors), L-Alv, LH-Pro (Luminal Hormone-sensing), L-Hor. Supplementary Data 10 - mouse/human-specific and common stem/basal/Alv/Hor lineage genes. <details>
    <summary>Paper</summary>
    Saeki, Kohei, Gregory Chang, Noriko Kanaya, et al. “Mammary Cell Gene Expression Atlas Links Epithelial Cell Remodeling Events to Breast Carcinogenesis.” Communications Biology 4, no. 1 (2021): 660. https://doi.org/10.1038/s42003-021-02201-2.
</details>

- <a name="scbratlas">ScBrAtlas</a> scRNA-seq catalog of breast cancer. >340,000 cells, normal breast, preneoplastic tissue, the major breast cancer subtypes, and pairs of tumors and involved lymph nodes. 34 treatment-naive primary tumors. Transition from preneoplastic to tumor involves immune microenvironment shift. ER+ tumors are different. 10X Genomics, hg38 alignment with CellRanger, integration with [Seurat](#seurat), classification by cell cycle markers, PAM50, immune cell-specific and other signatures. edgeR::read10X to read files, TMM normalization, limma-voom and TREAT for differential analysis. [InferCNV](https://github.com/broadinstitute/inferCNV) to infer CNVs from scRNA-seq data. [GEO GSE161529](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161529) - scRNA-seq data in MatrixMarket format (edgeR::read10X), 69 samples. [GEO GSE161892](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161892) - Bulk RNA-seq (luminal progenitors (LP), mature luminal (M), basal, stromal populations). [FigShare](https://figshare.com/s/c584dda937d346cc9a80) - R code and downstream analysis objects. <details>
    <summary>Paper</summary>
    Pal, Bhupinder, Yunshun Chen, François Vaillant, et al. “A Single-Cell RNA Expression Atlas of Normal, Preneoplastic and Tumorigenic States in the Human Breast.” The EMBO Journal 40, no. 11 (2021): e107333. https://doi.org/10.15252/embj.2020107333.
</details>

- [scRNA-seq of healthy breast, GEO GSE164898](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164898). Five freshly collected samples, 18K cells, 20K genes. 13 epithelial cell clusters. Breast cancers may originate from 3 luminal mature and 1 progenitor subclusters. TBX3 and PDK4 subclassify ER+ breast cancers in at least four subtypes. [Table S2](https://www.cell.com/cell-reports-medicine/fulltext/S2666-3791(21)00035-5#supplementaryMaterial) - cluster-specific gene expression. [Matrices in HDF5 format](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164898). <details>
    <summary>Paper</summary>
    Bhat-Nakshatri, Poornima, Hongyu Gao, Liu Sheng, et al. “A Single-Cell Atlas of the Healthy Breast Tissues Reveals Clinically Relevant Clusters of Breast Epithelial Cells.” Cell Reports Medicine 2, no. 3 (2021): 100219. https://doi.org/10.1016/j.xcrm.2021.100219.
</details>

- [Pan-cancer portal](http://blueprint.lambrechtslab.org/) of genomic blueprint of stromal cell heterogeneity using scRNA-seq (from lung, colorectal, ovary, and breast cancer and normal tissues). 68 stromal cell populations, 46 are shared and 22 are unique. Clustering and characterization of each cluster - marker genes, functional enrichment, transcription factors ([SCENIC](#scenic)), trajectory reconstruction ([Monocle](#monocle)). [Table S5](https://www.nature.com/articles/s41422-020-0355-0#Sec26) - markers of cells present in stroma. A web portal for exploring gene expression in each cell subtype, comparison of conditions, raw data is not available. Visualization using [SCope](#scope). <details>
    <summary>Paper</summary>
    Qian, Junbin, Siel Olbrecht, Bram Boeckx, et al. “A Pan-Cancer Blueprint of the Heterogeneous Tumor Microenvironment Revealed by Single-Cell Profiling.” Cell Research 30, no. 9 (2020): 745–62. https://doi.org/10.1038/s41422-020-0355-0.
</details>

- Review of tumor functional heterogeneity studied with scRNA-seq. Evolution of scRNA-seq protocols. Transcriptional diversity of tumor cells (molecular subtypes, cancer stem cells, treatment-resistant populations), tumor microenvironment (cancer-associated fibroblasts, infiltrating immune cells), circulating tumor cells, with references to studies. Limitations: tissue dissociation, need for viable fresh cells, serial sampling; cell fixation and single-nucleus sequencing as alternatives. <details>
    <summary>Paper</summary>
    González-Silva, Laura, Laura Quevedo, and Ignacio Varela. “Tumor Functional Heterogeneity Unraveled by scRNA-Seq Technologies.” Trends in Cancer 6, no. 1 (2020): 13–19. https://doi.org/10.1016/j.trecan.2019.11.010.
</details>

- scRNA-seq of breast cancer, four women, human mammary epithelial cells. Marker-free algorithm ([LandSCENT](https://github.com/ChenWeiyan/LandSCENT)) that identifies stem-like bipotent state, characterized by YBX1 and ENO1, two modulators of breast cancer risk. [Source data 6B](https://www.nature.com/articles/s42003-019-0554-8#Sec22) - 12- and 72 gene signature of bipotent state, basal-like. [GEO GSE113197](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113197) - scRNA-seq data, annotated. <details>
    <summary>Paper</summary>
    Chen, Weiyan, Samuel J. Morabito, Kai Kessenbrock, Tariq Enver, Kerstin B. Meyer, and Andrew E. Teschendorff. “Single-Cell Landscape in Mammary Epithelium Reveals Bipotent-Like Cells Associated with Breast Cancer Risk and Outcome.” Communications Biology 2, no. 1 (2019): 306. https://doi.org/10.1038/s42003-019-0554-8.
</details>

- scRNA-seq of immune cells in BRCA - continuous activation of T cells, no macrophage polarization. inDrop and 10X platforms. 47,016 CD45+ cells from 8 primary breast carcinomas. 83 clusters, tested by cross-validation. [GEO GSE114727](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114727), [GEO GSE114725](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114725), [GEO GSE114724](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114724). <details>
    <summary>Paper</summary>
    Azizi, Elham, Ambrose J. Carr, George Plitas, et al. “Single-Cell Map of Diverse Immune Phenotypes in the Breast Tumor Microenvironment.” Cell 174, no. 5 (2018): 1293-1308.e36. https://doi.org/10.1016/j.cell.2018.05.060.
</details>

- Drug screening in TNBC xenografts. scRNA-seq to identify a subpopulation sensitive to EGFR inhibitor. [Monocle](#monocle) to reconstruct pseudotime. Methods for exome sequencing, 10X single-cell preparation and analysis. <details>
    <summary>Paper</summary>
    Savage, Paul, Alexis Blanchet-Cohen, Timothée Revil, et al. “A Targetable EGFR-Dependent Tumor-Initiating Program in Breast Cancer.” Cell Reports 21, no. 5 (2017): 1140–49. https://doi.org/10.1016/j.celrep.2017.10.015.
</details>

- <a name="tumor-immune-cell-atlas">[Tumor Immune Cell Atlas](https://github.com/Single-Cell-Genomics-Group-CNAG-CRG/Tumor-Immune-Cell-Atlas)</a> - pan-cancer scRNA-seq atlas of tumor-infiltrating immune cells (>500,000 cells collected, 317,111 immune cells, 217 patients, 13 cancer types), integrated by canonical correlation analysis into 25 cell types/states. Patient stratification into six clusters by immune cell composition (random forest classifier). Reference for annotating external human and mouse scRNA-seq data. SPOTlight (NMF-based deconvolution) maps atlas cell types onto spatial transcriptomics tumor sections. [Count matrix](https://zenodo.org/record/4036020). <details>
    <summary>Paper</summary>
    Nieto, Paula, Marc Elosua-Bayes, Juan L. Trincado, et al. “A Single-Cell Tumor Immune Atlas for Precision Oncology.” Genome Research 31, no. 10 (2021): 1913–26. https://doi.org/10.1101/gr.273300.120.
</details>

### Mouse

- [scRNA-seq of aging](https://mca.research.calicolabs.com/). >50,000 cells from kidney, lung, and spleen in young (7 months) and aged (22-23 months) mice. Transcriptional variation using difference from the median. Cell-cell heterogeneity using the Euclidean distance from centroids. Aging trajectories derived from NMF embedding. Cell type identification by neural network trained on [Tabula Muris](#tabula-muris). ln(CPM + 1) UMIs used for all analyses. Visualization, downloadable data, code, pre-trained network. <details>
    <summary>Paper</summary>
    Kimmel, Jacob C., Lolita Penland, Nimrod D. Rubinstein, David G. Hendrickson, David R. Kelley, and Adam Z. Rosenthal. “Murine Single-Cell RNA-Seq Reveals Cell-Identity- and Tissue-Specific Trajectories of Aging.” Genome Research 29, no. 12 (2019): 2088–103. https://doi.org/10.1101/gr.253880.119.
</details>

- scRNA-seq and scATAC-seq of normal mammary epithelial cells (MECs, mouse). 4 main clusters, their characteristics. Trajectory analysis, regulatory modules and TFs. [Seurat](#seurat)/Signac, [Monocle](#monocle), Cicero, cisTopic, ChromVar, Homer. Processed data: [GSE157890](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157890). <details>
    <summary>Paper</summary>
    Pervolarakis, Nicholas, Quy H. Nguyen, Justice Williams, Yanwen Gong, Guadalupe Gutierrez, Peng Sun, Darisha Jhutty, et al. “Integrated Single-Cell Transcriptomics and Chromatin Accessibility Analysis Reveals Regulators of Mammary Epithelial Cell Identity.” Cell Reports 33, no. 3 (October 2020): 108273. https://doi.org/10.1016/j.celrep.2020.108273.
</details>

- [Mouse spinal cord development scRNA-seq](https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-7320/). Temporal (embryonic day 9.5-13.5) and spatial (cervical and thoracic regions of the neural tube) profiling. 10X genomics protocol, Cell Ranger processing, filtering, combinatorial testing for differential expression, pseudotime reconstruction using [Monocle2](#monocle-2). UMI matrix (21465 cells), https://www.ebi.ac.uk/arrayexpress/experiments/E-MTAB-7320/, [code](https://github.com/juliendelile/MouseSpinalCordAtlas), [Table S1](http://www.biologists.com/DEV_Movies/DEV173807/TableS1.csv) - binarized matrix of gene markers for each neuronal subtype. <details>
    <summary>Paper</summary>
    Delile, Julien, Teresa Rayon, Manuela Melchionda, Amelia Edwards, James Briscoe, and Andreas Sagner. “Single Cell Transcriptomics Reveals Spatial and Temporal Dynamics of Gene Expression in the Developing Mouse Spinal Cord.” Development 146, no. 12 (2019): dev173807. https://doi.org/10.1242/dev.173807.
</details>

- [scRNA-seq of mouse gastrulation and early embryogenesis](https://github.com/MarioniLab/MouseGastrulationData).  116,312 cells, nine time points from 6.5 to 8.5 days post-fertilization. Methods, scran-based analysis, [tutorial](https://marionilab.cruk.cam.ac.uk/MouseGastrulation2018/), [download script](https://github.com/MarioniLab/EmbryoTimecourse2018), [Bioconductor data package](https://github.com/MarioniLab/MouseGastrulationData). <details>
    <summary>Paper</summary>
    Pijuan-Sala, Blanca, Jonathan A. Griffiths, Carolina Guibentif, et al. “A Single-Cell Molecular Map of Mouse Gastrulation and Early Organogenesis.” Nature 566, no. 7745 (2019): 490–95. https://doi.org/10.1038/s41586-019-0933-9.
</details>

- <a name="tabula-muris">[Tabula Muris](http://tabula-muris.ds.czbiohub.org/)</a> - Mouse scRNA-seq of 100,605 cells from 20 organs and tissues. http://tabula-muris.ds.czbiohub.org/, [GitHub with gene matrix download](https://github.com/czbiohub/tabula-muris). [Raw data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109774). [Processed](https://figshare.com/articles/Single-cell_RNA-seq_data_from_Smart-seq2_sequencing_of_FACS_sorted_cells_v2_/5829687/1). <details>
    <summary>Paper</summary>
    The Tabula Muris Consortium. “Single-Cell Transcriptomics of 20 Mouse Organs Creates a Tabula Muris.” Nature 562, no. 7727 (2018): 367–72. https://doi.org/10.1038/s41586-018-0590-4.
</details>

- scRNA-seq of mouse testes (2,500 cells from two 8-week-old C57Bl/6J mice, 10X, CellRanger 2.0). [GitHub](https://github.com/slukassen/SCS_testis/) with analysis scripts. Raw data at [GSE104556](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104556), processed data at [FigShare](http://dx.doi.org/10.6084/m9.figshare.c.4119713). <details>
    <summary>Paper</summary>
    Lukassen, Soeren, Elisabeth Bosch, Arif B. Ekici, and Andreas Winterpacht. “Single-Cell RNA Sequencing of Adult Mouse Testes.” Scientific Data 5 (September 11, 2018): 180192. https://doi.org/10.1038/sdata.2018.192.
</details>

- [scRNA-seq (10X Genomics) of murine cerebellum](https://cellseek.stjude.org/cerebellum/). 39245 cells (after filtering) from 12 time points, 48 distinct clusters. [Cell Seek](https://cellseek.stjude.org/cerebellum/) for online exploration. [Data](https://www.ebi.ac.uk/ena/data/view/PRJEB23051) - Approx. 83,000 cells (BAM files per time point). No annotations. <details>
    <summary>Paper</summary>
    Carter, Robert A., Laure Bihannic, Celeste Rosencrance, et al. “A Single-Cell Transcriptional Atlas of the Developing Murine Cerebellum.” Current Biology 28, no. 18 (2018): 2910-2920.e2. https://doi.org/10.1016/j.cub.2018.07.062.
</details>

- [Single-cell ATAC-seq](http://atlas.gs.washington.edu/mouse-atac/), approx. 100,000 single cells from 13 adult mouse tissues. Two sequence platforms, good concordance. Filtered data assigned into 85 clusters. Genes associated with the corresponding ATAC sites (Cicero for identification). Differential accessibility. Motif enrichment (Basset CNN). GWAS results enrichment. All data and metadata are available for download as text or rds format. <details>
    <summary>Paper</summary>
    Cusanovich, Darren A., Andrew J. Hill, Delasa Aghamirzaie, et al. “A Single-Cell Atlas of In Vivo Mammalian Chromatin Accessibility.” Cell 174, no. 5 (2018): 1309-1324.e18. https://doi.org/10.1016/j.cell.2018.06.052.
</details>

- <a name="starmap">[STARmap](https://www.starmapresources.com/data/)</a> - in situ gene expression datasets of the mouse visual cortex (890 cells, 1,020 genes). <details>
    <summary>Paper</summary>
    Wang, Xiao, William E. Allen, Matthew A. Wright, et al. “Three-Dimensional Intact-Tissue Sequencing of Single-Cell Transcriptional States.” Science 361, no. 6400 (2018): eaat5691. https://doi.org/10.1126/science.aat5691.
</details>

- <a name="mouse-cell-atlas">[Mouse Cell Atlas](http://bis.zju.edu.cn/MCA/)</a> <details>
    <summary>Paper</summary>
    Han, Xiaoping, Renying Wang, Yincong Zhou, et al. “Mapping the Mouse Cell Atlas by Microwell-Seq.” Cell 172, no. 5 (2018): 1091-1107.e17. https://doi.org/10.1016/j.cell.2018.02.001.
</details>

- [Mouse pancreas scRNA-seq, 12,000 cells](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84133). Deconvolution of bulk RNA-seq data using cell signatures derived from clusters of scRNA-seq cells, [GitHub](https://github.com/shenorrLab/bseqsc). <details>
    <summary>Paper</summary>
    Baron, Maayan, Adrian Veres, Samuel L. Wolock, et al. “A Single-Cell Transcriptomic Map of the Human and Mouse Pancreas Reveals Inter- and Intra-Cell Population Structure.” Cell Systems 3, no. 4 (2016): 346-360.e4. https://doi.org/10.1016/j.cels.2016.08.011.
</details>

- [The full-length SMART-Seq2 protocol with deep sequencing (6,558 genes/cell) to profile 765 multipotent mouse hematopoietic progenitors](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81682). <details>
    <summary>Paper</summary>
    Nestorowa, Sonia, Fiona K. Hamey, Blanca Pijuan Sala, et al. “A Single-Cell Resolution Map of Mouse Hematopoietic Stem and Progenitor Cell Differentiation.” Blood 128, no. 8 (2016): e20–e31. https://doi.org/10.1182/blood-2016-05-716480.
</details>

- 3′ MARS (massively parallel RNA single-cell)-Seq protocol with shallow sequencing (1,453 genes/cell) to examine heterogeneity across bone marrow resident myeloid progenitors, 2,686 cells. [Batch-corrected UMI count matrix: 19 clusters](http://compgenomics.weizmann.ac.il/tanay/?page_id=649). [Seurat](#seurat) (PMID: 29608179) clusters, [Supplementary Data 2](https://www.nature.com/articles/nbt.4096#supplementary-information). [GEO GSE72857](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72857).
    - [Amit_2015/Supplementary_dataset_1.txt] - Cell metadata for IFNB response analysis. [Source](https://media.nature.com/original/nature-assets/nbt/journal/v36/n5/extref/nbt.4096-S3.txt)
    - [Amit_2015/Supplementary_dataset_2.txt] - Cell metadata for murine hematopoiesis analysis. [Source](https://media.nature.com/original/nature-assets/nbt/journal/v36/n5/extref/nbt.4096-S4.txt)
    - [Amit_2015] - Cell metadata for cross-species pancreatic islet analysis. [Source](https://media.nature.com/original/nature-assets/nbt/journal/v36/n5/extref/nbt.4096-S5.txt)
    - [Amit_2015/generate_clustering.tar.gz] - all the data and scripts required for reproducing the MARS-seq results. 913Gb. [Source](http://www.wisdom.weizmann.ac.il/~arkiny/Paul2015/generate_clustering.tar.gz)

    <details>
    <summary>Paper</summary>
    Paul, Franziska, Ya’ara Arkin, Amir Giladi, et al. “Transcriptional Heterogeneity and Lineage Commitment in Myeloid Progenitors.” Cell 163, no. 7 (2015): 1663–77. https://doi.org/10.1016/j.cell.2015.11.013.
    </details>

- scRNA-seq of mouse T cells (naive and TH2) and embryonic stem cells, expression values before and after cell cycle correction with [scLVM](https://github.com/PMBio/scLVM).
    - [data/scLVM/nbt.3102-S7.xlsx] - Uncorrected and cell-cycle corrected expression values (81 cells x 7073 genes) for T-cell data. Includes cluster assignment to naive T cells vs. TH2 cells (GATA3 high marker). [Source](https://media.nature.com/original/nature-assets/nbt/journal/v33/n2/extref/nbt.3102-S7.xlsx)
    - [data/scLVM/nbt.3102-S8.xlsx] - Corrected and uncorrected expression values for the newly generated mouse ESC data. 182 samples x 9571 genes. [Source](https://media.nature.com/original/nature-assets/nbt/journal/v33/n2/extref/nbt.3102-S8.xlsx)

    <details>
    <summary>Paper</summary>
    Buettner, Florian, Kedar N. Natarajan, F. Paolo Casale, et al. “Computational Analysis of Cell-to-Cell Heterogeneity in Single-Cell RNA-Sequencing Data Reveals Hidden Subpopulations of Cells.” Nature Biotechnology 33, no. 2 (2015): 155–60. https://doi.org/10.1038/nbt.3102.
    </details>

- Allele-specific expression in single cells of mouse preimplantation embryos (CAST/EiJ x C57BL/6J F1, 269 cells, oocyte to blastocyst, Smart-seq/Smart-seq2). Strain-specific SNPs to assign reads to parental alleles, split-cell experiments to model technical RNA losses. Abundant (12-24%) random, dynamic monoallelic expression of autosomal genes, independent transcription of the two alleles, also seen in mature liver cells and fibroblasts. De novo paternal X chromosome inactivation. Data: GSE45719. <details>
    <summary>Paper</summary>
    Deng, Qiaolin, Daniel Ramsköld, Björn Reinius, and Rickard Sandberg. “Single-Cell RNA-Seq Reveals Dynamic, Random Monoallelic Gene Expression in Mammalian Cells.” Science 343, no. 6167 (2014): 193–96. https://doi.org/10.1126/science.1245316.
</details>

- [10X Genomics, The 1 million neuron data set from E18 mice](https://support.10xgenomics.com/single-cell-gene-expression/datasets). R packages for its analyses: 
    - [TENxGenomics](https://github.com/mtmorgan/TENxGenomics) - https://github.com/mtmorgan/TENxGenomics
    - [TENxBrainAnalysis](https://github.com/Bioconductor/TENxBrainAnalysis) - https://github.com/Bioconductor/TENxBrainAnalysis

### Brain

- <a name="hnoca">[HNOCA](https://github.com/theislab/neural_organoid_atlas)</a> - human neural organoid cell atlas, scRNA-seq, over 1.7M cells. Three-step integration pipeline. <details>
    <summary>Paper</summary>
    He, Zhisong, Leander Dony, Jonas Simon Fleck, et al. “An Integrated Transcriptomic Cell Atlas of Human Neural Organoids.” Nature 635, no. 8039 (2024): 690–98. https://doi.org/10.1038/s41586-024-08172-8.
</details>

- scRNA-seq of mouse cerebellar cortex, cell types. Over 780K single nuclei from 16 cortex lobules. [LIGER](#liger) for data integration and clustering. [Seurat](#seurat) processing. Gene expression changes are continuous across cell types. Data are available through [NeMO](https://portal.nemoarchive.org/) and [Single-cell portal](https://singlecell.broadinstitute.org/single_cell/study/SCP795/a-transcriptomic-atlas-of-the-mouse-cerebellum). Scripts on [GitHub](https://github.com/MacoskoLab/cerebellum-atlas-analysis). <details>
    <summary>Paper</summary>
    Kozareva, Velina, Caroline Martin, Tomas Osorno, et al. “A Transcriptomic Atlas of Mouse Cerebellar Cortex Comprehensively Defines Cell Types.” Nature 598, no. 7879 (2021): 214–19. https://doi.org/10.1038/s41586-021-03220-z.
</details>

- [Spatial transcriptomics of the human dorsolateral prefrontal cortex](http://research.libd.org/spatialLIBD/) (12 samples from 3 DLPFC regions). 10X Genomics Visium platform. Layers with distinct expression signatures. Integrated with other scRNA-seq data, neuropsychiatric disorder gene sets. All data are public and accessible via a [Shiny app](http://research.libd.org/spatialLIBD/) and through an [spatialLIBD R package](https://github.com/LieberInstitute/spatialLIBD). [Other code](https://github.com/LieberInstitute/HumanPilot). [Tweet](https://twitter.com/fellgernon/status/1233661576433061888?s=20). <details>
    <summary>Paper</summary>
    Maynard, Kristen R., Leonardo Collado-Torres, Lukas M. Weber, et al. “Transcriptome-Scale Spatial Gene Expression in the Human Dorsolateral Prefrontal Cortex.” Nature Neuroscience 24, no. 3 (2021): 425–36. https://doi.org/10.1038/s41593-020-00787-0.
</details>

- [Spatially resolved brain scRNA-seq isoform atlas](https://isoformatlas.com/). ScISOrSeq (single-cell isoform sequencing), long-read sequencing (ONT, PacBio), Visium. Hippocampus and prefrontal cortex. [GEO GSE158450](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE158450) - scRNA-seq data. [GitHub](https://github.com/noush-joglekar/scisorseqr). <details>
    <summary>Paper</summary>
    Joglekar, Anoushka, Andrey Prjibelski, Ahmed Mahfouz, et al. “A Spatially Resolved Brain Region- and Cell Type-Specific Isoform Atlas of the Postnatal Mouse Brain.” Nature Communications 12, no. 1 (2021): 463. https://doi.org/10.1038/s41467-020-20343-5.
</details>

- [scRNA-seq and scATAC-seq integration, human forebrain development timecourse](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132403). Analysis, reporting, data. <details>
    <summary>Paper</summary>
    Trevino, Alexandro E., Nasa Sinnott-Armstrong, Jimena Andersen, et al. “Chromatin Accessibility Dynamics in a Model of Human Forebrain Development.” Science 367, no. 6476 (2020): eaay1645. https://doi.org/10.1126/science.aay1645.
</details>

- scRNA-seq of aging mouse brain (>50K single cells, 2-3 month and 21-23 month old mice). 37K cells after filtering, clustered into 25 cell types. Age-related genes, (bidirectional) signatures, pathways and ligand-receptor interactions. [Supplementary material](https://www.nature.com/articles/s41593-019-0491-3#Sec32)
    - [Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM3_ESM.xlsx) - List of abbreviations for all cell types and subtypes.
    - [Supplementary Table 2](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM4_ESM.xlsx) - Transcriptional profile (TPMs) of each cell type and subtype by age.
    - [Supplementary Table 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM5_ESM.xlsx) - List of most discriminating genes per cell type.
    - [Supplementary Table 4](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM6_ESM.xlsx) - List of most discriminating genes per neuronal subtype.
    - [Supplementary Table 5](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM7_ESM.xlsx) - Cell counts of each cell type and subtype by age and animal.
    - [Supplementary Table 6](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM8_ESM.xlsx) - Differential gene expression data between young and old cell types.
    - [Supplementary Table 7](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM9_ESM.xlsx) - Differential gene expression data between young and old neuronal subtypes.
    - [Supplementary Table 8](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM10_ESM.xlsx) - Matrix of aging-related genes across cell types and neuronal subtypes.
    - [Supplementary Table 9](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM11_ESM.xlsx) - List of aging-related pathways and processes by cell type and neuronal subtype.
    - [Supplementary Table 10](https://static-content.springer.com/esm/art%3A10.1038%2Fs41593-019-0491-3/MediaObjects/41593_2019_491_MOESM12_ESM.xlsx) - Matrix of aging-related pathways and processes across cell types and neuronal subtypes.

    <details>
    <summary>Paper</summary>
    Ximerakis, Methodios, Scott L. Lipnick, Brendan T. Innes, et al. “Single-Cell Transcriptomic Profiling of the Aging Mouse Brain.” Nature Neuroscience 22, no. 10 (2019): 1696–708. https://doi.org/10.1038/s41593-019-0491-3.
    </details>

- [scRNA-seq of the middle temporal gyrus of human cerebral cortex](http://celltypes.brain-map.org/rnaseq). Similarity with mouse cortex scRNA-seq, and differences (proportions, laminar distribution, gene expression, morphology). NeuN-labeled sorting to select for neuronal nuclei. SMART-Seq v4 library preparation. Downstream analysis includes PCA, clustering using Jaccard, Louvain community detection. 75 cell types. Gene expression matrix, clusters, more. [Interactive exploration (download)](https://viewer.cytosplore.org/). <details>
    <summary>Paper</summary>
    Hodge, Rebecca D., Trygve E. Bakken, Jeremy A. Miller, et al. “Conserved Cell Types with Divergent Features in Human Versus Mouse Cortex.” Nature 573, no. 7772 (2019): 61–68. https://doi.org/10.1038/s41586-019-1506-7.
</details>

- snRNA-seq of Alzheimer's disease. 24 disease and 24 healthy individuals. 80,660 cells, 75,060 after filtering. ROSMAP study. [News press release](https://news.mit.edu/2019/gene-map-alzheimers-brain-0501), [snRNA-seq data](https://www.radc.rush.edu/docs/omics.htm), analysis results in [Supplementary Material](https://www.nature.com/articles/s41586-019-1195-2#Sec33)
    - [Supplementary Table 2](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1195-2/MediaObjects/41586_2019_1195_MOESM4_ESM.xlsx) - cell type-specific differentially expressed genes
    - [Supplementary Table 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1195-2/MediaObjects/41586_2019_1195_MOESM5_ESM.xlsx) - clinical annotations
    - [Supplementary Table 6](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-019-1195-2/MediaObjects/41586_2019_1195_MOESM8_ESM.xlsx) - Cell-type sub-population signature genes

    <details>
    <summary>Paper</summary>
    Mathys, Hansruedi, Jose Davila-Velderrain, Zhuyu Peng, et al. “Single-Cell Transcriptomic Analysis of Alzheimer’s Disease.” Nature 570, no. 7761 (2019): 332–37. https://doi.org/10.1038/s41586-019-1195-2.
    </details>

- <a name="brain-immune-atlas">[Brain immune atlas scRNA-seq resource](http://www.brainimmuneatlas.org/)</a>. Border-associated macrophages from discrete mouse brain compartments, tissue-specific transcriptional signatures. [GitHub](https://github.com/saeyslab/brainimmuneatlas/). <details>
    <summary>Paper</summary>
    Van Hove, Hannah, Liesbet Martens, Isabelle Scheyltjens, et al. “A Single-Cell Atlas of Mouse Brain Macrophages Reveals Unique Transcriptional Identities Shaped by Ontogeny and Tissue Environment.” Nature Neuroscience 22, no. 6 (2019): 1021–35. https://doi.org/10.1038/s41593-019-0393-4.
</details>

- [Drop-seq scRNA-seq data of 690,000 cells from 9 regions of adult mouse brain](http://dropviz.org/). Independent Component Analysis (ICA). ICs grouped into 565 transcriptionally distinct clusters (323 neuronal) corresponding to biological signals using network-based clustering. [DropViz](http://dropviz.org/) visualization, data download in CSV, RData, with annotations. <details>
    <summary>Paper</summary>
    Saunders, Arpiar, Evan Z. Macosko, Alec Wysoker, et al. “Molecular Diversity and Specializations Among the Cells of the Adult Mouse Brain.” Cell 174, no. 4 (2018): 1015-1030.e16. https://doi.org/10.1016/j.cell.2018.07.028.
</details>

- <a name="mouse-brain-atlas">[Mouse Brain Atlas](http://mousebrain.org)</a> - scRNA-seq (10x Chromium) census of the adolescent mouse nervous system. 19 regions of the central and peripheral nervous system, 509,876 cells, 265 clusters represented by 160,796 high-quality transcriptomes. Hierarchical data-driven taxonomy of cell types, spatial mapping (Allen Mouse Brain Atlas, RNAscope). Neurons are most diverse, grouped by developmental anatomical units, neurotransmitters, neuropeptides. Seven regionally restricted astrocyte types. Companion wiki with per-cell type reports, Loom files. Analysis pipeline [cytograph](https://github.com/linnarsson-lab/cytograph), [code](https://github.com/linnarsson-lab/adolescent-mouse). Raw data: [SRP135960](https://www.ncbi.nlm.nih.gov/sra/SRP135960). <details>
    <summary>Paper</summary>
    Zeisel, Amit, Hannah Hochgerner, Peter Lönnerberg, et al. “Molecular Architecture of the Mouse Nervous System.” Cell 174, no. 4 (2018): 999-1014.e22. https://doi.org/10.1016/j.cell.2018.06.021.
</details>

- Cell-type specificity of schizophrenia SNPs judged by enrichment in expressed genes. scRNA-seq custom data collection. Difference between schizophrenia and neurological disorders.
    - [data/Brain_cell_type_gene_expression.xlsx](https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-018-0129-5/MediaObjects/41588_2018_129_MOESM3_ESM.xlsx) - Supplementary Table 4 - Specificity values for Karolinska scRNA-seq superset. Specificity represents the proportion of the total expression of a gene found in one cell type as compared to that in all cell types (i.e., the mean expression in one cell type divided by the mean expression in all cell types). Gene X cell type matrix. Level 1 (core cell types) and level 2 (extended collection of cell types) data.

    <details>
    <summary>Paper</summary>
    Skene, Nathan G., Julien Bryois, Trygve E. Bakken, et al. “Genetic Identification of Brain Cell Types Underlying Schizophrenia.” Nature Genetics 50, no. 6 (2018): 825–33. https://doi.org/10.1038/s41588-018-0129-5.
    </details>

- Single-nucleus droplet-based sequencing (snDrop-seq) and single-cell transposome hypersensitive site sequencing (scTHS-seq) of >60K cells from various parts of human adult brain. Resolving subpopulations, integrating the datasets, predicting one modality from another using the GBM classifier, integration with GWAS signal. Detailed methods, Data processing using Pagoda2, [Seurat](#seurat), [LIGER](#liger), [Monocle](#monocle), [Code](https://github.com/JEFworks/Supplementary-Code), [Data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97942), [Supplementary Table 3](https://www.nature.com/articles/nbt.4038#Sec35) - neuronal subpopulation-specific gene lists. <details>
    <summary>Paper</summary>
    Lake, Blue B., Song Chen, Brandon C. Sos, et al. “Integrative Single-Cell Analysis of Transcriptional and Epigenetic States in the Human Adult Brain.” Nature Biotechnology 36, no. 1 (2018): 70–80. https://doi.org/10.1038/nbt.4038.
</details>

- Single-cell RNA-seq of human neuronal cell types. Dimensionality reduction, clustering, WGCNA, defining cell type-specific signatures, comparison with other signatures (Zeng, Miller). [Supplementary material](http://science.sciencemag.org/content/suppl/2017/12/06/358.6368.1318.DC1). [Wired story](https://www.wired.com/story/neuroscientists-just-launched-an-atlas-of-the-developing-human-brain/). [Controlled access data on dbGAP](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000989.v3.p1), [summarized matrix with annotations](https://cells.ucsc.edu/?ds=cortex-dev)
    - [data/Brain/Nowakowski_2017_Tables_S1-S11.xlsx] - Table S5 has brain region-specific gene signatures. [Source](http://science.sciencemag.org/highwire/filestream/703290/field_highwire_adjunct_files/1/aap8809_Nowakowski_SM-Tables-S1-S11.xlsx)

    <details>
    <summary>Paper</summary>
    Nowakowski, Tomasz J., Aparna Bhaduri, Alex A. Pollen, et al. “Spatiotemporal Gene Expression Trajectories Reveal Developmental Hierarchies of the Human Cortex.” Science 358, no. 6368 (2017): 1318–23. https://doi.org/10.1126/science.aap8809.
    </details>

- Single-cell methylation of human and mouse neuronal cells. Marker genes with cell type-specific methylation profiles - [Table S3](http://science.sciencemag.org/content/suppl/2017/08/09/357.6351.600.DC1). <details>
    <summary>Paper</summary>
    Luo, Chongyuan, Christopher L. Keown, Laurie Kurihara, et al. “Single-Cell Methylomes Identify Neuronal Subtypes and Regulatory Elements in Mammalian Cortex.” Science 357, no. 6351 (2017): 600–604. https://doi.org/10.1126/science.aan3351.
</details>

- scRNA-seq of human and mouse embryonic midbrain during development. Comparison of cell types and their temporal patterns. [BackSPIN clustering algorithm](https://github.com/linnarsson-lab/BackSPIN). [Raw and processed data (approx. 2000 cells per organism)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76381). [Code to reproduce the results](https://github.com/linnarsson-lab/ipynb-lamanno2016). <details>
    <summary>Paper</summary>
    La Manno, Gioele, Daniel Gyllborg, Simone Codeluppi, et al. “Molecular Diversity of Midbrain Development in Mouse, Human, and Stem Cells.” Cell 167, no. 2 (2016): 566-580.e19. https://doi.org/10.1016/j.cell.2016.09.027.
</details>

- Single cell brain transcriptomics, human. Fluidigm C1 platform. Healthy cortex cells (466 cells) containing: Astrocytes, oligodendrocytes, oligodendrocyte precursor cells (OPCs), neurons, microglia, and vascular cells. Single cells clustered into 10 clusters, their top 20 gene signatures are in Supplementary Table S3. [Raw data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67835).
    - [data/Brain/TableS3.txt] - top 20 cell type-specific genes
    - [data/Brain/TableS3_matrix.txt] - genes vs. cell types with 0/1 indicator variables.

    <details>
    <summary>Paper</summary>
    Darmanis, Spyros, Steven A. Sloan, Ye Zhang, et al. “A Survey of Human Brain Transcriptome Diversity at the Single Cell Level.” Proceedings of the National Academy of Sciences 112, no. 23 (2015): 7285–90. https://doi.org/10.1073/pnas.1507125112.
    </details>

- 3,005 single cells from the hippocampus and cerebral cortex of mice. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60361), [Web](http://linnarssonlab.org/cortex/), and more on this site.
    - [data/Brain/Zeisel_2015_TableS1.xlsx] - Table S1 - gene signatures for Ependymal, Oligodendrocyte, Microglia, CA1 Pyramidal, Interneuron, Endothelial, S1 Pyramidal, Astrocyte, Mural cells. [Source](http://science.sciencemag.org/highwire/filestream/628248/field_highwire_adjunct_files/1/aaa1934_TableS1.xlsx)
    - [data/Brain/expression_mRNA_17-Aug-2014.txt] - 19,972 genes x 3005 cells. Additional rows with class annotations to interneurons, pyramidal SS, pyramidal CA1, oligodendrocytes, microglia, endothelial-mural, astrocytes_ependymal, further subdivided into 47 subclasses. [Source](https://storage.googleapis.com/linnarsson-lab-www-blobs/blobs/cortex/expression_mRNA_17-Aug-2014.txt)

    <details>
    <summary>Paper</summary>
    Zeisel, Amit, Ana B. Muñoz-Manchado, Simone Codeluppi, et al. “Cell Types in the Mouse Cortex and Hippocampus Revealed by Single-Cell RNA-Seq.” Science 347, no. 6226 (2015): 1138–42. https://doi.org/10.1126/science.aaa1934.
    </details>

## Links

- [Single Cell Genomics Day](https://satijalab.org/scgd21/) - virtual practical workshops by Satija lab, 2021 edition, links to videos and material from previous years. [Single Cell Genomics Day 2020 - Overview](https://youtu.be/b9bqKulMLp8) - video, 38 min

- [Seurat object presentation](https://osf.io/49q2u/) by Ming Tang, [Tweet](https://twitter.com/tangming2005/status/1224726014170787842?s=20)

- <a name="loompy">[Loompy](http://loompy.org/)</a> - file format for large omics datasets. [Linnarsson lab](http://loom.linnarssonlab.org/) website includes scRNA-seq datasets in `.loom` format. Example R script to read the data in, [loom.R](tools/loom.R)

- <a name="louper">[loupeR](https://github.com/10XGenomics/loupeR)</a> - an R package to convert [Seurat](#seurat) objects to 10x Genomics Loupe files.

- <a name="eds">[EDS](https://github.com/COMBINE-lab/EDS)</a> - A simple, intuitive and Efficient single cell binary Data Storage format. Converter between different formats.

- [Figure depicting the breadth of multimodal scRNA-seq technologies](https://github.com/arnavm/multimodal-scRNA-seq)

- [Clustered Dot Plots in the ggverse](https://davemcg.github.io/post/lets-plot-scrna-dotplots/), by David McGaughey, [Tweet](https://twitter.com/David_McGaughey/status/1242088829655400448?s=20). Similar plot by Ming Tang, [clustered dotplot for single-cell RNAseq](https://divingintogeneticsandgenomics.rbind.io/post/clustered-dotplot-for-single-cell-rnaseq/), [Tweet](https://twitter.com/tangming2005/status/1369778269835395077?s=20)

### Papers

- [scATACdb](https://docs.google.com/spreadsheets/d/1IJhYMysjt-gyFeG1P7BL0NbKkOl1QPKqljz7s6SLZ6U/edit#gid=1161067356) - list of scATAC-seq studies, Google Sheet by Caleb Lareau

- [Journal club on single-cell multimodal data technology and analysis](https://github.com/waldronlab/data-science-seminar/wiki/Single-cell-multimodal-data) - Data science seminar led by Levi Waldron
