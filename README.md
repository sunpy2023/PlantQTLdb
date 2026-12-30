# <picture><source media="(prefers-color-scheme: dark)" srcset="assets/plantqtldb-header-dark.svg"><img src="assets/plantqtldb-header-light.svg" alt="PlantQTLdb" width="240"></picture>

[PlantQTLdb](https://plantqtldb.cn/) connects genetic variants to plant traits through molecular QTLs, trait associations and evidence from the literature. This repository contains the analysis workflows and the prompt used to extract gene relationships from published studies.

## Repository contents

| Directory | Contents |
| --- | --- |
| [01_genotype](01_genotype/) | Variant calling from whole-genome and RNA sequencing data, genotype merging and quality control |
| [02_rna_seq](02_rna_seq/) | RNA-seq preprocessing and gene expression quantification |
| [03_alternative_splicing](03_alternative_splicing/) | Splice graph construction, percent spliced in (PSI) quantification and event classification |
| [04_alternative_polyadenylation](04_alternative_polyadenylation/) | Distal poly(A) site usage (PDUI) and phenotype matrix preparation |
| [05_molqtl_mapping](05_molqtl_mapping/) | Phenotype and covariate preparation for eQTL, sQTL and apaQTL mapping |
| [06_gwas](06_gwas/) | Genome-wide association analysis and visualization |
| [07_integrative_analysis](07_integrative_analysis/) | EWAS, TWAS, SMR and colocalization analyses |
| [08_functional_annotation](08_functional_annotation/) | Variant annotation with SnpEff |
| [09_literature_extraction](09_literature_extraction/) | [Prompt](09_literature_extraction/literature_relation_extraction_prompt.md) for extracting gene relationships in their species context |
| [script](script/) | Python and R scripts used by the workflows |

On Linux or an HPC cluster, install the tools listed in the workflow, replace the example paths and sample IDs, and run the scripts from the **repository root**.
