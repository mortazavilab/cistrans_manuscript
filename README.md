# Analysis for "Hybrid crosses reveal a cell-type-specific landscape of mouse regulatory variation"

## Overview
This repository contains code and notebooks for the analysis and figure generation for the manuscript on regulatory variation across mouse hybrid crosses.

## Figures
Notebooks for generating figures from the paper. Each notebook produces one or more main or supplemental figures through analysis and visualization of the underlying data.

## annotation_notebooks
Notebooks for cell type annotations of single-cell RNA-seq data. These notebooks document the annotation process for each tissue.

## processing_scripts
Scripts and pipelines for data processing, including:
- **allele_specific_expression_kb/**: Nextflow pipeline for allele-specific expression analysis
- **ASE_h5ad_filtering/**: Scripts for filtering and processing ASE data in AnnData format
- **parse_pipeline_from_igvf_uniformly_processed/**: Snakemake pipeline for parsing IGVF uniformly processed data
- **xgener_processing_scripts/**: Scripts for XgeneR tissue-level analysis
