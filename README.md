# MixMaSTR

SNP-anchored STR mixture deconvolution for ONT long-read forensic panels.

## Pipeline
classify -> flank_snps -> join -> patterns -> phasing -> qc -> deconvolve

## Environment
    conda env create -f environment.yml
    conda activate biotools

## Run
    python -m mixmastr.run <mixture>
