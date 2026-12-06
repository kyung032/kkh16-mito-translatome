# KKH16 mitochondrial translatome

Analysis scripts for reanalysis of publicly available RNA-seq and ribosome profiling datasets from human cells under stress.

## Scripts

- `01_build_gene_models.py`: build gene models from genome annotation.
- `04_run_per_contrast_nbglm_deseq2.R`: fit per-contrast gene-level models with DESeq2.
- `05_run_chrM_joint_model_deseq2.R`: fit mitochondrial feature-level models with DESeq2.
- `09c_final_make_natmeta_off3_tables.py`: prepare P-site offset assignment tables.
- `09d_assign_natmeta_psites.py`: assign mitochondrial P-sites.
- `11_nuclear_mitocarta.py` and `11d_nuclear_mitocarta.py`: summarize nuclear MitoCarta gene results.
- `11g_mitocarta_pathways.py`: analyze selected MitoCarta pathways.
- `13_figure2.py` and `13_figure2_code/`: analyze mitochondrial coding-sequence P-site distributions.
- `14c_summarize_oxphos.py`: summarize OXPHOS gene effects by genome and complex.

## Running the scripts

The R scripts require DESeq2. Python analysis scripts use packages including pandas, NumPy and Matplotlib. Input files, paths, and arguments are specified in each script. Some scripts expect the original project directory layout; input paths must be adapted before running. These scripts are an initial selection and do not yet represent a verified end-to-end pipeline.
