# Comparing BUSCO and OrthoFinder for ortholog selection

This repository contains scripts and research notes for comparing BUSCO single-copy families with OrthoFinder orthogroups in metazoan phylogenomics.

## Start here

- [Complete pipeline](complete_pipelines.md): data collection, family comparisons, paralog identification, and filtering steps.
- [BUSCO and OrthoFinder output example](busco_of_dir_output.png)
- [BUSCO completeness chart](busco_pie_chart.png)
- [Taxon completeness figure](final_combined_plot_reversed_fixed2.png)

## Scripts

The root contains Python scripts for comparison, formatting, and filtering. The `scripts/` directory contains the working versions of the comparison and paralog-processing scripts, plus the shell helper for grouping orthogroups.

The pipeline notes describe a specific research dataset and software setup. Check paths, input file names, and tool versions before reusing commands.
