# workflow

The pipeline that runs the analysis steps in the right order:

- `Snakefile` (Snakemake, lesson 09): preprocessing and PCA shared by all
  tasks, then one group of rules per task. Settings come from
  `config/config.yaml`.

Launch it through Pixi: `pixi run run-snakemake` (downloads the data first),
or `pixi run snakemake --cores 4`.
