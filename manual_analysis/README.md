# manual_analysis

Analyzed by Xiaohui Ju. Notebooks in this folder are custom analyses.

Most notebooks here are not part of the main pipeline and are run manually.
The exception is `paper_figures/plot_neutralization_curves.ipynb`, which is run by the `neutralization_curves` rule in [custom_rules.smk](../custom_rules.smk) using `experimental_data/antibodies_sera_pseudovirus_neutralizations.csv` as input.

## Organization

The contents of `manual_analysis/` are organized as follows:

```bash
├── chimera_structures # <---- for chimera visualization of antibody escape sites on structure
│   ├── prep_mAbs_escape_data_for_chimera.ipynb # <---- prepares escape data for Chimera
│   └── results # <---- per-antibody *_sum_escape.csv and *_sum_escape.defattr files
├── experimental_data # <---- neutralization data measured by hand (input to neutralization_curves rule)
├── paper_figures # <---- notebooks and SVGs for paper figures
│   ├── escape_logo_lineplots.ipynb # <---- escape logo plots with line plots
│   ├── escape_logo_lineplots.svg
│   ├── escape_lineplots_sera.ipynb # <---- escape line plots for sera
│   ├── escape_lineplots_sera.svg
│   ├── escape_vs_natural_frequency.ipynb # <---- escape versus natural variation frequency
│   ├── escape_vs_natural_frequency.svg
│   ├── escape_vs_natural_frequency_with_zero.svg
│   └── plot_neutralization_curves.ipynb # <---- fits and plots neutralization curves (outputs go to results/neutralization_curves/)
├── README.md
```

## Inputs and outputs

All paths below are relative to the repository root. Run the main pipeline first, since every notebook here depends on its results.

| Notebook | Inputs | Outputs |
| --- | --- | --- |
| `chimera_structures/prep_mAbs_escape_data_for_chimera.ipynb` | `results/annotated_summary_csvs/phenotypes_per_antibody_escape_annotated.csv` | `chimera_structures/results/*_sum_escape.csv` and `*_sum_escape.defattr` |
| `paper_figures/escape_logo_lineplots.ipynb` | `results/summaries/all_antibodies_and_sera.csv`, `data/escape_logos_config.yml` | `paper_figures/escape_logo_lineplots.svg` |
| `paper_figures/escape_lineplots_sera.ipynb` | `results/summaries/all_antibodies_and_sera.csv`, `data/site_numbering_map.csv` | `paper_figures/escape_lineplots_sera.svg` |
| `paper_figures/escape_vs_natural_frequency.ipynb` | `results/summaries/all_antibodies_and_sera.csv`, `data/site_numbering_map.csv`, `nextstrain/results/alignments/protein.fa` | `paper_figures/escape_vs_natural_frequency.svg`, `paper_figures/escape_vs_natural_frequency_with_zero.svg` |
| `paper_figures/plot_neutralization_curves.ipynb` | `manual_analysis/experimental_data/antibodies_sera_pseudovirus_neutralizations.csv` | `results/neutralization_curves/neutralization_curves.svg`, `results/neutralization_curves/fit_params.csv` |

`escape_vs_natural_frequency.ipynb` also requires the nextstrain workflow to have been run, because it reads the protein alignment `nextstrain/results/alignments/protein.fa`.
