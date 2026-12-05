# Antigenic constraints on the Chikungunya virus envelope proteins
Study led by Xiaohui Ju in the [Bloom lab](https://jbloomlab.org/) that uses pseudovirus deep mutational scanning to characterize how mutations to the CHIKV envelope proteins affect neutralization by monoclonal antibodies and sera.

See [https://dms-vep.org/CHIKV-181-25-E-DMS-mAbs-sera](https://dms-vep.org/CHIKV-181-25-E-DMS-mAbs-sera) for the interactive HTML results of this pipeline.

Note that this study uses the same library as a prior recent study by [Ju et al (2025)](https://doi.org/10.1101/2025.08.25.672233) that generates the pseudovirus library and measures how mutations affect cell entry and Mxra8 binding.
The cell entry and Mxra8 binding from that prior study are copied here, and then this repository performs new analyses of how mutations affect antibody and serum neutralization.

## Organization of this repo

### `dms-vep-pipeline-3` submodule

Most of the analysis is done by the [dms-vep-pipeline-3](https://github.com/dms-vep/dms-vep-pipeline-3), which was added as a [git submodule](https://git-scm.com/book/en/v2/Git-Tools-Submodules) to this pipeline via:

    git submodule add https://github.com/dms-vep/dms-vep-pipeline-3

This added the file [.gitmodules](.gitmodules) and the submodule [dms-vep-pipeline-3](https://github.com/dms-vep/dms-vep-pipeline-3), which was then committed to the repo.
Note that if you want a specific commit or tag of [dms-vep-pipeline-3](https://github.com/dms-vep/dms-vep-pipeline-3) or to update to a new commit, follow the [steps here](https://stackoverflow.com/a/10916398), basically:

    cd dms-vep-pipeline-3
    git checkout <commit>

and then `cd ../` back to the top-level directory, and add and commit the updated `dms-vep-pipeline-3` submodule.
You can also make changes to the [dms-vep-pipeline-3](https://github.com/dms-vep/dms-vep-pipeline-3) that you commit back to that repo.

### Code and configuration
The [snakemake](https://snakemake.readthedocs.io/) pipeline itself is run by `dms-vep-pipeline-3/Snakefile` which reads its configuration from [config.yaml](config.yaml).
The [conda](https://docs.conda.io/) environment used by the pipeline is that specified in the `environment.yml` file in [dms-vep-pipeline-3](https://github.com/dms-vep/dms-vep-pipeline-3).

### Custom analyses run as part of pipeline
In addition to the core functionality of [dms-vep-pipeline-3](https://github.com/dms-vep/dms-vep-pipeline-3), some additional custom analyses are run by the pipeline.
The rules for these analyses are in [custom_rules.smk](custom_rules.smk).

#### Getting cell entry and Mxra8 binding data from prior study
The measurements of how mutations affect cell entry and Mxra8 binding from our prior study are copied to [results/entry_binding_from_prior_study](results/entry_binding_from_prior_study) to help annotate the new measurements of how mutations affect neutralization reported here.

### Data
Input data utilized by the pipeline are located in [./data/](data).

### Results and documentation
The results of running the pipeline are placed in [./results/](results).
Due to space, only some results are tracked. For those that are not, see the [.gitignore](.gitignore) document.

The pipeline builds HTML documentation for the pipeline in `./results/docs` and `./results/published_docs`.
To visualize these docs via GitHub Pages, run:

    dms-vep-pipeline-3/publish_docs_gh-pages.sh

This pushes the docs to the *gh-pages* branch, which can be viewed on GitHub Pages at [https://dms-vep.org/CHIKV-181-25-E-DMS-mAbs-sera](https://dms-vep.org/CHIKV-181-25-E-DMS-mAbs-sera).

### Non-pipeline analyses
All other non-pipeline analyses are contained in [./manual_analysis/](manual_analysis). The notebooks in this directory are not part of the main pipeline but have been used to generate files used as input for the pipeline.

### Nextstrain tree
The pipeline in [./nextstrain](nextstrain) can be run separately from within that directory and generates the Auspice JSON in [./auspice](auspice) that visualizes the deep mutational scanning data on a Nextstrain phylogenetic tree.

## Running the pipeline
To run the pipeline, build the conda environment `dms-vep-pipeline-3` in the `environment.yml` file of [dms-vep-pipeline-3](https://github.com/dms-vep/dms-vep-pipeline-3), activate it, and run [snakemake](https://snakemake.readthedocs.io/), such as:

    conda activate dms-vep-pipeline-3
    snakemake -j 32 --software-deployment-method conda -s dms-vep-pipeline-3/Snakefile

To run on the Hutch cluster via [slurm](https://slurm.schedmd.com/), you can run the file [run_Hutch_cluster.bash](run_Hutch_cluster.bash):

    sbatch run_Hutch_cluster.bash
