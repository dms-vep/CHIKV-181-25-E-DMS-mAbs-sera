# CHIKV 181/25 envelope protein Nextstrain build

A `Snakemake` pipeline that builds an interactive [Nextstrain](https://nextstrain.org/) tree of CHIKV glycoprotein sequences. The tree is built using the **entire structural polyprotein**, which includes the Capsid. Sequences are annotated by geographic information, lineage, and host.

Analysis by Jesse Bloom based on a pipeline from Will Hannon.

## Organization

The contents of `nextstrain/` are organized as follows:

```bash
.
├── auspice # <------------ Final auspice interactive tree
├── configuration # <------ Pipeline and auspice configuration
├── data # <--------------- Accessions and metadata 
├── environment.yaml
├── README.md
├── results # <------------ Sequences, alignments, trees, etc...
├── run_analysis.bash
└── workflow # <----------- Code to run the analysis
```

The `Snakemake` pipeline (and associated code) that creates the `Nextstrain` tree is in the [`workflow/`](workflow/) directory:

```bash
workflow/
├── notebooks # <---- Jupyter notebooks
├── scripts # <------ Python scripts
└── Snakefile # <---- Snakemake workflow
```

Note that the last step of the [run_analysis.bash](run_analysis.bash) script is then to copy the final JSON from [auspice/auspice.json](auspice/auspice.json) to [../auspice/CHIKV-181-25-E-DMS.json](../auspice/CHIKV-181-25-E-DMS.json) where it can be viewed via  [Nextstrain community build](https://docs.nextstrain.org/en/latest/guides/share/community-builds.html) at [nexstrain.org/community/dms-vep/CHIKV-181-25-E-DMS](nexstrain.org/community/dms-vep/CHIKV-181-25-E-DMS).

## Workflow

A [Nextstrain](https://nextstrain.org/) is built by (1) downloading sequence records for a virus from GenBank, (2) extracting a CDS feature of interest——in this case the entire structural polyprotein (which includes the Capsid, E3, E2, 6K, and E1)——(3) filtering to get only high-quality sequences, (4) building and annotating a tree of these sequences with `augur`, (5) coloring the tree by deep mutational scanning (DMS) data, and (6) making a visualization with `auspice`.

### Installation

Create and activate the `conda` environment:

```bash
conda env create -f environment.yaml
conda activate nextstrain-CHIKV
```

### Configuration 

Options for the pipeline are specified in [`configuration/pipeline.yaml`](configuration/pipeline.yaml). The appearance of the `auspice` visualization is specified in [`configuration/auspice-config.json`](configuration/auspice-config.json). The color schemes for the `auspice` 'Color By' feature are defined in [`configuration/color-schemes.tsv`](configuration/color-schemes.tsv). The coordinates for the geographical features in the metadata are defined in [`configuration/coordinates.tsv`](configuration/coordinates.tsv): if there are locations in your metadata that aren't specified here, add them.

### Running

To run the analysis on the Fred Hutch Gizmo HPC, simply submit the run script to `slurm`:

```bash
sbatch run_analysis.bash
```

### Data

The pipeline requires a list of accessions. These accessions are stored in a plan text file where each row is a unique NCBI accession ([`data/sequences.acc`](data/sequences.acc)). Optionally, you can specify accessions that *should* be included in the analysis in a similarly formatted file ([`data/include.acc`](data/include.acc)). The analysis will warn you if these accessions are filtered out by subsequent steps.

#### Identifying Viral Accessions

To download accessions for your virus, go to [NCBI Virus](https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/) and click *Search by virus*. In the *Search by virus name or taxonomy* box, enter **Chikungunya virus, taxid:37124** and hit enter. Then click the  *Download* option, select *Accession List* and *Nucleotide* options and hit *Next*. On the next page, select *Download All Records* and hit *Next*. On the next page, select *Accession with version* and click *Download*. Sequences are downloaded from the list of accessions because more information is extracted from the genbank file during the download process. The [current accession list](data/sequences.acc) was downloaded on **April 4th, 2025**.

### Rooting

The tree is rooted using a closely related virus as an outgroup: [O'nyong'nyong virus (ONNV)](https://www.ncbi.nlm.nih.gov/nuccore/NC_075006.1). The outgroup is subsequently removed.

### Reference

The mutations in the tree are identified relative to a reference sequence. The reference sequence corresponds to the strain used to make the library: [`MW473668.1`](https://www.ncbi.nlm.nih.gov/nuccore/MW473668.1).

### Parsing

Each GenBank record will have multiple features (annotated coding regions), only one of which is used to build the tree. Unfortunately, the same feature can be named differently between records. To extract the sequence from the correct feature, we align each coding region (CDS) to a reference coding region and extract the feature with the highest alignment score (roughly percent identity with a gap penalty).

### Filtering

After parsing the sequence of interest from each record, a filtering step removes highly divergent, ambiguous, or incomplete records. These parameters are defined in the pipeline's config ([`configuration/pipeline.yaml`](configuration/pipeline.yaml)).

### Alignment 

After extracting and filtering the targeted nucleotide sequences and protein translations from the GenBank records, both are aligned using `mafft --auto`. A codon alignment is generated by extracting the codon sequence for each amino acid in the protein alignment from the original nucleotide sequence. **The codon alignment is used to build the phylogenetic tree**.

### Phylogenetic Tree

The tree is built using the `augur` toolkit from [Nextstrain](https://nextstrain.org/). This part of the pipeline is based on Caleb Carr's [RABV-G Nextstrain pipeline](https://github.com/dms-vep/RABV_Pasteur_G_DMS/tree/main/non-pipeline_analyses/RABV_nextstrain). Briefly: (1) an initial tree is built that includes the outgroup sequence, (2) the tree is rooted and the outgroup is removed, (3) branch lengths are calculated, (4) traits are added to the tree from the metadata and missing traits are inferred, (5) ancestral sequences are predicted for each node, and (6) nucleotide mutations relative to the reference are translated into coding changes.

### Coloring by DMS data

In addition to the standard metadata traits, the tree can be colored by deep mutational scanning (DMS) measurements from the CHIKV 181/25 envelope library. For each antibody or serum the `color_by_dms` rule adds two per-tip attributes and writes a per-metric node-data JSON to `results/dms/` that `augur export` overlays on the tree:

- **`<metric>`** — the **summed escape** of the sequence's mutations (relative to the reference strain), shown as a continuous diverging color.
- **`<metric>_top_escape_mut`** — the identity of the single mutation in that sequence that causes the most escape, e.g. `E2:K234T (0.42)` (mutation and its escape value), shown as a categorical coloring so it is visible in the Auspice tooltip / node info. Sequences with no escape-causing mutation show `none`.

The metrics to overlay are defined in the `dms_data` block of [`configuration/pipeline.yaml`](configuration/pipeline.yaml). Each entry specifies the source CSV (from the parent DMS analysis in `../results/`), an Auspice `title`, and a diverging color `scale` (a three-value scale places zero at the midpoint). The current build overlays escape from the 11 antibodies and 2 sera in [`../results/summaries/all_antibodies_and_sera.csv`](../results/summaries/all_antibodies_and_sera.csv):

- **Antibodies:** `4J21`, `4N12`, `CHK102`, `CHK152`, `CHK166`, `CHK265`, `DC2M108`, `DC2M357`, `RRV12`
- **Sera:** `ARBSURV1075`, `ARBSURV944`

Each metric name must exactly match the corresponding column in the source CSV (with spaces replaced by `_`). To add or change an overlaid metric, edit the `dms_data` block. The DMS site numbering is anchored onto the reference automatically, and the `dms_qc` block sets two guards: `min_reference_identity` (the DMS wildtype must match the reference at this fraction of sites) and `max_divergence` (the pipeline errors if any sequence is more diverged than this from the DMS reference over the DMS-measured region).

## Tree Visualization

`auspice` is used to generate a Nextstrain-style visualization of the phylogenetic tree. To visualize the tree download [this file](auspice/auspice.json) and upload it to [this website](https://auspice.us/).

## Copy to allow Nextstrain community build

Note that the last step of the [run_analysis.bash](run_analysis.bash) script is then to copy the final JSON from [auspice/auspice.json](auspice/auspice.json) to [../auspice/CHIKV-181-25-E-DMS.json](../auspice/CHIKV-181-25-E-DMS.json) where it can be viewed via  [Nextstrain community build](https://docs.nextstrain.org/en/latest/guides/share/community-builds.html) at [nexstrain.org/community/dms-vep/CHIKV-181-25-E-DMS](nexstrain.org/community/dms-vep/CHIKV-181-25-E-DMS).

This step is done by [run_analysis.bash](run_analysis.bash), not [Snakefile](Snakefile), so if you run `snakemake` not using that bash script you need to do this step manually.

## Notes

There's a reasonably up-to-date tree of the entire CHIKV genome here: https://github.com/ViennaRNA/CHIKV. I used the metadata from this build to assign lineages to every shared sequence. I used `augur traits` to infer the missing lineage information.
