"""Custom rules used in the ``snakemake`` pipeline.

This file is included by the pipeline ``Snakefile``.

"""


# Get mutation effects on entry and Mxra8 binding from prior study  ---------------------

rule get_entry_binding_from_prior_study:
    """Get entry and binding data from prior study."""
    params:
        url=lambda wc: config["entry_binding_from_prior_study"][wc.prior_data],
    output:
        csv="results/entry_binding_from_prior_study/{prior_data}.csv",
    log:
        "results/logs/get_entry_binding_from_prior_study_{prior_data}.txt",
    shell:
        "curl -o {output.csv} {params.url} &> {log}"

docs["Entry and binding measurements from prior study"] = {
    "CSVs of prior DMS measurements": {
        prior_data: f"results/entry_binding_from_prior_study/{prior_data}.csv"
        for prior_data in config["entry_binding_from_prior_study"]
    }
}


# Make logo plots ----------------------------------------------------------------------

with open("data/escape_logos_config.yml") as f:
    escape_logos_config = yaml.YAML(typ="safe", pure=True).load(f)


rule escape_logos:
    """Make escape logo plots."""
    input:
        csv="results/summaries/all_antibodies_and_sera.csv",
    output:
        svgs=[f"results/escape_logos/{ab}.svg" for ab in escape_logos_config["logoplots"]],
        scale_bar_vertical="results/escape_logos/scale_bar_vertical.svg",
        scale_bar_horizonal="results/escape_logos/scale_bar_horizontal.svg",
    log:
        "results/logs/escape_logos.txt",
    params:
        **escape_logos_config,
    conda:
        os.path.join(config["pipeline_path"], "environment.yml"),
    script:
        "scripts/escape_logos.py"


docs["Antibody/serum escape logo plots of top sites"] = {
    "Logo plot SVGs": {
        ab: f"results/escape_logos/{ab}.svg" for ab in escape_logos_config["logoplots"]
    },
    "Scale bar SVGs": {
        "vertical": "results/escape_logos/scale_bar_vertical.svg",
        "horizontal": "results/escape_logos/scale_bar_horizontal.svg",
    },
}


# Neutralization curves measured by hand -----------------------------------------------

rule neutralization_curves:
    """Fit and plot the pseudovirus neutralization curves measured by hand.

    The input CSV is bench data rather than a pipeline output, so this rule just
    re-runs whenever that CSV or the notebook changes.
    """
    input:
        csv="manual_analysis/experimental_data/antibodies_sera_pseudovirus_neutralizations.csv",
        nb="manual_analysis/paper_figures/plot_neutralization_curves.ipynb",
    output:
        svg="results/neutralization_curves/neutralization_curves.svg",
        fit_params="results/neutralization_curves/fit_params.csv",
        nb="results/notebooks/neutralization_curves.ipynb",
    log:
        "results/logs/neutralization_curves.txt",
    conda:
        os.path.join(config["pipeline_path"], "environment.yml"),
    shell:
        """
        papermill {input.nb} {output.nb} \
            -p csv_input {input.csv} \
            -p out_svg {output.svg} \
            -p out_fit_params {output.fit_params} \
            &> {log}
        """


docs["Neutralization curves"] = {
    "Figures": {
        "Neutralization curves (SVG)": rules.neutralization_curves.output.svg,
    },
    "Data files": {
        "Neutralization curve fit parameters": (
            rules.neutralization_curves.output.fit_params
        ),
    },
    "Analysis notebooks": {
        "Fitting and plotting the neutralization curves": (
            rules.neutralization_curves.output.nb
        ),
    },
}


# Make annotated CSVs ------------------------------------------------------------------

rule annotated_summary_csvs:
    """Make annotated summary CSVs with addtl annotations."""
    input:
        data="results/summaries/all_antibodies_and_sera_per_antibody_escape.csv",
        addtl_annotations="data/addtl_site_annotations.csv",
    output:
        mut="results/annotated_summary_csvs/phenotypes_per_antibody_escape_annotated.csv",
    log:
        "results/logs/annotated_summary_csvs.txt",
    conda:
        os.path.join(config["pipeline_path"], "environment.yml"),
    script:
        "scripts/annotated_summary_csvs.py"

docs["additional data CSVs"] = {
    "CSVs": {
        "annotated antibody mutation CSV": rules.annotated_summary_csvs.output.mut,
    }
}
