import dmslogo
import dmslogo.colorschemes

import matplotlib.colors
import matplotlib.pyplot as plt

import numpy

import pandas as pd

import sys

sys.stdout = sys.stderr = open(snakemake.log[0], "w")

entry_col = "entry in 293T Mxra8 cells"

data = (
    pd.read_csv(snakemake.input.csv)
    .assign(
        site=lambda x: x["site"].astype(str),
        wildtype_site=lambda x: x["wildtype"] + x["site"],
    )
)

logoplots = snakemake.params["logoplots"]
min_entry = snakemake.params["min_entry"]

entry_cmap_start = snakemake.params["entry_cmap_start"]

# Blues without its near-white low end, so letters at min_entry are still visibly blue
entry_cmap = matplotlib.colors.LinearSegmentedColormap.from_list(
    f"Blues_from_{entry_cmap_start}",
    plt.get_cmap("Blues")(numpy.linspace(entry_cmap_start, 1, 256)),
)

colormap = dmslogo.colorschemes.ValueToColorMap(
    minvalue=min_entry, maxvalue=0, cmap=entry_cmap,
)

for orientation in ["horizontal", "vertical"]:
    fig, _ = colormap.scale_bar(
        orientation=orientation, label="entry in 293T-Mxra8 cells",
    )
    svg = f"results/escape_logos/scale_bar_{orientation}.svg"
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)

data = data[data[entry_col].notnull() & (data[entry_col] >= min_entry)].assign(
    color=lambda x: x[entry_col].clip(lower=min_entry, upper=0).map(colormap.val_to_color)
)

for ab, ab_d in logoplots.items():
    svg = f"results/escape_logos/{ab}.svg"
    if not ab in set(data.columns):
        raise ValueError(f"{ab=} not in {data.columns=}")
    df = data[["sequential_site", "site", "wildtype_site", "mutant", "color", ab]].rename(
        columns={ab: "escape"}
    )
    top_n = ab_d["top_n"]
    add_sites = ab_d["add_sites"]
    kwargs = ab_d["dmslogo_draw_logo_kwargs"]
    site_escape = df.groupby("site")["escape"].sum().sort_values(ascending=False)
    top_sites = set(site_escape.head(top_n).index)
    to_show = [str(r) for r in top_sites.union(add_sites)]
    if not set(to_show).issubset(df["site"]):
        raise ValueError(f"{set(to_show) - set(df['site'])} sites not in data for {ab=}")
    df["show"] = df["site"].isin(to_show)
    fig, _ = dmslogo.draw_logo(
        df.query("show"),
        x_col="sequential_site",
        letter_col="mutant",
        letter_height_col="escape",
        color_col="color",
        xtick_col="wildtype_site",
        xlabel="site",
        ylabel="reduction in neutralization",
        **kwargs,
    )
    fig.savefig(svg, bbox_inches="tight")
    plt.close(fig)
