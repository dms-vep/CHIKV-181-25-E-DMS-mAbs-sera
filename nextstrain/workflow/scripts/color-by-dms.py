#!/usr/bin/env python3
import argparse
import json
import os
import re
import pandas as pd
from Bio import AlignIO
from augur.utils import write_json
from collections import defaultdict


def format_mutation(wildtype, site, mutant):
    """Human-readable mutation label, e.g. 'E2:K234T' from a DMS site label '234(E2)'."""
    match = re.match(r"^(-?\d+)\((.+)\)$", str(site))
    if match:
        number, region = match.groups()
        return f"{region}:{wildtype}{number}{mutant}"
    return f"{wildtype}{site}{mutant}"

def parse_arguments():
    parser = argparse.ArgumentParser(description="Make an Auspice color scheme for traits of interest.")
    parser.add_argument(
        "--alignment",
        required=True,
        help="Path to the final protein-level alignment."
    )
    parser.add_argument(
        "--template-auspice",
        required=True,
        help="Path to the template auspice configuration file."
    )
    parser.add_argument(
        "--reference",
        required=True,
        type=str,
        help="Name of the reference strain."
    )
    parser.add_argument(
        "--dms-config",
        type=json.loads,
        required=True,
        help="Dictionary of information about DMS data to color the tree with."
    )
    parser.add_argument(
        "--auspice-config",
        required=True,
        help="Path to output JSON for augur."
    )
    parser.add_argument(
        "--dms-scores",
        nargs="+",
        required=True,
        help="Path to output JSON for augur."
    )
    parser.add_argument(
        "--min-reference-identity",
        type=float,
        default=0.8,
        help="Minimum fraction of DMS wildtype residues that must match the reference "
             "strain when anchoring the DMS site numbering onto the reference."
    )
    parser.add_argument(
        "--max-divergence",
        type=float,
        default=0.25,
        help="Maximum divergence (fraction of substituted sites) any sequence may have "
             "from the DMS reference over the DMS-measured region before erroring."
    )
    return parser.parse_args()


def main():
    """Main entry point of the script."""
    args = parse_arguments()

    print(f"Determining mutations in the alignment file {args.alignment}:\n")
    # Determine the mutations in the alignment file
    alignment_dict = dict()
    for sequence in AlignIO.read(args.alignment, "fasta"):
        alignment_dict[str(sequence.id)] = str(sequence.seq)
    # Get the sequence of the reference (library) strain
    assert args.reference in alignment_dict, f"{args.reference} not in alignment_dict"
    reference_seq = alignment_dict[args.reference]
    # Get the mutations for each sequence relative to the reference
    mutant_dict = dict()
    for id, seq in alignment_dict.items():
        # Check that this is a valid alignment
        if len(seq) != len(reference_seq):
            raise ValueError(f"Length of {seq} does not match length of reference sequence {reference_seq}, alignment is corrupted")
        # Find mutations relative to the reference
        mutations = [(ref, i, alt) for i, (ref, alt) in enumerate(zip(reference_seq, seq)) if ref != alt]
        mutant_dict[id] = mutations

    # Read in the template auspice configuration file
    print(f"Reading in template auspice configuration file {args.template_auspice}:\n")
    with open(args.template_auspice) as f:
        auspice_config = json.load(f)

    # Make a JSON with the node data for each metric
    for output_json in args.dms_scores:
        metric = os.path.basename(output_json).split(".")[0]
        print(f"Creating JSON file ({output_json}) with the node data for {metric}:\n")
        
        # Read in the DMS data and replace the spaces in all column names with underscores
        data = args.dms_config[metric]["file"]
        print(f"Reading in data file {data}...")
        data_df = pd.read_csv(data)
        data_df.columns = data_df.columns.str.replace(" ", "_")

        # Remove any rows with NaN values in the metric column
        data_df = data_df.dropna(subset=[metric])

        # Map each DMS sequential site to its wildtype (reference) residue. Using an
        # explicit site -> residue map (rather than a reconstructed contiguous sequence)
        # keeps the coordinate anchoring correct even if some sites are missing from
        # the data.
        site_wt = (
            data_df[data_df["mutant"] == data_df["wildtype"]]
            .drop_duplicates("sequential_site")
            .set_index("sequential_site")["wildtype"]
            .to_dict()
        )
        sites = sorted(site_wt)
        if not sites:
            raise ValueError(f"No wildtype (mutant == wildtype) rows found for {metric}.")

        # Anchor the DMS site numbering onto the reference. There is a constant offset
        # `anchor` such that reference position `anchor + (site - 1)` holds the residue
        # for a given sequential site. Pick the anchor maximizing the number of DMS
        # wildtype residues that match the reference. This is robust to missing sites
        # and to leading artifact positions (e.g. a cloning-added start codon).
        best_anchor, best_matches = None, -1
        for anchor in range(0, len(reference_seq) - max(sites) + 1):
            matches = sum(1 for s in sites if reference_seq[anchor + s - 1] == site_wt[s])
            if matches > best_matches:
                best_anchor, best_matches = anchor, matches
        identity = best_matches / len(sites)
        print(
            f"Anchored {len(sites)} DMS sites onto the reference at offset {best_anchor} "
            f"({best_matches}/{len(sites)} = {identity:.1%} of wildtype residues match)."
        )
        if identity < args.min_reference_identity:
            raise ValueError(
                f"DMS wildtype residues match the reference at only {identity:.1%} of sites "
                f"for {metric} (minimum {args.min_reference_identity:.0%}). The reference "
                f"strain may be wrong or use a different coordinate system."
            )

        # Reference alignment indices covered by the DMS data (index -> sequential site).
        covered = {best_anchor + s - 1: s for s in sites}

        # Error if any scored sequence is too diverged from the DMS reference over the
        # DMS-measured region: summing per-mutation DMS effects only makes sense for
        # sequences close enough for the additive assumption to be meaningful.
        too_diverged = []
        for id, seq in alignment_dict.items():
            compared = sum(1 for idx in covered if seq[idx] != "-")
            if compared == 0:
                continue
            substitutions = sum(
                1 for idx in covered if seq[idx] != "-" and seq[idx] != reference_seq[idx]
            )
            divergence = substitutions / compared
            if divergence > args.max_divergence:
                too_diverged.append((id, divergence))
        if too_diverged:
            details = ", ".join(
                f"{id} ({div:.1%})" for id, div in sorted(too_diverged, key=lambda x: -x[1])
            )
            raise ValueError(
                f"{len(too_diverged)} sequence(s) exceed the maximum divergence of "
                f"{args.max_divergence:.0%} from the DMS reference over the DMS region: "
                f"{details}. Remove these sequences or raise --max-divergence."
            )

        # Convert each sequence's mutations to DMS sequential-site coordinates, keeping
        # only substitutions (not gaps) that fall on a measured DMS site.
        data_mutant_dict = dict()
        for id, mutations in mutant_dict.items():
            data_mutants = []
            for ref, pos, alt in mutations:
                site = covered.get(pos)
                if site is not None and alt != "-":
                    data_mutants.append((ref, site, alt))
            data_mutant_dict[id] = data_mutants

        # Score each sequence by the summed escape of its mutations, and record the
        # single mutation that causes the most escape (largest positive value).
        value_lookup, label_lookup = {}, {}
        for _, row in data_df.iterrows():
            key = (row['wildtype'], row['sequential_site'], row['mutant'])
            value_lookup[key] = row[metric]
            label_lookup[key] = format_mutation(row['wildtype'], row['site'], row['mutant'])
        score_dict, top_mut_dict = {}, {}
        for id, mutations in data_mutant_dict.items():
            score_dict[id] = sum(value_lookup.get(m, 0) for m in mutations)
            best_label, best_value = "none", 0.0
            for m in mutations:
                value = value_lookup.get(m, 0)
                if value > best_value:
                    best_value, best_label = value, f"{label_lookup[m]} ({value:.3g})"
            top_mut_dict[id] = best_label

        # Update the auspice configuration file for this metric. A 2-color scale is a
        # plain linear min -> max gradient. A scale of 3+ colors treats the first color
        # as the "zero and below" color, and spreads the remaining colors across
        # quantiles of the positive scores (rather than evenly across the raw value
        # range) so that a skewed distribution -- e.g. most sequences with mild escape
        # and a few extreme outliers -- still shows visible contrast among the bulk of
        # the positive values instead of being washed out near the zero color.
        scale_colors = args.dms_config[metric]['scale']
        if len(scale_colors) == 2:
            data_config = {
                "key": metric,
                "title": args.dms_config[metric]["title"],
                "type": "continuous",
                "scale": [
                    [min(score_dict.values()), scale_colors[0]],
                    [max(score_dict.values()), scale_colors[1]]
                ]
            }
        elif len(scale_colors) >= 3:
            # Quantiles are computed over the *distinct* positive scores rather than
            # one entry per sequence, since many sequences in a clade share an
            # identical score -- weighting by sequence count would let one large
            # clade's score dominate the quantile breaks and collapse the gradient.
            unique_positive_scores = pd.Series(sorted({v for v in score_dict.values() if v > 0}))
            if unique_positive_scores.empty:
                # No sequence has a positive score for this metric, so the whole domain
                # is the "zero and below" color.
                scale_points = [
                    [min(score_dict.values()), scale_colors[0]],
                    [max(score_dict.values()), scale_colors[0]],
                ]
            else:
                scale_points = [
                    [min(score_dict.values()), scale_colors[0]],
                    [0, scale_colors[0]],
                ]
                n_stops = len(scale_colors) - 1
                quantile_values = [unique_positive_scores.quantile(i / n_stops) for i in range(1, n_stops + 1)]
                last_value = 0
                for value, color in zip(quantile_values, scale_colors[1:]):
                    if value <= last_value:
                        continue
                    scale_points.append([value, color])
                    last_value = value
            data_config = {
                "key": metric,
                "title": args.dms_config[metric]["title"],
                "type": "continuous",
                "scale": scale_points
            }
        else:
            raise ValueError(f"Scale for {metric} must be of length 2 or more.")
        # Add the data to the auspice configuration file
        auspice_config['colorings'].append(data_config)

        # Add the top-escape-mutation as a categorical coloring so the identity is
        # visible in the Auspice tooltip / node info when this coloring is active.
        auspice_config['colorings'].append({
            "key": f"{metric}_top_escape_mut",
            "title": f"top escape mutation ({metric})",
            "type": "categorical",
        })

        # Output a JSON with the node data
        output_dict = {
                "nodes": defaultdict(dict)
            }
        for id in score_dict:
            output_dict["nodes"][id] = {
                metric: score_dict[id],
                f"{metric}_top_escape_mut": top_mut_dict[id],
            }
        write_json(output_dict, output_json)
        print(f"Output written to {output_json}.\n")

    # Write the template auspice configuration file
    print(f"Writing out the auspice configuration file {args.auspice_config}:\n")
    with open(args.auspice_config, 'w') as outfile:
        json.dump(auspice_config, outfile, indent=2)

if __name__ == "__main__":
    main()