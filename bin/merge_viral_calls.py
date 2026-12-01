#!/usr/bin/env python
"""Merge the geNomad and CheckV summaries of one sample into one table of viral calls.

The viral detection of MetaGEAR Pipeline follows the two-pass procedure of MVP
(Coclet et al. 2024, mSystems, doi 10.1128/msystems.00888-24): geNomad calls
viral sequences, CheckV assesses them and trims proviruses, and the trimmed
proviruses pass through both tools again. This script joins the four summaries:

  1. CheckV rows of the first pass that CheckV marks as proviruses are replaced
     by the CheckV rows of the second pass, which describe the trimmed sequences.
  2. Each CheckV row takes the geNomad columns of the same sequence, and the
     geNomad gene count replaces the CheckV one.
  3. A sequence whose geNomad topology names a provirus is flagged as provirus.
  4. Genome type and host type are read from the ICTV taxon table for the
     lowest rank of the geNomad lineage that the table holds.

Two tables are written: every call (--output-file), and the calls that pass the
gene filters (the same name with .filtered before the extension). A call passes
with at least --viral-min-genes viral genes and at most --host-viral-genes-ratio
host genes per viral gene, the default filters of MVP.
"""
import argparse
import pathlib

import pandas as pd

CHECKV_COLUMNS = ["contig_id", "contig_length", "provirus", "proviral_length", "gene_count", "viral_genes",
                  "host_genes", "checkv_quality", "miuvig_quality", "completeness", "completeness_method",
                  "kmer_freq"]
GENOMAD_COLUMNS = ["seq_name", "topology", "n_genes", "genetic_code", "virus_score", "n_hallmarks",
                   "marker_enrichment", "taxonomy", "coordinates"]
UNKNOWN = ("Unknown", "Unknown")


def read_summary(path, columns, label):
    """A summary table restricted to the columns used here; an absent or empty file gives no rows."""
    if path is not None and path.is_file() and path.stat().st_size > 0:
        return pd.read_csv(path, sep="\t", usecols=columns)
    print(f"No {label} summary: continuing without it.")
    return pd.DataFrame(columns=columns)


def load_taxon_types(path):
    table = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    return {row.taxon: (row.genome_type, row.host_type) for row in table.itertuples()}


def lineage_types(lineage, taxon_types):
    """Genome and host type of the lowest named rank of a geNomad lineage that the table holds."""
    for taxon in reversed(str(lineage).split(";")):
        if taxon in taxon_types:
            return taxon_types[taxon]
    return UNKNOWN


def merge_calls(sample, checkv_first, checkv_second, genomad_first, genomad_second, taxon_types):
    checkv = pd.concat([checkv_first[checkv_first["provirus"] != "Yes"], checkv_second], ignore_index=True)
    genomad = pd.concat([genomad_first, genomad_second], ignore_index=True)
    calls = checkv.merge(genomad, how="left", left_on="contig_id", right_on="seq_name")
    calls = calls.rename(columns={"contig_id": "virus_id", "contig_length": "virus_length"})
    calls = calls.drop(columns="proviral_length")
    calls["virus_id"] = calls["virus_id"].astype(str)
    calls["gene_count"] = calls.pop("n_genes")

    topology = calls["topology"].astype(str)
    calls.loc[topology.str.contains("Provirus", na=False), "provirus"] = "Yes"
    calls = calls.drop(columns=["seq_name", "topology"]).fillna("NA")

    types = [lineage_types(lineage, taxon_types) for lineage in calls["taxonomy"]]
    calls["Genome type"] = [genome for genome, _ in types]
    calls["Host type"] = [host for _, host in types]
    calls.insert(0, "Sample", sample)
    return calls


def passes_gene_filters(calls, viral_min_genes, host_viral_genes_ratio):
    viral = pd.to_numeric(calls["viral_genes"], errors="coerce").fillna(0).astype(int)
    host = pd.to_numeric(calls["host_genes"], errors="coerce").fillna(0).astype(int)
    return (viral >= viral_min_genes) & (host / viral <= host_viral_genes_ratio)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--sample-name", "-s", required=True, help="sample name, written to the Sample column")
    parser.add_argument("--viral-checkv", type=pathlib.Path, required=True,
                        help="quality_summary.tsv of CheckV, first pass")
    parser.add_argument("--provirus-checkv", type=pathlib.Path,
                        help="quality_summary.tsv of CheckV, second pass on the trimmed proviruses")
    parser.add_argument("--viral-genomad", type=pathlib.Path, required=True,
                        help="virus summary of geNomad, first pass")
    parser.add_argument("--provirus-genomad", type=pathlib.Path,
                        help="virus summary of geNomad, second pass on the trimmed proviruses")
    parser.add_argument("--taxon-types", type=pathlib.Path, required=True,
                        help="assets/metagear/ictv_taxon_types.tsv")
    parser.add_argument("--viral-min-genes", type=int, default=1,
                        help="fewest viral genes of a call that is kept (default: %(default)s)")
    parser.add_argument("--host-viral-genes-ratio", type=float, default=1,
                        help="most host genes per viral gene of a call that is kept (default: %(default)s)")
    parser.add_argument("--output-file", "-o", type=pathlib.Path, required=True, help="table of all calls")
    args = parser.parse_args()

    calls = merge_calls(
        args.sample_name,
        pd.read_csv(args.viral_checkv, sep="\t", usecols=CHECKV_COLUMNS),
        read_summary(args.provirus_checkv, CHECKV_COLUMNS, "second-pass CheckV"),
        pd.read_csv(args.viral_genomad, sep="\t", usecols=GENOMAD_COLUMNS),
        read_summary(args.provirus_genomad, GENOMAD_COLUMNS, "second-pass geNomad"),
        load_taxon_types(args.taxon_types),
    )
    args.output_file.parent.mkdir(parents=True, exist_ok=True)
    calls.to_csv(args.output_file, sep="\t", index=False)
    print(f"{len(calls)} calls written to {args.output_file}")

    kept = calls[passes_gene_filters(calls, args.viral_min_genes, args.host_viral_genes_ratio)].copy()
    kept["viral_genes"] = pd.to_numeric(kept["viral_genes"], errors="coerce").fillna(0).astype(int)
    kept["host_genes"] = pd.to_numeric(kept["host_genes"], errors="coerce").fillna(0).astype(int)
    filtered = args.output_file.with_name(args.output_file.stem + ".filtered" + args.output_file.suffix)
    kept.to_csv(filtered, sep="\t", index=False)
    print(f"{len(kept)} calls pass the gene filters, written to {filtered}")


if __name__ == "__main__":
    main()
