#!/usr/bin/env python3
"""Build ictv_taxon_types.tsv, the genome and host type of every viral taxon from realm to family.

The table is derived from the Virus Metadata Resource (VMR) of the International
Committee on Taxonomy of Viruses (ICTV), which lists exemplar isolates of every
virus species with their lineage, genome composition and host. The VMR is
distributed under the Creative Commons Attribution 4.0 licence.

    python assets/metagear/build_ictv_taxon_types.py \\
        --vmr VMR_MSL40.v2.20251013.xlsx --release "MSL40.v2" \\
        --doi 10.5281/zenodo.17489005 --out assets/metagear/ictv_taxon_types.tsv

Needs pandas and openpyxl. bin/merge_viral_calls.py reads the table.

Rules, applied to the isolates of each taxon:
  genome type   the genome composition when all isolates share it; otherwise the
                part they share (ssDNA, ssRNA, DNA or RNA); Unknown when they
                share none, or when only some are reverse-transcribing.
  host type     Prokaryote when every recorded host is bacteria or archaea,
                Eukaryote when none is, Unknown when both occur or no host is
                recorded. Entries the VMR marks with (S) are isolation sources,
                not hosts, and are not counted.
"""
import argparse
import csv
import pathlib

import pandas as pd

RANKS = ("Realm", "Kingdom", "Phylum", "Class", "Order", "Family")
PROKARYOTES = {"bacteria", "archaea"}
SHARED_PARTS = ("ssDNA", "dsDNA", "ssRNA", "dsRNA", "DNA", "RNA")


def genome_type(compositions):
    if len(compositions) == 1:
        return next(iter(compositions))
    if any(c.endswith("-RT") for c in compositions):
        return "Unknown"
    for part in SHARED_PARTS:
        if all(part in c for c in compositions):
            return part
    return "Unknown"


def host_type(hosts):
    if not hosts:
        return "Unknown"
    if hosts <= PROKARYOTES:
        return "Prokaryote"
    if not hosts & PROKARYOTES:
        return "Eukaryote"
    return "Unknown"


parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
parser.add_argument("--vmr", type=pathlib.Path, required=True, help="VMR spreadsheet of the ICTV")
parser.add_argument("--release", required=True, help="VMR release, written into the table header")
parser.add_argument("--doi", required=True, help="DOI of the VMR release, written into the table header")
parser.add_argument("--out", type=pathlib.Path, required=True)
args = parser.parse_args()

book = pd.ExcelFile(args.vmr)
sheet = next(name for name in book.sheet_names if name.upper().startswith("VMR"))
isolates = book.parse(sheet, dtype=str).fillna("")

compositions, hosts, rank_of = {}, {}, {}
for _, isolate in isolates.iterrows():
    genome = {part.strip() for part in isolate["Genome"].split(";") if part.strip()}
    host = {part.strip() for part in isolate["Host source"].split(",")
            if part.strip() and not part.strip().endswith("(S)")}
    for rank in RANKS:
        taxon = isolate[rank]
        if not taxon:
            continue
        if rank_of.setdefault(taxon, rank) != rank:
            raise SystemExit(f"{taxon} is used at two ranks: {rank_of[taxon]} and {rank}")
        compositions.setdefault(taxon, set()).update(genome)
        hosts.setdefault(taxon, set()).update(host)

with args.out.open("w", newline="") as fh:
    fh.write(f"# Genome and host type of viral taxa, derived from the ICTV Virus Metadata Resource {args.release}\n")
    fh.write(f"# (https://doi.org/{args.doi}), Creative Commons Attribution 4.0 International.\n")
    fh.write("# Written by assets/metagear/build_ictv_taxon_types.py; do not edit by hand.\n")
    writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
    writer.writerow(["taxon", "rank", "genome_type", "host_type"])
    for taxon in sorted(rank_of, key=lambda t: (RANKS.index(rank_of[t]), t)):
        writer.writerow([taxon, rank_of[taxon].lower(), genome_type(compositions[taxon]), host_type(hosts[taxon])])
print(f"{args.out.name}\t{len(rank_of)} taxa from {len(isolates)} isolates")
