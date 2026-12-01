#!/usr/bin/env bash
# Contract test for bin/merge_viral_calls.py, which joins the geNomad and CheckV
# summaries of the two detection passes into the table of viral calls.
#
# Asserted:
#   1. a first-pass CheckV row marked as provirus is replaced by the second-pass
#      rows of the trimmed sequences
#   2. the geNomad gene count replaces the CheckV one
#   3. a geNomad topology that names a provirus sets the provirus flag
#   4. genome and host type come from the lowest rank of the lineage that the
#      ICTV table holds: a family the table lacks falls back to its class, a
#      lineage with empty ranks resolves by its family, and a lineage with no
#      known rank gives Unknown
#   5. the filtered table drops a call without viral genes and a call with more
#      host genes than viral genes
#   6. a missing second-pass summary is not an error
#
# Runs the real script against the table shipped in assets/. Needs pandas.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MERGE="$SCRIPT_DIR/../../bin/merge_viral_calls.py"
TYPES="$SCRIPT_DIR/../../assets/metagear/ictv_taxon_types.tsv"
[[ -f "$MERGE" ]] || { echo "missing: $MERGE" >&2; exit 1; }
[[ -f "$TYPES" ]] || { echo "missing: $TYPES" >&2; exit 1; }

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"

printf 'contig_id\tcontig_length\tprovirus\tproviral_length\tgene_count\tviral_genes\thost_genes\tcheckv_quality\tmiuvig_quality\tcompleteness\tcompleteness_method\tcontamination\tkmer_freq\twarnings\n' > virus.quality_summary.tsv
printf 'c1\t40000\tNo\tNA\t50\t20\t1\tHigh-quality\tHigh-quality\t95.5\tAAI-based (high-confidence)\t0.0\t1.0\t\n' >> virus.quality_summary.tsv
printf 'c2\t30000\tYes\t12000\t40\t5\t20\tLow-quality\tGenome-fragment\t30.0\tAAI-based (medium-confidence)\t60.0\t1.0\t\n' >> virus.quality_summary.tsv
printf 'c3\t3000\tNo\tNA\t4\t0\t0\tNot-determined\tGenome-fragment\tNA\tNA\t0.0\t1.0\tno viral genes detected\n' >> virus.quality_summary.tsv
printf 'c4\t9000\tNo\tNA\t10\t2\t5\tLow-quality\tGenome-fragment\t12.0\tHMM-based (lower-bound)\t0.0\t1.0\t\n' >> virus.quality_summary.tsv
printf 'c5|provirus_100_9000\t8900\tNo\tNA\t9\t3\t0\tLow-quality\tGenome-fragment\t20.0\tAAI-based (medium-confidence)\t0.0\t1.0\t\n' >> virus.quality_summary.tsv
printf 'c6\t2500\tNo\tNA\t3\t1\t0\tLow-quality\tGenome-fragment\t40.0\tAAI-based (medium-confidence)\t0.0\t1.0\t\n' >> virus.quality_summary.tsv

printf 'contig_id\tcontig_length\tprovirus\tproviral_length\tgene_count\tviral_genes\thost_genes\tcheckv_quality\tmiuvig_quality\tcompleteness\tcompleteness_method\tcontamination\tkmer_freq\twarnings\n' > provirus.quality_summary.tsv
printf 'c2_1\t12000\tYes\tNA\t14\t5\t0\tMedium-quality\tGenome-fragment\t60.0\tAAI-based (high-confidence)\t0.0\t1.0\t\n' >> provirus.quality_summary.tsv

printf 'seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\tfdr\tn_hallmarks\tmarker_enrichment\ttaxonomy\n' > s.contigs_virus_summary.tsv
printf 'c1\t40000\tDTR\tNA\t52\t11\t0.98\tNA\t9\t60.1\tViruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;NotAFamilyOfTheTable\n' >> s.contigs_virus_summary.tsv
printf 'c2\t30000\tNo terminal repeats\tNA\t41\t11\t0.90\tNA\t2\t10.0\tViruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;\n' >> s.contigs_virus_summary.tsv
printf 'c3\t3000\tNo terminal repeats\tNA\t4\t11\t0.75\tNA\t0\t1.0\tUnclassified\n' >> s.contigs_virus_summary.tsv
printf 'c4\t9000\tNo terminal repeats\tNA\t11\t11\t0.81\tNA\t1\t3.0\tViruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;\n' >> s.contigs_virus_summary.tsv
printf 'c5|provirus_100_9000\t8900\tProvirus\t100-9000\t9\t11\t0.93\tNA\t2\t8.0\tViruses;Varidnaviria;Bamfordvirae;Preplasmiviricota;Tectiliviricetes;Rowavirales;Adenoviridae\n' >> s.contigs_virus_summary.tsv
printf 'c6\t2500\tNo terminal repeats\tNA\t3\t11\t0.88\tNA\t1\t4.0\tViruses;;;;;;Anelloviridae\n' >> s.contigs_virus_summary.tsv

printf 'seq_name\tlength\ttopology\tcoordinates\tn_genes\tgenetic_code\tvirus_score\tfdr\tn_hallmarks\tmarker_enrichment\ttaxonomy\n' > proviruses_virus_summary.tsv
printf 'c2_1\t12000\tNo terminal repeats\tNA\t15\t11\t0.97\tNA\t3\t20.0\tViruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;\n' >> proviruses_virus_summary.tsv

python "$MERGE" --sample-name s --viral-checkv virus.quality_summary.tsv --provirus-checkv provirus.quality_summary.tsv \
    --viral-genomad s.contigs_virus_summary.tsv --provirus-genomad proviruses_virus_summary.tsv \
    --taxon-types "$TYPES" --output-file out/s.tsv > /dev/null

fail() { echo "FAIL: $1" >&2; exit 1; }
field() { awk -F'\t' -v id="$2" -v col="$3" 'NR==1 {for (i=1;i<=NF;i++) if ($i==col) c=i} $2==id {print $c}' "$1"; }

[[ "$(head -1 out/s.tsv)" == "$(printf 'Sample\tvirus_id\tvirus_length\tprovirus\tgene_count\tviral_genes\thost_genes\tcheckv_quality\tmiuvig_quality\tcompleteness\tcompleteness_method\tkmer_freq\tcoordinates\tgenetic_code\tvirus_score\tn_hallmarks\tmarker_enrichment\ttaxonomy\tGenome type\tHost type')" ]] || fail "columns of the table changed"
[[ "$(cut -f2 out/s.tsv | tail -n +2 | tr '\n' ' ')" == "c1 c3 c4 c5|provirus_100_9000 c6 c2_1 " ]] || fail "1: the provirus row of the first pass was not replaced by the second-pass row"
[[ "$(field out/s.tsv c1 gene_count)" == "52" ]] || fail "2: gene count is not the geNomad one"
[[ "$(field out/s.tsv 'c5|provirus_100_9000' provirus)" == "Yes" ]] || fail "3: a geNomad provirus is not flagged"
[[ "$(field out/s.tsv c1 provirus)" == "No" ]] || fail "3: a sequence that is no provirus is flagged"
[[ "$(field out/s.tsv c1 'Genome type')/$(field out/s.tsv c1 'Host type')" == "dsDNA/Prokaryote" ]] || fail "4: no fallback from an unknown family to its class"
[[ "$(field out/s.tsv c6 'Genome type')/$(field out/s.tsv c6 'Host type')" == "ssDNA/Eukaryote" ]] || fail "4: a lineage with empty ranks is not resolved by its family"
[[ "$(field out/s.tsv 'c5|provirus_100_9000' 'Host type')" == "Eukaryote" ]] || fail "4: family not resolved"
[[ "$(field out/s.tsv c3 'Genome type')/$(field out/s.tsv c3 'Host type')" == "Unknown/Unknown" ]] || fail "4: an unclassified call is not Unknown"
[[ "$(cut -f2 out/s.filtered.tsv | tail -n +2 | tr '\n' ' ')" == "c1 c5|provirus_100_9000 c6 c2_1 " ]] || fail "5: the gene filters kept or dropped the wrong calls"

python "$MERGE" --sample-name s --viral-checkv virus.quality_summary.tsv --provirus-checkv absent.tsv \
    --viral-genomad s.contigs_virus_summary.tsv --provirus-genomad absent.tsv \
    --taxon-types "$TYPES" --output-file out2/s.tsv > /dev/null
[[ "$(cut -f2 out2/s.tsv | tail -n +2 | tr '\n' ' ')" == "c1 c3 c4 c5|provirus_100_9000 c6 " ]] || fail "6: a missing second pass changed the first-pass rows"

echo "ok: merge_viral_calls.py"
