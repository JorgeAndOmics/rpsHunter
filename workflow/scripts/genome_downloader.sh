#!/usr/bin/env bash
# Download one genome assembly from NCBI, exactly the version asked for.
#
# The assembly is named by a versioned accession (GCA_/GCF_ with .N) taken from
# the species entry of the config. Nothing is resolved here: no taxon lookup and
# no "latest", so the same config always fetches the same sequences.
#
# Usage: genome_downloader.sh <species_key> <assembly_accession> <output_dir> <record_file> [all|primary]
#   all (default)  every sequence of the assembly
#   primary        the primary assembly and organelle genomes only: alternate
#                  loci and patches, which repeat regions the primary assembly
#                  already holds, are left out (told apart by NCBI's sequence
#                  report, which is downloaded with the genome)
# Writes: <output_dir>/<species_key>.fa
# Appends to <record_file>, tab-separated:
#   species key, accession, sha256 of the FASTA, UTC time, datasets version,
#   all or primary
# Needs: datasets (ncbi-datasets-cli), unzip, sha256sum, and jq for `primary`.
#   NCBI_API_KEY is used by datasets if it is set in the environment.
# Fails on: wrong arguments, an accession without a version, a download or
#   archive error, an archive that holds a different assembly, or, for
#   `primary`, an archive without a usable sequence report.
set -euo pipefail

if (($# < 4 || $# > 5)); then
    echo "usage: $0 <species_key> <assembly_accession> <output_dir> <record_file> [all|primary]" >&2
    exit 64
fi
species="$1"
accession="$2"
output_dir="$3"
record_file="$4"
selection="${5:-all}"
if [[ "$selection" != "all" && "$selection" != "primary" ]]; then
    echo "$species: the fifth argument is 'all' or 'primary', not '$selection'" >&2
    exit 64
fi

if [[ -z "$accession" ]]; then
    echo "$species: the config gives no assembly accession, so it cannot be downloaded;" \
        "place its FASTA at $3/$species.fa" >&2
    exit 65
fi
if [[ ! "$accession" =~ ^GC[AF]_[0-9]{9}\.[0-9]+$ ]]; then
    echo "$species: '$accession' is not a versioned assembly accession (GCA_/GCF_ with .N)" >&2
    exit 65
fi

fasta="$output_dir/$species.fa"
work="$(mktemp --directory --tmpdir="$output_dir" ".download_${species}.XXXXXX")"
trap 'rm -rf -- "$work"' EXIT

echo "$species: downloading assembly $accession"
include="genome"
if [[ "$selection" == "primary" ]]; then
    include="genome,seq-report"
fi
datasets download genome accession "$accession" \
    --include "$include" --no-progressbar --filename "$work/genome.zip"

# The archive names its sequence files by assembly; a different accession inside
# means NCBI answered with another version than the one requested.
# Listed into a variable first, so that an unreadable archive stops the script
# here (a command inside a process substitution does not).
listing="$(unzip -Z -1 "$work/genome.zip" 'ncbi_dataset/data/*/*.fna')"
mapfile -t members <<< "$listing"
if [[ -z "$listing" ]]; then
    echo "$species: no sequence file in the archive for $accession" >&2
    exit 1
fi
for member in "${members[@]}"; do
    if [[ "$member" != "ncbi_dataset/data/$accession/"* ]]; then
        echo "$species: archive holds '$member', not assembly $accession" >&2
        exit 1
    fi
done

# Write beside the destination and rename, so an interrupted download never
# leaves a truncated genome under the final name.
unzip -p "$work/genome.zip" "${members[@]}" > "$work/whole.fa"
if [[ "$selection" == "primary" ]]; then
    # The report lists every sequence with the unit it belongs to. GenBank
    # assemblies (GCA_) name their sequences by GenBank accession, RefSeq ones
    # (GCF_) by RefSeq accession.
    field="genbankAccession"
    if [[ "$accession" == GCF_* ]]; then
        field="refseqAccession"
    fi
    if ! unzip -p "$work/genome.zip" "ncbi_dataset/data/$accession/sequence_report.jsonl" \
        > "$work/report.jsonl" 2> /dev/null || [[ ! -s "$work/report.jsonl" ]]; then
        echo "$species: no sequence report in the archive for $accession;" \
            "cannot tell the primary assembly apart" >&2
        exit 1
    fi
    jq -r --arg field "$field" \
        'select(.assemblyUnit == "Primary Assembly" or .assemblyUnit == "non-nuclear") | .[$field]' \
        "$work/report.jsonl" > "$work/keep.txt"
    awk 'NR == FNR { keep[$1]; next }
         /^>/ { wanted = (substr($1, 2) in keep) }
         wanted' "$work/keep.txt" "$work/whole.fa" > "$work/genome.fa"
    kept="$(grep -c '^>' "$work/genome.fa" || true)"
    total="$(grep -c '^>' "$work/whole.fa")"
    if [[ "$kept" != "$(wc -l < "$work/keep.txt")" || "$kept" == "0" ]]; then
        echo "$species: the sequence report names $(wc -l < "$work/keep.txt") primary sequences" \
            "but $kept were found in the genome file" >&2
        exit 1
    fi
    echo "$species: kept $kept of $total sequences (primary assembly and organelles)"
else
    mv -- "$work/whole.fa" "$work/genome.fa"
fi
checksum="$(sha256sum "$work/genome.fa" | cut -d' ' -f1)"
mv -- "$work/genome.fa" "$fasta"

datasets_version="$(datasets --version | awk '{print $NF}')"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$species" "$accession" "$checksum" "$(date --utc '+%Y-%m-%dT%H:%M:%SZ')" \
    "$datasets_version" "$selection" >> "$record_file"
echo "$species: wrote $fasta (sha256 $checksum)"
