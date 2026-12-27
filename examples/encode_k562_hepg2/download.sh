#!/usr/bin/env bash
# Download the FASTQ files listed in files.tsv and the GENCODE v29 reference.
# Run it from the repository folder; run it again after an interruption to continue.
#
#   bash examples/encode_k562_hepg2/download.sh [parallel downloads, default 4]
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
jobs="${1:-4}"
out="data/encode"
ref="data/reference"
gencode="${GENCODE_URL:-https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_29}"
mkdir -p "$out" "$ref"

fetch() { # url destination md5
    local url="$1" dest="$2" md5="$3"
    if [[ -f "$dest" ]]; then
        echo "ok (already here)  $(basename "$dest")"
        return 0
    fi
    for attempt in 1 2 3 4 5; do
        local complete=0
        curl -fsSL -C - --connect-timeout 30 --speed-limit 1000 --speed-time 60 -o "$dest.part" "$url" && complete=1
        if [[ -f "$dest.part" ]] && echo "$md5  $dest.part" | md5sum --check --status; then
            mv "$dest.part" "$dest"
            echo "ok                 $(basename "$dest")"
            return 0
        fi
        if [[ "$complete" -eq 1 ]]; then
            echo "md5 differs, starting over: $(basename "$dest")" >&2
            rm -f "$dest.part"
        fi
        sleep $((attempt * 5))
    done
    echo "FAILED             $(basename "$dest")" >&2
    return 1
}
export -f fetch

failed=0
tail -n +2 "$here/files.tsv" \
    | awk -F'\t' -v out="$out" '{ print $7, out "/" $1 ".fastq.gz", $6 }' \
    | xargs -P "$jobs" -L 1 bash -c 'fetch "$1" "$2" "$3"' _ || failed=1

curl -fsSL "$gencode/MD5SUMS" -o "$ref/MD5SUMS"
for name in GRCh38.primary_assembly.genome.fa gencode.v29.primary_assembly.annotation.gtf; do
    md5="$(awk -v f="$name.gz" '$2 == f || $2 == "./" f { print $1 }' "$ref/MD5SUMS")"
    [[ -n "$md5" ]] || { echo "no md5 listed for $name.gz" >&2; failed=1; continue; }
    fetch "$gencode/$name.gz" "$ref/$name.gz" "$md5" || { failed=1; continue; }
    [[ -f "$ref/$name" ]] || { gunzip -c "$ref/$name.gz" > "$ref/$name.tmp" && mv "$ref/$name.tmp" "$ref/$name"; }
done

if [[ "$failed" -ne 0 ]]; then
    echo "Some files are missing. Run the same command again to continue." >&2
    exit 1
fi
echo "All files downloaded and verified."
