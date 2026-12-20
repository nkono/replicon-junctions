#!/usr/bin/env bash
# Stream read-order SAM. Unmapped records retain the offset of missing segments.
set -euo pipefail
if [[ $# -ne 6 ]]; then
    echo "Usage: bash run.sh legacy|primary length|nanofilt ref.fa reads.fa[.gz] chr SX=plasmid,SA=other" >&2
    echo "Run in the desired parent directory. A new result directory is created." >&2
    exit 2
fi
mode=$1
filter=$2
ref=$3
reads=$4
chr=$5
plasmids=$6
base=$(cd "$(dirname "$0")" && pwd)
case "$mode" in legacy|primary) ;; *) echo "Unknown mode" >&2; exit 2 ;; esac
case "$filter" in length|nanofilt) ;; *) echo "Unknown filter" >&2; exit 2 ;; esac
[[ -r $ref && -s $ref && -r $reads && -s $reads ]] || { echo "Missing or empty input" >&2; exit 1; }
command -v bwa >/dev/null || { echo "BWA is required" >&2; exit 1; }
if [[ $filter == nanofilt ]]; then
    command -v NanoFilt >/dev/null || { echo "NanoFilt is required" >&2; exit 1; }
fi
threads=${THREADS:-4}
[[ $threads =~ ^[1-9][0-9]*$ ]] || { echo "Invalid THREADS" >&2; exit 2; }
stage=$(mktemp -d ./junctions.XXXXXXXX)
echo "Working directory: $stage" >&2
trap 'rm -rf -- "$stage/index"' EXIT
mkdir "$stage/index"
cat < "$ref" > "$stage/index/reference.fa"
bwa index "$stage/index/reference.fa" 2> "$stage/index.log" || { cat "$stage/index.log" >&2; exit 1; }
read_input() {
    case "$reads" in
        *.gz) gzip -dc < "$reads" ;;
        *) cat < "$reads" ;;
    esac
}
apply_filter() {
    if [[ $filter == nanofilt ]]; then
        NanoFilt -q 7 -l 10000 --headcrop 50
    else
        cat
    fi
}
printf 'mode=%s\nfilter=%s\nchr=%s\nplasmids=%s\nthreads=%s\n' "$mode" "$filter" "$chr" "$plasmids" "$threads" > "$stage/parameters.txt"
read_input | apply_filter | perl "$base/junctions.pl" split --mode "$mode" - |
    bwa mem -t "$threads" "$stage/index/reference.fa" - 2> "$stage/mapping.log" |
    perl "$base/junctions.pl" call --mode "$mode" --chr "$chr" --plasmids "$plasmids" --out "$stage/sample" - 2> "$stage/summary.log" ||
    { cat "$stage/mapping.log" "$stage/summary.log" >&2; echo "Pipeline failed. Discard any partial results in $stage." >&2; exit 1; }
perl "$base/plot.pl" "Mapping transitions=$stage/sample.junctions.tsv" > "$stage/sample.svg"
cat "$stage/summary.log" >&2
touch "$stage/COMPLETE"
echo "$stage"
