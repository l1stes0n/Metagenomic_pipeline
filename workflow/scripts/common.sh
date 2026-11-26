#!/usr/bin/env bash
# Sourced inside Snakemake's Bash shell, after Conda activation.
limit_threads() {
    export OMP_NUM_THREADS="$1" OPENBLAS_NUM_THREADS="$1" MKL_NUM_THREADS="$1"
    export NUMEXPR_NUM_THREADS="$1" VECLIB_MAXIMUM_THREADS="$1" BLIS_NUM_THREADS="$1"
}

require_nonempty() {
    local file
    for file in "$@"; do
        [[ -s "$file" ]] || { echo "Missing or empty output: $file" >&2; return 1; }
    done
}

count_fasta() {
    local dir=$1
    [[ -d "$dir" ]] || { echo 0; return; }
    find "$dir" -maxdepth 1 -type f \( -name '*.fa' -o -name '*.fna' -o -name '*.fasta' \) | wc -l
}

count_fasta_dirs() {
    local dir total=0
    for dir in "$@"; do
        total=$((total + $(count_fasta "$dir")))
    done
    echo "$total"
}

write_sample_status() {
    local file=$1 sample=$2 outcome=$3 detail=$4
    mkdir -p "$(dirname "$file")"
    printf 'sample\toutcome\tdetail\n%s\t%s\t%s\n' "$sample" "$outcome" "$detail" > "$file"
}
