#!/usr/bin/env bash

subsample() {
    local file="$1"
    local base="${file%.gz}"
    base="${base%.fastq}"
    base="${base%.fq}"
    local out="${base}_subsample.fastq.gz"

    seqtk sample -s100 "$file" 10000 | gzip > "$out.tmp"
    mv "$out.tmp" "$out"
    rm "$file"
}
