#!/usr/bin/env bash

## ReadSABER robustly and accurately detects the read structure of simulated long reads

mkdir -p badread/input badread/output badread/quality

models=(pacbio2016 pacbio2021 nanopore2023 nanopore2020 nanopore2018)

for model in "${models[@]}"; do
    badread simulate \
        --quantity 100M \
        --length 1000,600 \
        --reference references/hg38.fa \
        --error_model "$model" \
        --qscore_model "$model" \
        --seed 1 \
        --start_adapter 100,100 \
        --start_adapter_seq ACACTCTTTCCCTACACGACGCTCTTCCGATCT \
        --end_adapter 100,100 \
        --end_adapter_seq CCCATGTACTCTGCGTTGATACCACTGCTT \
        --junk_reads 0 \
        --random_reads 0 \
        --chimeras 0 \
        --glitches 0,0,0 |
        awk 'NR%4==1{h=$0} NR%4==2{s=$0} NR%4==3{p=$0} NR%4==0{q=$0; if(s !~ /N/) print h"\n"s"\n"p"\n"q}' |
        gzip > "badread/input/${model}.filtered.fastq.gz"
done

for model in "${models[@]}"; do
    seqkit fx2tab -n -l -q "badread/input/${model}.filtered.fastq.gz" \
        > "badread/quality/${model}.filtered.quality.tsv"

    readsaber -refseq references/hg38.fa \
        -polyT 0 -addsequences 0 -keepintermediate 0 \
        annotations/readsaber/10x.fa \
        "badread/output/${model}.tsv" \
        "badread/input/${model}.filtered.fastq.gz"
done
