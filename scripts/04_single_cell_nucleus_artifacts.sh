#!/usr/bin/env bash

source scripts/common.sh

## ReadSABER reveals unexpected artifacts in public single-nucleus RNA-seq data

mkdir -p gupta/input gupta/output

while IFS= read -r acc || [[ -n "$acc" ]]; do
    [[ -z "$acc" ]] && continue
    fastq-dump --gzip -O gupta/input "$acc"
    subsample "gupta/input/${acc}.fastq.gz"
done < accession_lists/SRR_Acc_List_Gupta.txt

mkdir -p singh/input singh/output

for url in ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR326/000/ERR3268990/ERR3268990.fastq.gz \
           ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR326/001/ERR3268991/ERR3268991.fastq.gz \
           ftp://ftp.sra.ebi.ac.uk/vol1/fastq/ERR327/004/ERR3273784/ERR3273784.fastq.gz; do
    wget -c -P singh/input "$url"
    subsample "singh/input/$(basename "$url")"
done

mkdir -p hardwick/input hardwick/output

while IFS= read -r acc || [[ -n "$acc" ]]; do
    [[ -z "$acc" ]] && continue
    fastq-dump --gzip -O hardwick/input "$acc"
    subsample "hardwick/input/${acc}.fastq.gz"
done < accession_lists/SRR_Acc_List_Hardwick.txt

mkdir -p joglekar/input/single_cell joglekar/input/single_nuclei \
         joglekar/output/single_cell joglekar/output/single_nuclei

for type in single_cell single_nuclei; do
    if [[ "$type" == "single_cell" ]]; then
        list="accession_lists/SRR_Acc_List_Joglekar_SC.txt"
    else
        list="accession_lists/SRR_Acc_List_Joglekar_SN.txt"
    fi

    input="joglekar/input/$type"

    while IFS= read -r acc || [[ -n "$acc" ]]; do
        [[ -z "$acc" ]] && continue
        archive="$(basename "$acc")"
        dir="$input/${archive%.fastq.tar}"
        mkdir -p "$dir"

        wget -c -P "$input" "$acc"
        tar -xf "$input/$archive" -C "$dir"
        rm "$input/$archive"

        while IFS= read -r -d '' file; do
            subsample "$file"
        done < <(find "$dir" -type f \
            \( -name "*.fastq.gz" -o -name "*.fastq" -o -name "*.fq.gz" -o -name "*.fq" \) \
            ! -name "*_subsample.fastq.gz" -print0)
    done < "$list"
done

for input in gupta/input singh/input hardwick/input \
             joglekar/input/single_cell joglekar/input/single_nuclei; do

    output="${input/\/input/\/output}"
    ref="references/hg38.fa"

    if [[ "$input" == "joglekar/input/single_cell" ]]; then
        ref="references/mm10.fa"
    fi

    while IFS= read -r -d '' file; do
        relative="${file#"$input"/}"
        outfile="$output/${relative%_subsample.fastq.gz}.tsv"
        mkdir -p "$(dirname "$outfile")"

        readsaber -refseq "$ref" \
            -polyT 0 -addsequences 0 -keepintermediate 0 \
            annotations/readsaber/10x.fa \
            "$outfile" \
            "$file"

    done < <(find "$input" -type f -name "*_subsample.fastq.gz" -print0)
done
