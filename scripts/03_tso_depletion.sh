#!/usr/bin/env bash

source scripts/common.sh

## ReadSABER confirms TSO-TSO depletion in experimental long-read techniques that use artifact removal strategies

### data from Byrne et al.

mkdir -p byrne/input byrne/output

while IFS= read -r acc || [[ -n "$acc" ]]; do
    [[ -z "$acc" ]] && continue
    fastq-dump --gzip -O byrne/input "$acc"
    subsample "byrne/input/${acc}.fastq.gz"
done < accession_lists/SRR_Acc_List_Byrne.txt

for acc in SRR{25278597..25278603}; do
    readsaber -refseq references/hg38.fa \
        -polyT 0 -addsequences 0 -keepintermediate 0 \
        annotations/readsaber/10x.fa \
        "byrne/output/${acc}.tsv" \
        "byrne/input/${acc}_subsample.fastq.gz"
done

### data from Shi et al.

mkdir -p shi/input shi/output

for acc in CRR183523 CRR183524 CRR183525 CRR183528 CRR183529; do
    wget -c -P shi/input \
        "https://download.cncb.ac.cn/gsa2/CRA003228/${acc}/${acc}.bam"

    bedtools bamtofastq -i "shi/input/${acc}.bam" -fq /dev/stdout |
        seqtk sample -s100 - 10000 | gzip > "shi/input/${acc}_subsample.fastq.gz.tmp"
    mv "shi/input/${acc}_subsample.fastq.gz.tmp" "shi/input/${acc}_subsample.fastq.gz"
    rm "shi/input/${acc}.bam"

    readsaber -refseq references/GCA_011100615.1_Macaca_fascicularis_6.0_genomic.fna \
        -polyT 0 -addsequences 0 -keepintermediate 0 \
        annotations/readsaber/10x.fa \
        "shi/output/${acc}.tsv" \
        "shi/input/${acc}_subsample.fastq.gz"
done

