#!/bin/sh
# the next line restarts using tclsh \
exec cg source "$0" "$@"
# you can also use 
# cg sh
# and run  manually part by part in the cg shell

## ReadSABER application in short-read sequencing and general QC

# Download data
# =============

# already in subdirectory input
# SraRunTable.tsv: tsv table with sra sequences to download
# sample_mapping.tsv: correct donor to sample mapping obtained from authors (donor to sample mappings in GEO were incorrect)
# table1.tsv: table1 from supplementary in tsv format, has pct_read_loss per sample; donor field has been added
# table5.tsv: table5 from supplementary in tsv format, has dimers_pct per sample; donor field has been added
# refs.fa: elements reference database
# rRNA.fa: fasta file with rRNA sequences

# download the SRA data listed in shortread_dimers/input/SraRunTable.tsv
# in separate samples directories

catch {close $f}
set f [open shortread_dimers/input/SraRunTable.tsv]
set header [tsv_open $f]
set poss [list_cor $header {Run subject}]
set runs {}
while 1 {
	if {[gets $f line] == -1} break
	foreach {run subject} [list_sub [split $line \t] $poss] break
	regsub { } $subject _ subject
	lappend runs $run
	mkdir shortread_dimers/samples/$subject/fastq
	exec wget -nc \
		-P shortread_dimers/samples/$subject/fastq/ \
		ftp://ftp.sra.ebi.ac.uk/vol1/fastq/[string range $run 0 5]/0[string range $run end-1 end]/$run/$run*.fastq.gz \
		>@ stdout 2>@ stderr
}
close $f

# run analysis
# ============

# run readsaber on all samples
# ----------------------------
set readsaber readsaber-0.2.0
foreach sampledir [bsort [glob shortread_dimers/samples/*]] {
	putsvars sampledir
	set sample [file tail $sampledir]
	catch_exec $readsaber -stack 1 -v 2 -d sge \
		-addsequences 1 -keepintermediate 1 \
		-refalimethod bwa_short \
		-refminsize 17 \
		-polyT 10 \
		-ignoreN 4 \
		-refseq shortread_dimers/input/rRNA.fa \
		-refseqannot rRNA \
		-refseq references/hg38.fa \
		-refseqannot transcript \
		shortread_dimers/input/refs.fa \
		$sampledir/readsaber-$sample.tsv \
		{*}[glob $sampledir/fastq/*.fastq.gz] \
		>& $sampledir/startup_readsaber.txt
}

# combine info on all samples
# ---------------------------
mkdir shortread_dimers/output
cg cat -n donor {*}[bsort [glob shortread_dimers/samples/*/readsaber*_summary*.tsv]] \
	| cg select -f {donor=regextract($donor,{(donor_[0-9]+)}) * file=$donor} \
	> shortread_dimers/output/readsaber_allsamples.tsv

# combine with info from paper
# ----------------------------
# generates shortread_dimers/output/overview-shortread_dimers.tsv
# pct_Ad3 start vs Maqueda dimers

# extract primer/dimer based on starting with Ad3 (pct_Ad3)
cg select -g donor -q {$schema regexp {^\+ Ad3}} -gc sum(percent) shortread_dimers/output/readsaber_allsamples.tsv \
	| cg select -f {donor pct_Ad3=format("%2f",$sum_percent)} > shortread_dimers/output/temp.tsv
# join with table5
cg tsvjoin -stack 1 -idfields donor -idfields2 donor \
	shortread_dimers/input/table5.tsv \
	shortread_dimers/output/temp.tsv \
	shortread_dimers/output/overview-shortread_dimers.tsv
file delete shortread_dimers/output/temp.tsv

# quantify expected
# -----------------
# generates shortread_dimers/output/expected-shortread_dimers.tsv
# expected loss (readsaber) vs. read loss (Maqueda table5)

cg select -g donor -q {$schema regexp {^. transcript} or $schema regexp {^. N . transcript}} -gc sum(percent) shortread_dimers/output/readsaber_allsamples.tsv \
	| cg select -f {donor expected=format("%2f",$sum_percent) expected_loss=format("%2f",100-$sum_percent)} > shortread_dimers/output/temp.tsv
cg select -g donor -q {$schema regexp {^. transcript} or $schema regexp {^. N . transcript} or $schema regexp {^. rRNA} or $schema regexp {^. N . rRNA}} -gc sum(percent) shortread_dimers/output/readsaber_allsamples.tsv \
	| cg select -f {donor expectedwrRNA=format("%2f",$sum_percent) expectedwrRNA_loss=format("%2f",100-$sum_percent)} > shortread_dimers/output/temp2.tsv
cg tsvjoin -stack 1 -idfields donor -idfields2 donor \
	shortread_dimers/input/table5.tsv \
	shortread_dimers/output/temp.tsv \
	shortread_dimers/output/expected-shortread_dimers.tsv.temp
cg tsvjoin -stack 1 -idfields donor -idfields2 donor \
	shortread_dimers/output/expected-shortread_dimers.tsv.temp \
	shortread_dimers/output/temp2.tsv \
	shortread_dimers/output/expected-shortread_dimers.tsv
rm shortread_dimers/output/expected-shortread_dimers.tsv.temp shortread_dimers/output/temp.tsv shortread_dimers/output/temp2.tsv


