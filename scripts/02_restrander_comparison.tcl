#!/bin/sh
# the next line restarts using tclsh \
exec cg source "$0" "$@"
# you can also use 
# cg sh
# and run  manually part by part in the cg shell

## ReadSABER improves artifact detection over existing tools for the detection of specific artifacts 

# Download data
# -------------

exec mkdir -p restrander_comparison/input restrander_comparison/input/sc_ont restrander_comparison/output/sc_ont restrander_comparison/output/PCB111

# download sc_ont data using fasterq-dump
exec fasterq-dump SRR12282455 -O restrander_comparison/input
# split in multiple smaller compressed fastqs
cg fastq_split -stack 1 -v 2 -d 8 -parts 32 -threads 8 \
	restrander_comparison/input/SRR12282455.fastq \
	restrander_comparison/input/sc_ont/sc_ont.tar.gz

# download PCB111 data using wget
exec wget -c -O restrander_comparison/input/PCB111.fastq.gz \
	ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR109/ERR10967606/barcode01.fq.gz

# Run readSABER
# -------------

exec readsaber \
	-d 16
	-refseq references/mm10.fa \
	-polyT 0 -addsequences 0 -keepintermediate 0 \
	annotations/readsaber/10x.fa \
	restrander_comparison/output/readsaber/sc_ont.tsv \
	restrander_comparison/input/sc_ont

exec readsaber \
	-d 16 \
	-refseq references/hg38.fa \
	-polyT 0 -addsequences 0 -keepintermediate 0 \
	annotations/readsaber/PCB111.fa \
	restrander_comparison/output/readsaber/PCB111.tsv \
	restrander_comparison/input/PCB111.fastq.gz

# Run restrander
# --------------

exec restrander restrander_comparison/input/SRR12282455.fastq \
	restrander_comparison/output/restrander/sc_ont_restrander.fastq.gz \
	annotations/restrander/10X-3prime.json \
	> restrander_comparison/output/restrander/sc_ont_stats.json

exec restrander restrander_comparison/input/PCB111.fastq.gz \
	restrander_comparison/output/restrander/PCB111_restrander.fastq.gz \
	annotations/restrander/PCB111.json \
	> restrander_comparison/output/restrander/PCB111_stats.json

# procs
# -----

proc shuffle {s} {
	# Fisher-Yates shuffle of the characters of s
	set l [split $s ""]
	for {set i [expr {[llength $l] - 1}]} {$i > 0} {incr i -1} {
		set j [expr {int(rand() * ($i + 1))}]
		set tmp [lindex $l $i]
		lset l $i [lindex $l $j]
		lset l $j $tmp
	}
	return [join $l ""]
}

proc create_shuffled_fa {out tso rtp {seed 8}} {
	expr {srand($seed)}
	set shuf [shuffle $tso]
	set f [open $out w]
	puts $f ">TSO\n$tso"
	puts $f ">SHUF\n$shuf"
	puts $f ">RTP\n$rtp"
	close $f
}

# Settings
# --------

# settings for the 2 data sets
set todofields {dataset fastq tso rtp minaliscore readsaberdir restranderdir}
set todo {
	{sc_ont restrander_comparison/input/sc_ont/*.fastq.gz
		AAGCAGTGGTATCAACGCAGAGTAC CTACACGACGCTCTTCCGATCT 23
		restrander_comparison/output/sc_ont/readsaber
		restrander_comparison/output/sc_ont/restrander
	}
	{PCB111 restrander_comparison/input/barcode01.fq.gz
		TTTCTGTTGGTGCTGATATTGCTTT CTTGCCTGTCGCTCTATCTTCAGAGGAG 21
		restrander_comparison/output/PCB111/readsaber
		restrander_comparison/output/PCB111/restrander
	}
}

# fdpmap
# -----

list_foreach $todofields $todo {
	putsvars dataset
	if {[file exists restrander_comparison/$dataset/annot_rtp-$dataset.tsv] && [file exists restrander_comparison/$dataset/annot_tso-$dataset.tsv]} {
		puts "$dataset already done, skipping"
		continue
	}
	mkdir restrander_comparison/$dataset
	create_shuffled_fa restrander_comparison/$dataset/tso-$dataset.fa $tso $rtp 8
	set workdir [shadow_workdir restrander_comparison/$dataset/fdpmap-$dataset.sam.zst]
	set fastqs [bsort [glob $fastq]]
	job_init -d 8 -logfile benchmark_rs-$dataset
	logverbose 2
	set perfq {}
	foreach fq $fastqs {
		set root [file_rootname $fq]
		lappend perfq $workdir/fdpmap-$dataset-$root.sam.zst
		job fdpmap-[file_rootname $fq] -cores 2 -deps {
			$fq
			restrander_comparison/$dataset/tso-$dataset.fa
		} -targets {
			$workdir/fdpmap-$dataset-$root.sam.zst
		} -vars {
			fq dataset workdir root
		} -code {
			exec fdpmap -t 2 -s 14 restrander_comparison/$dataset/tso-$dataset.fa $fq \
				| cg zst -c 1 > $workdir/fdpmap-$dataset-$root.sam.zst.temp
			file rename -force $workdir/fdpmap-$dataset-$root.sam.zst.temp $workdir/fdpmap-$dataset-$root.sam.zst
		}
	}
	job fdpmap_merge-[file_rootname $fq] -deps $perfq -targets {
		restrander_comparison/$dataset/fdpmap-$dataset.sam.zst
		restrander_comparison/$dataset/fdpmap-$dataset.tsv.zst
	} -vars {
		perfq dataset workdir root
	} -code {
		cg samcat -checkheaders 0 {*}$perfq | cg zst > restrander_comparison/$dataset/fdpmap-$dataset.sam.zst.temp
		file rename -force restrander_comparison/$dataset/fdpmap-$dataset.sam.zst.temp restrander_comparison/$dataset/fdpmap-$dataset.sam.zst
		cg sam2tsv -fields {AS ql} restrander_comparison/$dataset/fdpmap-$dataset.sam.zst | cg select -f {
			qname
			{rstart=if($strand eq "+",$qstart,$ql - $qend)}
			{rend=if($strand eq "+",$qend,$ql - $qstart)}
			{region="${rstart}-$rend"}
			{size=$qend - $qstart}
			strand chromosome AS ql begin end mapquality cigar *
		} | cg zst > restrander_comparison/$dataset/fdpmap-$dataset.tsv.zst.temp
		file rename -force restrander_comparison/$dataset/fdpmap-$dataset.tsv.zst.temp restrander_comparison/$dataset/fdpmap-$dataset.tsv.zst
	}
	job_wait
	rm $workdir

	# fraction random hits per AS
	cg select -overwrite 1 -g AS -s -AS \
		-q {$chromosome in "TSO SHUF"} \
		-gc {chromosome * count,gpercent,avg(size)} \
		restrander_comparison/$dataset/fdpmap-$dataset.tsv.zst \
		restrander_comparison/$dataset/fdpmap_fdr-$dataset.tsv.temp
	# determine cut-off based on FDR (calculate with target-decoy approach)
	#   Elias & Gygi. Target-decoy search strategy for increased confidence in large-scale protein identifications by mass spectrometry. Nat Methods. 2007 Mar;4(3):207-14. doi: 10.1038/nmeth1019
	#   SHUF is the decoy sequence: a randomly shuffled version of the TSO sequence: 
	#   It has the same length and base composition as the TSO and was searched with identical settings.
	catch {close $f}
	set f [open restrander_comparison/$dataset/fdpmap_fdr-$dataset.tsv.temp]
	set header [tsv_open $f]
	set poss [list_cor $header {AS count-SHUF count-TSO}]
	unset -nocomplain resulta
	set curshuf 0
	set curtso 0
	while 1 {
		if {[gets $f line] == -1} break
		foreach {as shuf tso} [list_sub [split $line \t] $poss] break
		incr curshuf $shuf
		incr curtso $tso
		set localfdr [min [expr {100.0*$shuf/$tso}] 100.0]
		set fdr [min [expr {100.0*$curshuf/$curtso}] 100.0]
		set resulta($as) $line\t$fdr\t$localfdr
	}
	close $f
	set o [open restrander_comparison/$dataset/fdpmap_fdr-$dataset.tsv w]
	puts $o [join $header]\tfdr_pct\tlocalfdr_pct
	foreach as [bsort [array names resulta]] {
		puts $o $resulta($as)
	}
	close $o
	puts [exec head -18 restrander_comparison/$dataset/fdpmap_fdr-$dataset.tsv]

	# PCB111
	#	AS count-SHUF gpercent-SHUF avg_size-SHUF count-TSO gpercent-TSO avg_size-TSO   fdr_pct localfdr_pct
	#	14	15369683	59.2343	7.537491306750228	10577575	40.7657	8.184773920299069	82.48332981850143	100.0
	#	15	2156972	40.7972	11.142559569618966	3130093	59.2028	11.73399640202322	39.723925837548876	68.91079594120686
	#	16	2396725	44.7238	8.915563529399508	2962220	55.2762	9.430735731985319	32.362445673825064	80.90975687153554
	#	17	690691	44.1565	12.425638961561782	873498	55.8435	12.37522810584575	17.141472421053166	79.07184675866459
	#	18	650218	43.9347	10.889295590094628	829747	56.0653	11.366749141605874	10.832530760372668	78.3634047486764
	#	19	104027	22.7603	13.30734328587782	353027	77.2397	13.331266447042378	3.5975038087046993	29.46715123772403
	#	20	102348	29.0663	11.653935592292811	249771	70.9337	12.480556189469795	2.3619768682089664	40.9767346889751
	#	21	19339	21.528	14.782667149283862	70493	78.472	16.053012355836902	1.011528906416599	27.4339296100322
	#	22	24598	22.9147	12.828156760712293	82748	77.0853	13.298835017160387	0.7481332023280032	29.726398221105043
	#	23	7021	14.078	15.754593362768833	42851	85.922	16.887563884156865	0.40502409597179456	16.384681804391963
	#	24	3342	5.3779	14.457510472770807	58801	94.6221	15.435808914814404	0.3064411378907376	5.683576809918199
	#	25	16051	40.6087	15.211326397109215	23475	59.3913	19.520766773162936	0.26053176765497305	68.37486687965921
	#	26	1301	2.752	19.07763259031513	45974	97.248	15.709596728585726	0.02756573707094812	2.829860355853308
	#	27	340	2.1728	19.63529411764707	15308	97.8272	21.26985889730862	0.00866871557357488	2.221060883198328
	#	28	125	0.3795	19.144	32809	99.6205	19.574598433356638	0.003689922439594426	0.3809930202078698
	#	29	47	0.3177	18.872340425531913	14747	99.6823	21.163219637892464	0.0018612890578952484	0.3187088899437174
	#	30	36	0.0971	19.000000000000004	37023	99.9029	19.034465062258725	0.0011695464898430809	0.09723685276719876
	# -> 21
	# sc_ont
	#	AS count-SHUF gpercent-SHUF avg_size-SHUF count-TSO gpercent-TSO avg_size-TSO   fdr_pct localfdr_pct
	#	14      117660497       58.0803 7.933955276424202       84921823        41.9197 7.842351417729338       100.0   100.0
	#	15      30360144        61.1427 10.926387239796023      19294387        38.8573 10.950358153385462      87.36807996158915     100.0
	#	16      30813592        59.3705 9.356557164773116       21086886        40.6295 9.197608267054488       70.2274753423552      100.0
	#	17      9215042 63.2623 12.026324133955573      5351365 36.7377 12.385492673363972      42.485192884888576      100.0
	#	18      8545046 57.9279 10.541716802929992      6206126 42.0721 10.51253229470524       29.22277279271069       100.0
	#	19      2656386 56.9756 13.141918380838447      2005940 43.0244 13.890914982501572      14.631552967859122      100.0
	#	20      2211945 50.4325 11.797345322781544      2174003 49.5675 12.377649892847188      9.276884499273741       100.0
	#	21      850300  41.5259 14.037914853581084      1197337 58.4741 15.622451323227706      4.485242868779187       71.01592951691963
	#	22      567997  29.3626 12.903091037453112      1366424 70.6374 14.288095056878053      2.5307042523349303      41.568136976516804
	#	23      217767  19.0538 15.418098242617074      925137  80.9462 17.18824239004678       1.1765044877077377      23.5388920776058
	#	24      136077  9.7048  14.286705321252002      1266092 90.2952 15.309297428623076      0.6386533849765511      10.74779715850033
	#	25      51320   5.4792  16.440471551052326      885319  94.5208 18.467548985167888      0.2945783618524691      5.796780595468978
	#	26      33017   1.8895  15.098070690856252      1714348 98.1105 15.952677636045829      0.16043445492876543     1.925921691511875
	#	27      12150   1.1476  17.22683127572013       1046570 98.8524 19.335959372044385      0.07295602603132977     1.1609352456118558
	#	28      7321    0.4356  16.45144105996444       1673340 99.5644 16.88707973275078       0.039019616924642606    0.43750821709873666
	#	29      2790    0.2857  17.767383512544843      973874  99.7143 20.592422633728663      0.018102818361948082    0.2864846992526754
	#	30      2022    0.1342  16.93471810089023       1505166 99.8658 18.644587374414705      0.009645644705055535    0.13433734219348564
	# -> 23
}

# Make fdpmap annotation files
list_foreach $todofields $todo {

	# make TSO annotations 
	# filter based on the cutoffs determined in previous step (-q)
	# group on qname (-g)
	# list alignment scores (AS), sizes and regions of TSO matches in $qname
	cg select -s qname -overwrite 1 \
		-q "\$chromosome eq \"TSO\" and \$AS >= $minaliscore" \
		-g qname -gc {list(AS),list(size),list(region)} \
		restrander_comparison/$dataset/fdpmap-$dataset.tsv.zst \
		| cg zst > restrander_comparison/$dataset/annot_tso-$dataset.tsv.zst.temp
	file rename -force restrander_comparison/$dataset/annot_tso-$dataset.tsv.zst.temp restrander_comparison/$dataset/annot_tso-$dataset.tsv.zst

	# Make RTP annotations, cutoff was not checked -> default to using 19
	cg select -s qname -overwrite 1 \
		-q "\$chromosome eq \"RTP\" and \$AS >= 19" \
		-g qname \
		-gc {list(AS),list(size),list(region)} \
		restrander_comparison/$dataset/fdpmap-$dataset.tsv.zst \
		| cg zst > restrander_comparison/$dataset/annot_rtp-$dataset.tsv.zst.temp
	file rename -force $dataset/annot_rtp-$dataset.tsv.zst.temp $dataset/annot_rtp-$dataset.tsv.zst
}

# Make comparison files
# ---------------------

# make compar files: combine results from readsaber, restrander and fdpmap
list_foreach $todofields $todo {
	# make readsaber part of compar
	# - unify read names (remove @), add readsaber call in 5 categories
	# - sort on readname
	cg select -overwrite 1 \
		-f {
			{rname=regsub($rname,"^@","")}
			{readsaber=if(
				$schema regexp "transcript .* transcript","complex_concat",
				$schema regexp "TSO .* TSO .* TSO","complex_multi",
				$shortschema regexp {\+ TSO.* - TSO} or $shortschema regexp {- TSO.* \+ TSO},"TSO-TSO",
				$shortschema regexp "RTP .* RTP","RTP-RTP",
				$shortschema regexp "transcript","known",
				"unknown")
			}
			*
		} \
		-s rname \
		$readsaberdir/${dataset}.tsv restrander_comparison/$dataset/readsaber-$dataset.tsv.zst

	# make restrander part of compar
	# - convert fastq to tsv
	# - extract readname and artefact calls into fields rname and restrander
	# - sort on readname
	# make version with unstranded
	cg fastq2tsv $restranderdir/${dataset}_restrander-unknowns.fastq.gz \
		| cg select \
		-f {
			{rname=regsub(lindex($name,0),"^@","")}
			{artefact=regextract($name,"artefact=(\[^ \]\+\)")}
			{restrander=if($artefact ne "",$artefact,"unstranded")}
		} \
		| cg select -s rname \
		| cg zst > restrander_comparison/$dataset/restrander-$dataset.tsv.zst

	# join readSABER and restrander results on rname
	cg tsvjoin -idfields rname restrander_comparison/$dataset/readsaber-$dataset.tsv.zst restrander_comparison/$dataset/restrander-$dataset.tsv.zst \
		| cg zst > restrander_comparison/$dataset/compar-$dataset.tsv.temp.zst

	# join the fdp results to the initial comparison
	cg tsvjoin -type left -idfields rname -idfields2 qname -pre2 dp_tso- \
		restrander_comparison/$dataset/compar-$dataset.tsv.temp.zst \
		restrander_comparison/$dataset/annot_tso-$dataset.tsv.zst \
		| cg zst > restrander_comparison/$dataset/compar-$dataset.tsv.temp2.zst
	cg tsvjoin -type left -idfields rname -idfields2 qname -pre2 dp_rtp- \
		restrander_comparison/$dataset/compar-$dataset.tsv.temp2.zst \
		restrander_comparison/$dataset/annot_rtp-$dataset.tsv.zst \
		| cg zst > restrander_comparison/$dataset/compar-$dataset.tsv.temp3.zst
	file rename restrander_comparison/$dataset/compar-$dataset.tsv.temp3.zst restrander_comparison/output/$dataset/compar-$dataset.tsv.zst
	file delete restrander_comparison/$dataset/compar-$dataset.tsv.temp.zst restrander_comparison/$dataset/compar-$dataset.tsv.temp2.zst
}

# analyse compar files
list_foreach $todofields $todo {
	set comparfile restrander_comparison/output/$dataset/compar-$dataset.tsv.zst
	# make overview table comparing readsaber restrander and fdpmap
	# simplify calls for comparison (TSO-TSO vs other)
	set fields [list \
		"dataset=\"$dataset\"" \
		{readsaber_tso=if($readsaber eq "TSO-TSO", "TSO-TSO", "other")} \
		{restrander_tso=if($restrander eq "TSO-TSO", "TSO-TSO", "other")} \
		{restrander_wunstranded=$restrander} \
		{restrander=if($restrander eq "unstranded", "", $restrander)} \
		{fdpmap_tso=if(llength($dp_tso-list_AS) >= 2, "2tso", "0or1tso")} \
	]
	# group on dataset (same for all, but nice if it is in there) and simplified calls (readsaber_tso restrander_tso fdpmap_tso)
	# filter out complex
	# Add aggregates count and percent
	cg select -overwrite 1 \
		-q {$readsaber ni "complex_concat complex_multi"} \
		-f $fields \
		-g {dataset * readsaber_tso * restrander_tso * fdpmap_tso *} -gc {count,percent} \
		restrander_comparison/output/$dataset/compar-$dataset.tsv.zst \
		restrander_comparison/output/$dataset/overview_tso-$dataset.tsv
	exec cat restrander_comparison/output/$dataset/overview_tso-$dataset.tsv

# sc_ont
#	dataset readsaber_tso   restrander_tso  fdpmap_tso      count   percent
#	sc_ont  other   other   0or1tso 36444180        84.6484
#	sc_ont  other   other   2tso    731489  1.699
#	sc_ont  other   TSO-TSO 0or1tso 1679753 3.9015
#	sc_ont  other   TSO-TSO 2tso    533028  1.2381
#	sc_ont  TSO-TSO other   0or1tso 2697    0.0063
#	sc_ont  TSO-TSO other   2tso    1000329 2.3235
#	sc_ont  TSO-TSO TSO-TSO 0or1tso 1721    0.004
#	sc_ont  TSO-TSO TSO-TSO 2tso    2660375 6.1792


# PCB111
#	dataset readsaber_tso   restrander_tso  fdpmap_tso      count   percent
#	PCB111  other   other   0or1tso 6487886 93.7256
#	PCB111  other   other   2tso    173358  2.5044
#	PCB111  other   TSO-TSO 0or1tso 89071   1.2867
#	PCB111  other   TSO-TSO 2tso    10286   0.1486
#	PCB111  TSO-TSO other   0or1tso 19      0.0003
#	PCB111  TSO-TSO other   2tso    15412   0.2226
#	PCB111  TSO-TSO TSO-TSO 0or1tso 10      0.0001
#	PCB111  TSO-TSO TSO-TSO 2tso    146171  2.1116
	
	# group on dataset (same for all, but nice if it is in there) and full calls (readsaber restrander fdpmap)
	# Add aggregates count and percent
	cg select -overwrite 1 \
		-f $fields \
		-g {dataset * readsaber * restrander * fdpmap_tso *} -gc {count,percent} \
		restrander_comparison/output/$dataset/compar-$dataset.tsv.zst \
		restrander_comparison/output/$dataset/overview_full-$dataset.tsv
	puts [exec cat restrander_comparison/output/$dataset/overview_full-$dataset.tsv]

#	dataset readsaber       restrander      fdpmap_tso      count   percent
#	sc_ont  complex_concat          0or1tso 222491  0.4989
#	sc_ont  complex_concat          2tso    686631  1.5398
#	sc_ont  complex_concat  RTP-RTP 0or1tso 18790   0.0421
#	sc_ont  complex_concat  RTP-RTP 2tso    54055   0.1212
#	sc_ont  complex_concat  TSO-TSO 0or1tso 28131   0.0631
#	sc_ont  complex_concat  TSO-TSO 2tso    233885  0.5245
#	sc_ont  complex_multi           2tso    185859  0.4168
#	sc_ont  complex_multi   RTP-RTP 2tso    7116    0.016
#	sc_ont  complex_multi   TSO-TSO 2tso    101352  0.2273
#	sc_ont  known           0or1tso 15395042        34.5243
#	sc_ont  known           2tso    265835  0.5962
#	sc_ont  known   RTP-RTP 0or1tso 717246  1.6085
#	sc_ont  known   RTP-RTP 2tso    13638   0.0306
#	sc_ont  known   TSO-TSO 0or1tso 729762  1.6365
#	sc_ont  known   TSO-TSO 2tso    259447  0.5818
#	sc_ont  RTP-RTP         0or1tso 180569  0.4049
#	sc_ont  RTP-RTP         2tso    245273  0.55
#	sc_ont  RTP-RTP RTP-RTP 0or1tso 29980   0.0672
#	sc_ont  RTP-RTP RTP-RTP 2tso    19192   0.043
#	sc_ont  RTP-RTP TSO-TSO 0or1tso 21685   0.0486
#	sc_ont  RTP-RTP TSO-TSO 2tso    18245   0.0409
#	sc_ont  TSO-TSO         0or1tso 2665    0.006
#	sc_ont  TSO-TSO         2tso    969658  2.1745
#	sc_ont  TSO-TSO RTP-RTP 0or1tso 32      0.0001
#	sc_ont  TSO-TSO RTP-RTP 2tso    30671   0.0688
#	sc_ont  TSO-TSO TSO-TSO 0or1tso 1721    0.0039
#	sc_ont  TSO-TSO TSO-TSO 2tso    2660375 5.9661
#	sc_ont  unknown         0or1tso 19463382        43.6478
#	sc_ont  unknown         2tso    179791  0.4032
#	sc_ont  unknown RTP-RTP 0or1tso 657961  1.4755
#	sc_ont  unknown RTP-RTP 2tso    7760    0.0174
#	sc_ont  unknown TSO-TSO 0or1tso 928306  2.0818
#	sc_ont  unknown TSO-TSO 2tso    255336  0.5726

#	dataset readsaber       restrander      fdpmap_tso      count   percent
#	PCB111  complex_concat          0or1tso 18629   0.2665
#	PCB111  complex_concat          2tso    39565   0.566
#	PCB111  complex_concat  RTP-RTP 0or1tso 187     0.0027
#	PCB111  complex_concat  RTP-RTP 2tso    1429    0.0204
#	PCB111  complex_concat  TSO-TSO 0or1tso 861     0.0123
#	PCB111  complex_concat  TSO-TSO 2tso    6841    0.0979
#	PCB111  complex_multi           2tso    88      0.0013
#	PCB111  complex_multi   RTP-RTP 2tso    3       0
#	PCB111  complex_multi   TSO-TSO 2tso    213     0.003
#	PCB111  known           0or1tso 6154014 88.0399
#	PCB111  known           2tso    170270  2.4359
#	PCB111  known   RTP-RTP 0or1tso 1127    0.0161
#	PCB111  known   RTP-RTP 2tso    41      0.0006
#	PCB111  known   TSO-TSO 0or1tso 88274   1.2629
#	PCB111  known   TSO-TSO 2tso    10182   0.1457
#	PCB111  RTP-RTP         0or1tso 1485    0.0212
#	PCB111  RTP-RTP         2tso    1248    0.0179
#	PCB111  RTP-RTP RTP-RTP 0or1tso 5881    0.0841
#	PCB111  RTP-RTP RTP-RTP 2tso    53      0.0008
#	PCB111  RTP-RTP TSO-TSO 0or1tso 108     0.0015
#	PCB111  RTP-RTP TSO-TSO 2tso    79      0.0011
#	PCB111  TSO-TSO         0or1tso 19      0.0003
#	PCB111  TSO-TSO         2tso    15095   0.216
#	PCB111  TSO-TSO RTP-RTP 2tso    317     0.0045
#	PCB111  TSO-TSO TSO-TSO 0or1tso 10      0.0001
#	PCB111  TSO-TSO TSO-TSO 2tso    146171  2.0911
#	PCB111  unknown         0or1tso 316632  4.5298
#	PCB111  unknown         2tso    1719    0.0246
#	PCB111  unknown RTP-RTP 0or1tso 8747    0.1251
#	PCB111  unknown RTP-RTP 2tso    27      0.0004
#	PCB111  unknown TSO-TSO 0or1tso 689     0.0099
#	PCB111  unknown TSO-TSO 2tso    25      0.0004

	# group on dataset (same for all, but nice if it is in there) and full calls including the unstranded calls for restrander
	# Add aggregates count and percent
	cg select -overwrite 1 \
		-f $fields \
		-g {dataset * readsaber * restrander_wunstranded * fdpmap_tso *} -gc {count,percent} \
		restrander_comparison/output/$dataset/compar-$dataset.tsv.zst \
		restrander_comparison/output/$dataset/overview_full_wunstranded-$dataset.tsv
	puts [exec cat restrander_comparison/output/$dataset/overview_full_wunstranded-$dataset.tsv]

}

# 

# per read info:
# restrander_comparison/output/sc_ont/compar-sc_ont.tsv.zst
# restrander_comparison/output/PCB111/compar-PCB111.tsv.zst

# overview:
# restrander_comparison/output/sc_ont/overview_tso-sc_ont.tsv
# restrander_comparison/output/PCB111/overview_tso-PCB111.tsv
# restrander_comparison/output/sc_ont/overview_full-sc_ont.tsv
# restrander_comparison/output/PCB111/overview_full-PCB111.tsv
# restrander_comparison/output/sc_ont/overview_full_wunstranded-sc_ont.tsv
# restrander_comparison/output/PCB111/overview_full_wunstranded-PCB111.tsv
