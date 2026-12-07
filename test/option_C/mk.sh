#!/bin/bash
# usage: mk.sh fixture_index decoy_len  -> builds d<i>_<len>.bam with extra contig named without 'chr'
i=$1; len=$2
V=~/src/VarDictJava; B=$V/src/test/resources/com/astrazeneca/vardict/integrationtests
fx=$(python3 -c "
import json;d=json.load(open('/mnt/processed/wolffjoa/vardict_bench/rust/out/fixtures/results.json'));print(d[$i]['fixture'])")
bam=$(sed -n 1p "$V/testdata/integrationtestcases/$fx" | cut -d, -f3 | tr -d ' ')
chr=$(cut -f1 /mnt/processed/wolffjoa/vardict_bench/rust/out/fixtures/bed_$i.bed | head -1)
short=${chr#chr}
samtools view -H $B/$bam | grep -v '^@SQ' > h.txt
samtools view -H $B/$bam | grep "^@SQ.*SN:$chr\b" >> h.txt
printf "@SQ\tSN:%s\tLN:%s\n" $short $len >> h.txt
samtools view -H $B/$bam | grep '^@RG\|^@PG' > /dev/null
(cat h.txt; samtools view $B/$bam $chr) | samtools view -b -o d${i}_$len.bam -
samtools index d${i}_$len.bam
echo d${i}_$len.bam
