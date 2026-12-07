#!/bin/bash
# -Z downsampling check against VarDictJava on a region with >6000 reads. Prints the summed depth
# ("-p" pileup column 8) and row count; expected retained fraction is 1-Z (Java drops a read when
# nextDouble() <= Z). cpp is run with --seed (reproducible at -th 1), Java is non-reproducible.
D=/mnt/processed/wolffjoa/vardict_bench/rust/data
C=${C:-$(dirname $0)/../../build/vardictcpp}; J=~/miniconda3/envs/vardict/bin/vardict-java
a="-N s -G $D/ref/GRCh38_GIABv3.fasta -b $D/hg002/HG002.chr20.bam -R chr20:10000981-10021759 -p -f 0 -th 1 -k 0 -U"
dep(){ awk -F'\t' '{s+=$8;n++} END{print s, n}'; }
echo "no -Z: cpp $($C $a | dep) | java $($J $a | dep)"
for z in 0.5 0.3 0 1; do
  echo "-Z $z: cpp(--seed 7) $($C $a -Z $z --seed 7 | dep) | cpp(--seed 7 again) $($C $a -Z $z --seed 7 | dep) | cpp(--seed 8) $($C $a -Z $z --seed 8 | dep) | java $($J $a -Z $z | dep) | java $($J $a -Z $z | dep)"
done
