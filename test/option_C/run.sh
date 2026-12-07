#!/bin/bash
# usage: run.sh i len [extra flags]  ; compares java vs cpp with and without -C
i=$1; len=$2; shift 2
F=/mnt/processed/wolffjoa/vardict_bench/rust/out/fixtures
V=~/src/VarDictJava
CPP=${CPP:-~/src/vardictcpp-wt/J_opts/build/vardictcpp}
JAVA=~/miniconda3/envs/vardict/bin/vardict-java
fx=$(python3 -c "
import json;d=json.load(open('$F/results.json'));print(d[$i]['fixture'],'\t',d[$i]['flags'])")
fl=$(echo "$fx"|cut -f2|sed 's/^ *//'); fx=$(echo "$fx"|cut -f1|sed 's/ *$//')
fa=$(sed -n 1p "$V/testdata/integrationtestcases/$fx" | cut -d, -f2 | tr -d ' ')
bam=d${i}_$len.bam; [ -f $bam ] || ./mk.sh $i $len >/dev/null 2>&1
for C in "" "-C"; do
  a="-N s -z -c 1 -S 2 -E 3 -g 4 -G $F/fastas/$fa -b $PWD/$bam $fl $C $* $F/bed_$i.bed"
  $JAVA -th 1 $a > j$C.out 2> j$C.err; jr=$?
  $CPP -th 1 $a > c$C.out 2> c$C.err; cr=$?
  echo "fixture $i len $len flag[$C]: java rc=$jr rows=$(wc -l <j$C.out) cpp rc=$cr rows=$(wc -l <c$C.out) $(cmp -s <(sort j$C.out) <(sort c$C.out) && echo SAME || echo DIFF)"
done
echo "java -C vs java: $(cmp -s <(sort j.out) <(sort j-C.out) && echo identical || echo CHANGES)"
