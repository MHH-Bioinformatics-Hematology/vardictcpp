#!/bin/bash
# -y / --verbose check: runs vardict-java 1.8.3 and vardictcpp with -y -th 1 on upstream fixture N (index
# into the bench results.json) and compares stdout and stderr; timestamps are masked in stderr.
# usage: run.sh N [extra flags]      env: CPP=path/to/vardictcpp, OUT=scratch dir
i=$1; shift
F=/mnt/processed/wolffjoa/vardict_bench/rust/out/fixtures; V=~/src/VarDictJava
CPP=${CPP:-$(dirname "$0")/../../build/vardictcpp}; JAVA=~/miniconda3/envs/vardict/bin/vardict-java
OUT=${OUT:-$(mktemp -d)}
fx=$(python3 -c "
import json;d=json.load(open('$F/results.json'));print(d[$i]['fixture'],'\t',d[$i]['flags'])")
fl=$(echo "$fx"|cut -f2|sed 's/^ *//'); fx=$(echo "$fx"|cut -f1|sed 's/ *$//')
line=$(sed -n 1p "$V/testdata/integrationtestcases/$fx"); fa=$(echo $line|cut -d, -f2|tr -d ' '); bam=$(echo $line|cut -d, -f3|tr -d ' ')
B=$V/src/test/resources/com/astrazeneca/vardict/integrationtests
bamarg=$(echo $bam | sed "s#\([^|]*\)#$B/\1#g")
nm=s; [[ "$bamarg" == *"|"* ]] && nm="s|s"
a="-N $nm -z -c 1 -S 2 -E 3 -g 4 -G $F/fastas/$fa -b $bamarg $fl -y $* $F/bed_$i.bed"
mask(){ sed -E 's/[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9:.]+/TS/g'; }
$JAVA -th 1 $a >$OUT/j$i.out 2>$OUT/j$i.err; $CPP -th 1 $a >$OUT/c$i.out 2>$OUT/c$i.err
mask < $OUT/j$i.err > $OUT/j$i.m; mask < $OUT/c$i.err > $OUT/c$i.m
echo "fixture $i: stdout $(cmp -s <(sort $OUT/j$i.out) <(sort $OUT/c$i.out) && echo same || echo DIFF)" \
     "java_err=$(wc -l <$OUT/j$i.m) cpp_err=$(wc -l <$OUT/c$i.m) diff_lines=$(diff $OUT/j$i.m $OUT/c$i.m | grep -c '^[<>]')"
