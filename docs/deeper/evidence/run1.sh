#!/bin/sh
# usage: run1.sh BINARY LEVEL SEED DIR LIMIT_SECONDS
# Runs BINARY LEVEL SEED inside DIR, kills it after LIMIT_SECONDS.
# out.txt = stdout, log.txt = stderr (run log followed by /usr/bin/time -l).
bin=$1; level=$2; seed=$3; dir=$4; limit=$5
mkdir -p "$dir" && cd "$dir" || exit 1
date +"start %s" > wall.txt
/usr/bin/time -l perl -e 'alarm shift; exec @ARGV' "$limit" "$bin" "$level" "$seed" > out.txt 2> log.txt
date +"end %s" >> wall.txt
