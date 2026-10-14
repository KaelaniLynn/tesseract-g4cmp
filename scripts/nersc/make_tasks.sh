#!/bin/bash
# usage: make_tasks.sh SCAN_DIR EVENTS [SPLIT]   SPLIT=1 scans sides separately (6x)
set -euo pipefail
OUT=$1; EVENTS=${2:-10}; SPLIT=${3:-0}
mkdir -p "$OUT"
TLIST="0.2 0.4 0.6 0.8 1.0"
WLIST="0.0 0.2 0.4 0.6 0.8 1.0"
SLIST="0.0 0.2 0.4 0.6 0.8 1.0"
XLIST="-4750 -2000 0 2000 4750"; YLIST="$XLIST"
ZLIST="-499 -400 -200 0 200 400 499"
: > "$OUT/tasks.txt"
for T in $TLIST; do for W in $WLIST; do for SF in $SLIST; do
  for SS in $( [ "$SPLIT" = 1 ] && echo $SLIST || echo $SF ); do
    ip=0
    for x in $XLIST; do for y in $YLIST; do for z in $ZLIST; do
      ip=$((ip+1))
      echo "$T $W $SF $SS $x $y $z $((1000+ip)) $((7000+ip)) $EVENTS" >> "$OUT/tasks.txt"
    done; done; done
  done
done; done; done
wc -l "$OUT/tasks.txt"
