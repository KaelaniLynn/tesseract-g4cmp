#!/bin/bash
# usage (inside shifter): run_task.sh T W SF SS x y z seed1 seed2 events
set -u
T=$1 W=$2 SF=$3 SS=$4 x=$5 y=$6 z=$7 s1=$8 s2=$9 EV=${10}
combo=$(printf "T%.1f_W%.1f_SF%.1f_SS%.1f" "$T" "$W" "$SF" "$SS")
pos=$(printf "x%+05d_y%+05d_z%+05d" "$x" "$y" "$z")
d="$SCAN_DIR/$combo/$pos"
[ -f "$d/DONE" ] && exit 0
mkdir -p "$d" && cd "$d" || exit 1
rm -f TESSERACT*.csv
sed -E -e "s@^/tesseract/source/position.*@/tesseract/source/position $x $y $z um@" \
       -e "s@^/random/setSeeds.*@/random/setSeeds $s1 $s2@" \
       -e "s@^/run/beamOn.*@/run/beamOn $EV@" \
       -e "s@^/run/printProgress.*@/run/printProgress 1@" \
       -e "s@^/tesseract/output/writeTrackSteps.*@/tesseract/output/writeTrackSteps false@" \
       "$TEMPLATE" > run.mac
date +%s > t_start
TESSERACT_SIAL_TRANS=$T TESSERACT_SIW_ABS=$W \
TESSERACT_SPEC_FACES=$SF TESSERACT_SPEC_SIDES=$SS \
  stdbuf -oL "$EXE" run.mac > run.log 2>&1
n=0; [ -f TESSERACTEventSummary.csv ] && n=$(( $(wc -l < TESSERACTEventSummary.csv) - 1 ))
if [ "$n" -eq "$EV" ]; then date +%s > DONE; else echo "FAIL $combo/$pos $n/$EV" >&2; fi
