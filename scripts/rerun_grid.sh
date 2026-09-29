#!/bin/bash
# usage: ./rerun_grid.sh [tag] [events]      e.g.  ./rerun_grid.sh v2 50
set -e
TAG=${1:-v2}; EVENTS=${2:-50}; JOBS=5
XLIST="0 1000 2000 3000 4000 4750"
YLIST="0 1000 2000 3000 4000 4750"
ZLIST="-499 -480 -450 -400 -200 0 200 400 450 480 499"
NPTS=$(( $(echo $XLIST|wc -w) * $(echo $YLIST|wc -w) * $(echo $ZLIST|wc -w) ))

SRC=~/tesseract-g4cmp
BLD=~/tesseract-g4cmp-build
EXE=$BLD/g4cmpQuasiparticle
SIMS=$BLD/Sims
OUT=$SIMS/grid_$TAG
TEMPLATE=$SIMS/xyzgrid/x+0000_y+0000_z+0000/run.mac

export G4LATTICEDATA=/Users/darkmatter/G4CMP-install/share/G4CMP/CrystalMaps
export TESSERACT_GEOMETRY=full
PY=/Library/Developer/CommandLineTools/usr/bin/python3

[ -f "$TEMPLATE" ] || { echo "ERROR: no template $TEMPLATE"; exit 1; }
[ -d "$OUT" ] && { echo "ERROR: $OUT exists -- pick a new tag"; exit 1; }

echo "=== 1. rebuild ==="
cmake --build "$BLD" -j8 | tail -3
NEWER=$(find "$SRC/src" "$SRC/include" -newer "$EXE" -name '*.[ch]*' | head -5)
[ -n "$NEWER" ] && { echo "STALE BINARY, source newer:"; echo "$NEWER"; exit 1; }
ls -l "$EXE"

echo "=== 2. macros: $OUT ($NPTS points, $EVENTS events/point) ==="
mkdir -p "$OUT"; cd "$OUT"
for x in $XLIST; do
for y in $YLIST; do
for z in $ZLIST; do
  d=$(printf "x%+05d_y%+05d_z%+05d" $x $y $z); mkdir -p "$d"
  sed -E "s@^/tesseract/source/position.*@/tesseract/source/position $x $y $z um@; \
          s@^/run/beamOn.*@/run/beamOn $EVENTS@" "$TEMPLATE" > "$d/run.mac"
done; done; done
n=$(grep -h 'source/position' x*/run.mac | sort -u | wc -l | tr -d ' ')
[ "$n" -eq "$NPTS" ] || { echo "ERROR: $n distinct positions, expected $NPTS"; exit 1; }
echo "$NPTS distinct positions OK"

echo "=== 3. canary ==="
cd "$OUT/x+0000_y+0000_z+0000"
"$EXE" run.mac > run.log 2>&1 || { tail -25 run.log; exit 1; }
grep -E 'TESSERACT\] geometry|overlaps' run.log | head -8
grep -q 'G4Exception' run.log && { grep -A7 G4Exception run.log; exit 1; }
echo "canary events: $(($(tail -1 TESSERACTTrackSteps.csv | cut -d, -f2)+1))/$EVENTS"

echo "=== 4. remaining $((NPTS-1)) points ==="
cd "$OUT"
time ls -d x*/ | xargs -P $JOBS -I{} sh -c \
  'cd {} && [ -s "$(ls *TrackSteps.csv 2>/dev/null|head -1)" ] || '"$EXE"' run.mac > run.log 2>&1'

count_ev() { local f=$(ls $1*TrackSteps.csv 2>/dev/null | head -1)
  [ -n "$f" ] && echo $(($(tail -1 "$f" | cut -d, -f2)+1)) || echo 0; }

echo "=== 5. verify ==="
bad=0
for d in x*/; do
  ev=$(count_ev "$d")
  if [ "$ev" -ne "$EVENTS" ]; then printf "  BAD %-24s %d/%d\n" "${d%/}" "$ev" "$EVENTS"; bad=1; fi
done
if [ $bad -eq 1 ]; then
  echo "retrying incomplete points with -P 2 ..."
  for d in x*/; do
    ev=$(count_ev "$d")
    if [ "$ev" -ne "$EVENTS" ]; then
      f=$(ls $d*TrackSteps.csv 2>/dev/null | head -1)
      [ -n "$f" ] && rm -f "$f"
      echo "${d%/}"
    fi
  done | xargs -P 2 -I{} sh -c 'cd {} && '"$EXE"' run.mac > run.log 2>&1'
fi
for d in x*/; do
  ev=$(count_ev "$d")
  if [ "$ev" -ne "$EVENTS" ]; then echo "STILL BAD: ${d%/} $ev/$EVENTS"; exit 1; fi
done
echo "all $NPTS points at $EVENTS/$EVENTS"; du -sh .

echo "=== 6. combine ==="
cp "$SIMS/xyzgrid/combine_grid.py" "$OUT/"
$PY combine_grid.py 2>&1 | tee combine_grid.log | tail -20

echo
echo "DONE.  parquet: $OUT/grid_tracks.parquet"
echo "analyze with:"
echo "  export PATH=\"\$HOME/Library/Python/3.9/bin:\$PATH\""
echo "  cd $SIMS/zscan300"
echo "  GRID_PQ=$OUT/grid_tracks.parquet jupyter-lab tesseract_analysis.ipynb"
