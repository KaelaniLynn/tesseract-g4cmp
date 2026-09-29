#!/bin/bash
# usage: ./probscan.sh <tag> [events] [pos]   single-position surface screen (~7 min @200)
set -e
TAG=${1:?usage: probscan.sh <tag> [events] [pos]}; EVENTS=${2:-200}
POS=${3:-"0 0 0"}

SRC=~/tesseract-g4cmp
BLD=~/tesseract-g4cmp-build
EXE=$BLD/g4cmpQuasiparticle
SIMS=$BLD/Sims
OUT=$SIMS/prob_$TAG
TEMPLATE=$SIMS/xyzgrid/x+0000_y+0000_z+0000/run.mac
PY=/Library/Developer/CommandLineTools/usr/bin/python3

export G4LATTICEDATA=/Users/darkmatter/G4CMP-install/share/G4CMP/CrystalMaps
export TESSERACT_GEOMETRY=full

[ -f "$TEMPLATE" ] || { echo "ERROR: no template $TEMPLATE"; exit 1; }
[ -d "$OUT" ] && { echo "ERROR: $OUT exists -- pick a new tag"; exit 1; }

echo "=== rebuild ==="
cmake --build "$BLD" -j8 | tail -3
NEWER=$(find "$SRC/src" "$SRC/include" -newer "$EXE" -name '*.[ch]*' | head -5)
[ -n "$NEWER" ] && { echo "STALE BINARY, source newer:"; echo "$NEWER"; exit 1; }

echo "=== source state ==="
( cd "$SRC" && git diff --stat -- src include | tail -5 ) || true

echo "=== run: $POS um, $EVENTS events ==="
D="$OUT/x+0000_y+0000_z+0000"; mkdir -p "$D"; cd "$D"
sed -E "s@^/tesseract/source/position.*@/tesseract/source/position $POS um@; \
        s@^/run/beamOn.*@/run/beamOn $EVENTS@" "$TEMPLATE" > run.mac
grep -E 'source/position|beamOn' run.mac
time "$EXE" run.mac > run.log 2>&1 || { tail -25 run.log; exit 1; }
grep -q 'G4Exception' run.log && { grep -A7 G4Exception run.log; exit 1; }
ev=$(($(tail -1 *TrackSteps.csv | cut -d, -f2)+1))
echo "events: $ev/$EVENTS"
[ "$ev" -eq "$EVENTS" ] || { echo "INCOMPLETE"; exit 1; }

echo "=== combine ==="
cd "$OUT"; cp "$SIMS/xyzgrid/combine_grid.py" .
$PY combine_grid.py 2>&1 | tail -8
[ -s grid_tracks.parquet ] || { echo "ERROR: no parquet; check combine_grid.py file discovery"; exit 1; }

echo "=== summary: $TAG ==="
$PY - <<'PYEOF'
import pandas as pd, numpy as np
T = pd.read_parquet('grid_tracks.parquet')
EBUD = 3000.0
A = T[T.fate.eq('absorbed in Al')]
evs = np.sort(T.event_id.unique()); n = len(evs)
pe = A.groupby('event_id').E_end_meV.sum().reindex(evs, fill_value=0.0)/EBUD*100
print(f"  f_E total     : {pe.mean():6.2f} +- {pe.std(ddof=1)/np.sqrt(n):.2f} %"
      f"   (baseline 73.5, measured 28.92)")
for ch in ('left','right'):
    p = (A[A.channel.eq(ch)].groupby('event_id').E_end_meV.sum()
           .reindex(evs, fill_value=0.0)/EBUD*100)
    print(f"  f_E {ch:<9} : {p.mean():6.2f} +- {p.std(ddof=1)/np.sqrt(n):.2f} %")
print(f"  P(track->Al)  : {100*len(A)/len(T):6.2f} %   ({len(A):,}/{len(T):,} tracks)")
print("  fates         :")
for k,v in T.fate.value_counts().items():
    print(f"     {k:<28} {100*v/len(T):6.2f} %")
enc, term = T.bounces.sum(), len(T)
print(f"  bounces       : med {A.bounces.median():.0f}  p90 {A.bounces.quantile(.9):.0f}"
      f"  max {T.bounces.max():.0f}   at cap {int(T.at_cap.sum())}")
print(f"  P(term/enc)   : {100*term/max(enc,1):6.3f} %   ({enc:,} encounters)")
print(f"  t_end (us)    : med {A.t_end_us.median():.1f}  p90 {A.t_end_us.quantile(.9):.1f}")
print(f"  E per abs ph  : mean {A.E_end_meV.mean():.3f}  med {A.E_end_meV.median():.3f} meV")
print(f"  factor meas/sim: {28.92/max(pe.mean(),1e-9):.3f}")
PYEOF
echo
echo "disk: $(du -sh "$OUT" | cut -f1)   (rm -rf $OUT when done)"
