#!/bin/bash
# usage: ./status.sh <tag>
TAG=${1:?usage: status.sh <tag>}
D=~/tesseract-g4cmp-build/Sims/grid_$TAG
LOG=~/tesseract-g4cmp-build/Sims/rerun_$TAG.log
[ -d "$D" ] || { echo "no such grid: $D"; exit 1; }
cd "$D"
tot=$(ls -d x*/ 2>/dev/null | wc -l | tr -d ' ')
done_=$(ls x*/*TrackSteps.csv 2>/dev/null | wc -l | tr -d ' ')
run=$(pgrep -f g4cmpQuasiparticle | wc -l | tr -d ' ')
echo "grid_$TAG : $done_ / $tot points have output   ($run sims running)"
echo "stage     : $(grep '^===' "$LOG" 2>/dev/null | tail -1)"
if [ "$done_" -gt 0 ] && [ "$run" -gt 0 ]; then
  # oldest and newest CSV mtimes -> rate
  t0=$(ls -tr x*/*TrackSteps.csv | head -1)
  el=$(( $(date +%s) - $(stat -f %m "$t0") ))
  if [ "$done_" -gt 1 ] && [ "$el" -gt 0 ]; then
    rate=$(echo "scale=2; $done_*3600/$el" | bc)
    left=$(echo "scale=0; ($tot-$done_)*$el/$done_/60" | bc)
    echo "rate      : ~$rate points/hr    ETA ~$left min"
  fi
fi
echo "disk      : $(du -sh . 2>/dev/null | cut -f1)   free $(df -h ~ | tail -1 | awk '{print $4}')"
echo "newest    : $(ls -t x*/*TrackSteps.csv 2>/dev/null | head -3 | tr '\n' ' ')"
grep -il 'g4exception\|fatal' x*/run.log 2>/dev/null | head -5 | sed 's/^/EXCEPTION: /'
