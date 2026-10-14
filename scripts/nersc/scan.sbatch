#!/bin/bash
#SBATCH -A m5378
#SBATCH -C cpu
#SBATCH -q regular
#SBATCH -N 1
#SBATCH -t 06:00:00
#SBATCH --image=docker:kaelaniadcock/tesseract-g4cmp:geant4-11.4.1-g4cmp-6d3985b2-amd64
#SBATCH -J tess_scan
#SBATCH -o %x_%A_%a.out
# usage: sbatch --array=0-24 --export=ALL,SCAN_DIR=$SCRATCH/scan_p1_v1 scan.sbatch
set -u
: "${SCAN_DIR:?set SCAN_DIR}"
export SCAN_DIR NPAR=${NPAR:-128} CHUNK=${CHUNK:-1280}
export EXE=$SCRATCH/tesseract-build/g4cmpQuasiparticle
export TEMPLATE=$SCAN_DIR/template.mac
export START=$(( ${SLURM_ARRAY_TASK_ID:-0} * CHUNK + 1 ))
export END=$(( START + CHUNK - 1 ))
srun -n 1 -c 256 --cpu-bind=none shifter --module=none bash -c '
  source /tools/geant4-install/bin/geant4.sh
  source /tools/G4CMP-install/share/G4CMP/g4cmp_env.sh
  export TESSERACT_GEOMETRY=full TESSERACT_FILM_MODEL=kaplan
  sed -n "${START},${END}p" "$SCAN_DIR/tasks.txt" | xargs -P "$NPAR" -L 1 "$SCAN_DIR/run_task.sh"'
