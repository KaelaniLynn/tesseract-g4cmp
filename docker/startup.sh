#!/bin/bash
set -e

source /tools/geant4-install/bin/geant4.sh

# The installed G4CMP setup script is most reliable when sourced from its own
# directory.  Return to the mounted project afterward.
cd /tools/G4CMP-install/share/G4CMP
source ./g4cmp_env.sh

if [[ -d /tools/tesseract-g4cmp ]]; then
  cd /tools/tesseract-g4cmp
else
  cd /tools
fi

exec "$@"
