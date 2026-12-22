#!/bin/bash
# Install OpenABC 1.0.7 and apply the lipid patch into the active Python environment.
#
#   conda create -n openabc -c conda-forge python=3.11 openmm=8.3 mdanalysis pandas mdtraj matplotlib
#   conda activate openabc
#   bash install.sh
#
# The patch (openabc-1.0.7-lipid.patch) adds six bead types to the HPS-Urry model:
#   LIP (B)                      lipid bead, mass 52, charge 0
#   LLL (Z), YYY (J), AAA (O), SSS (U), GGG (X)
#                                residues next to the lipidated G1, charge 0
# and their contact parameters (sigma, lambda) to HPS_Urry_parameters.csv. The
# standard amino-acid parameters are unchanged. It also makes the trajectory
# reporter write .xtc and the state data to log.txt.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
pip install --no-deps openabc==1.0.7
SITE=$(python -c "import openabc, os; print(os.path.dirname(os.path.dirname(openabc.__file__)))")
patch -p1 -d "$SITE" < "$HERE/openabc-1.0.7-lipid.patch"
python -c "from openabc.lib.protein_lib import _amino_acids; assert 'LIP' in _amino_acids; print('OpenABC lipid patch OK')"
