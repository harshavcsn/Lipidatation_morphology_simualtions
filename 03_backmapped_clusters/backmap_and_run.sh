#!/bin/bash
# Steps 4-6: backmap a CA cluster to all-atom with CondenSimAdapter (cg2all inside),
# minimise + solvate, then run the GROMACS production.
#
# Needs: CondenSimAdapter (`adapter` command, https://github.com/hanlab-computChem/CondenSimAdapter;
#        paper used commit 8f49900), GROMACS (gmx), a GPU for the minimisation.
#
# Usage:
#   bash backmap_and_run.sh aa_input.pdb            # output folders next to it
#   GMX=gmx_mpi bash backmap_and_run.sh aa_input.pdb
#   NSTEPS=5000 bash backmap_and_run.sh aa_input.pdb  # short test production
#   DEVICE=cuda bash backmap_and_run.sh aa_input.pdb  # cg2all on GPU (needs the CUDA build of DGL)
#
# aa_input.pdb  = output of renumber_pdb_residues.py
# sequences.fasta / my_simulation.yaml (in inputs/) set the chain sequence (V40, 213 residues)
# and number of chains; edit nmol in the yaml to match your cluster.

set -euo pipefail
IN=$(realpath "${1:?usage: bash backmap_and_run.sh aa_input.pdb}")
HERE=$(cd "$(dirname "$0")" && pwd)
GMX=${GMX:-gmx}
YAML=${YAML:-$HERE/inputs/my_simulation.yaml}
cd "$(dirname "$IN")"
cp -n "$HERE/inputs/sequences.fasta" . 2>/dev/null || true

# 4. backmap CA -> all-atom (cg2all model through CondenSimAdapter)
adapter backmap -i "$IN" -f "$YAML" -o my_simulation_backmap -d "${DEVICE:-cpu}"
test -s my_simulation_backmap/backmapped.pdb   # adapter can exit 0 on failure

# 5. CHARMM36m (force field 9), HIS = HID, no disulfides; softcore OpenMM minimisation,
#    then solvate in a cubic box with 2 nm padding and 0.15 M salt
adapter minimize -i my_simulation_backmap/backmapped.pdb -f "$YAML" -ff 9 \
    --no-disulfide --his-type 0 --solvate --salt-conc 0.15 -bt cubic -dd 2.0 -o my_simulation_minimize

# 6. extra steepest-descent EM with flexible, CHARMM-modified TIP3P, then production
mkdir -p production && cd production
cp -r ../my_simulation_minimize/charmm36-jul2021.ff .
cp ../my_simulation_minimize/topol.top .

# Backbone (N, CA, C) position restraints, 1000 kJ/mol/nm^2, for every protein chain,
# included unconditionally after the protein [ moleculetype ] - as in the paper runs
# (there posre.itp was made with genrestr on the Backbone group and added to topol.top).
awk '/^\[ *moleculetype *\]/{m++} m==1 && /^\[ *atoms *\]/{a=1; next} a && /^\[/{exit}
     a && $1+0>0 && ($5=="N" || $5=="CA" || $5=="C") {printf "%6d     1       1000       1000       1000\n", $1}' \
     topol.top > posre_body.tmp
{ echo "; position restraints for Backbone (N, CA, C) of the protein"; echo; echo "[ position_restraints ]";
  echo ";  i funct       fcx        fcy        fcz"; cat posre_body.tmp; } > posre.itp && rm posre_body.tmp
awk 'BEGIN{done=0} /^; Include water topology/ && !done {print "#include \"posre.itp\"\n"; done=1} {print}' \
     topol.top > topol_posre.top && mv topol_posre.top topol.top
GRO=../my_simulation_minimize/minimize_final_solvated.gro
$GMX grompp -f "$HERE/gromacs/em.mdp" -c "$GRO" -r "$GRO" -p topol.top -o em.tpr -maxwarn 1
$GMX mdrun -deffnm em

MDP="$HERE/gromacs/production_npt.mdp"
if [ -n "${NSTEPS:-}" ]; then
    sed "s/^nsteps.*/nsteps = $NSTEPS/" "$MDP" > prod_test.mdp; MDP=prod_test.mdp
fi
# the backbone restraints above are active in the 10 ns production, as in the paper
$GMX grompp -f "$MDP" -c em.gro -r em.gro -p topol.top -o prod.tpr -maxwarn 1
$GMX mdrun -deffnm prod
echo "done: $(pwd)/prod.xtc"
