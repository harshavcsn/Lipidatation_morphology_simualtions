# 03 · All-atom clusters from the coarse-grained slab

## Steps

Run the commands from this folder.

```bash
# from a k40_mv40 slab run (folder 02)
python extract_species.py start_minimized.pdb output_two_species.xtc --species B --chain-length 217
python cluster_slab.py slab_mv40_only.pdb --chain-length 217 --eps 50    # clusters/cluster_*.pdb
python renumber_pdb_residues.py clusters/cluster_007.pdb aa_input.pdb 1  # chain IDs + residue numbers
bash backmap_and_run.sh aa_input.pdb    # backmap, solvate, minimise, 10 ns MD -> production/prod.xtc

# analysis, inside production/
bash ../analysis/backbone_sasa.sh
python ../analysis/water_contacts.py prod.tpr prod.xtc --label run1 --stride 10
python ../analysis/summarise_sasa_water.py --sasa-dir sasa_results --water water_contacts_run1.npy
```

`inputs/cluster_007.pdb` is the 30-chain cluster used in the paper. Set `nmol` in
`inputs/my_simulation.yaml` to the number of chains in your cluster. For GROMACS
2025 and later, pass `em.gro` instead of `prod.tpr` (MDAnalysis can't read the newer
`.tpr` files).

## Settings

- **Backmapping:** CondenSimAdapter (cg2all). Then CHARMM36mW, a cubic box with 2 nm
  padding, and 0.15 M salt.
- **GROMACS:** steepest descent, then 10 ns NPT at 303.15 K and 1 bar, frames every 5 ps.
  Force field CHARMM36mW (flexible modified TIP3P).
- **Restraints:** backbone N, CA and C atoms are restrained at 1000 kJ mol⁻¹ nm⁻². The
  restraint stays on during the production run.
- **Replicates:** three, with 30, 19 and 20 chains. Control: 10 V40 chains without lipid.
- **Analysis:** every 50 ps. Backbone = N, CA, C, O. A water contact is a water O
  within 0.35 nm of the backbone.
