# 02 · Coarse-grained slab simulations

Slabs of K40 + V40 chains with or without a myristoyl group (`m`): `k40_v40`,
`k40_mv40`, `mk40_v40` and `mk40_mv40`. The model is HPS-Urry in OpenABC 1.0.7.
`openabc_lipid_patch/` adds the lipid bead (4 per myristoyl group) and the beads for
the modified residues after it. Install it with `install.sh`.

## Steps

Run the commands from this folder.

```bash
python make_start.py --mix k40_mv40                    # start.pdb
python run_slab.py   --mix k40_mv40                    # output_two_species.xtc (GPU)
python analysis/density_profiles.py --labels k40 mv40 --prefix first  --start 0    --end 1500
python analysis/density_profiles.py --labels k40 mv40 --prefix second --start 1500 --end 3000
python analysis/rg_e2e_per_chain.py --mix k40_mv40
```

## Settings (defaults of `run_slab.py`)

- **System:** 200 + 200 chains in a 30 × 30 × 120 nm box.
- **Conditions:** 300 K, Langevin (0.01 ps⁻¹), Debye length 0.233 nm.
- **Run:** 10 fs step, 3 × 10⁸ steps (3 µs), one frame per ns.
