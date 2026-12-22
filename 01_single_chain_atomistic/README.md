# 01 · Single-chain atomistic simulations

Peptides `G X X X SRGSSGSS (GVGVP)x5`, where X is A, G, L or S (64 sequences, listed
in `sequences.txt`). G1 is N-myristoylated. Each peptide runs for 1 µs.

## Steps (for one sequence, e.g. GAAA)

Run the commands from this folder.

```bash
python build_peptide.py sequences.txt GAAA               # straight peptide -> GAAA/GAAA.pdb
python charmm_myristoylation/make_crd.py GAAA/GAAA.pdb   # G1 -> GLYM       -> GAAA/out.crd
```

**Add the myristoyl group.** Run CHARMM with `charmm_myristoylation/step1_pdbreader.inp`
(with `toppar.str`, `step1_lipidtail_linker.str` and the CHARMM-GUI `toppar/` folder).
This writes `GAAA/step1_pdbreader.pdb`.

```bash
bash gromacs/setup_and_run.sh GAAA                       # setup + 1 µs  -> GAAA/production.xtc
bash analysis/run_analysis.sh GAAA                       # SASA, Rg, end-to-end, phi/psi
python analysis/convergence.py G???                      # first vs second half, all sequences
```

Set `GMX=gmx_mpi` if needed.

## Settings

- **Force field:** CHARMM36mW, i.e. CHARMM36m with modified TIP3P (`forcefield/`, includes GLYM).
- **Vacuum stage:** 10 nm cubic box; energy minimisation and 100 ps NVT at 500 K to randomise the chain.
- **Solvation:** TIP3P with 0.15 M NaCl, energy minimisation, then 125 ps NVT (1 fs step).
- **Production:** 1 µs NPT, 303.15 K, 1 bar, 2 fs step, frames every 50 ps.
- **Analysis:** 100–1000 ns, split into halves at 550 ns.
