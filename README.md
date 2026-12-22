# Lipidation morphology simulations

Scripts, parameters and inputs to reproduce the simulations of N-myristoylated
elastin-like peptides and their condensates. Trajectories and analysed data are in the
data deposit, not here.

| Folder | Simulation |
|---|---|
| [`01_single_chain_atomistic`](01_single_chain_atomistic) | One myristoylated 37-mer in water, 1 µs, 64 sequences (GROMACS, CHARMM36mW) |
| [`02_cg_hps_urry_slab`](02_cg_hps_urry_slab) | Coarse-grained two-component slabs, K40/V40 with or without lipid (OpenABC, HPS-Urry) |
| [`03_backmapped_clusters`](03_backmapped_clusters) | Lipid-connected mV40 clusters from the slab, backmapped to all-atom, 10 ns (GROMACS) |

Each folder's README lists the steps, the commands and the settings used.

## Setup

```bash
git clone https://github.com/harshavcsn/Lipidatation_morphology_simualtions.git
cd Lipidatation_morphology_simualtions
conda env create -f environment.yml
conda activate lipid-sims
bash 02_cg_hps_urry_slab/openabc_lipid_patch/install.sh   # OpenABC 1.0.7 + lipid beads
```

Also needed for some steps:

- **CHARMM-GUI** (free for academic use) or CHARMM, to add the myristoyl group (folder 01).
- **CondenSimAdapter**, https://github.com/hanlab-computChem/CondenSimAdapter, to backmap (folder 03).

## Software versions used in the paper

| Part | Software |
|---|---|
| Single-chain MD | GROMACS 2024.2, CHARMM36mW (`charmm36-jul2021.ff`, included), CHARMM-GUI 3.7 |
| Coarse-grained MD | OpenABC 1.0.7 with the lipid patch, OpenMM 8.3 |
| Backmapping | CondenSimAdapter commit `8f49900` (cg2all) |
| Cluster MD | GROMACS 2024.3, CHARMM36mW |
| Analysis | MDAnalysis 2.9 / 2.10, GROMACS tools |

## How to cite

If you use these scripts, please cite our paper and the software they depend on:

- **CondenSimAdapter:** Tian X, Han W. *J. Chem. Inf. Model.* 66, 7337–7344 (2026). https://doi.org/10.1021/acs.jcim.6c00413
- **cg2all:** Heo L, Feig M. *Structure* 32, 97–111 (2024).
- **OpenABC:** Liu S, Wang C, Latham AP, Ding X, Zhang B. *PLoS Comput. Biol.* 19, e1011442 (2023).
- **HPS-Urry model:** Regy RM, Thompson J, Kim YC, Mittal J. *Protein Sci.* 30, 1371–1379 (2021).
- **OpenMM 8:** Eastman P, et al. *J. Phys. Chem. B* 128, 109–116 (2024).
- **GROMACS:** Abraham MJ, et al. *SoftwareX* 1–2, 19–25 (2015).
- **CHARMM36m / CHARMM36mW:** Huang J, et al. *Nat. Methods* 14, 71–73 (2017).
- **CHARMM-GUI:** Jo S, Kim T, Iyer VG, Im W. *J. Comput. Chem.* 29, 1859–1865 (2008).
- **MDAnalysis:** Michaud-Agrawal N, et al. *J. Comput. Chem.* 32, 2319–2327 (2011).

## Licence

Our scripts are under the MIT licence (see [`LICENSE`](LICENSE)). The CHARMM force-field folder
is from the CHARMM developers and is not covered by this licence.
