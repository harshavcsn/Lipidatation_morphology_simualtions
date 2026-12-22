#!/usr/bin/env python3
"""
HPS-Urry slab simulation of a two-component mixture (K40 / V40, with or without
the N-terminal myristoyl group), run with OpenABC + OpenMM.

Needs OpenABC 1.0.7 with the lipid patch (see openabc_lipid_patch/).

One-letter codes used in the sequences:
    B = LIP  (lipid bead; 4 beads = myristoyl group)
    Z, J, O, U = LLL, YYY, AAA, SSS: the L, Y, A, S right after the lipidated G1,
                 with their own contact parameters to the lipid beads
    all other letters = standard amino acids
So "mV40" = BBBB + G Z J O U + rest of V40 (the unlipidated chain starts GLYAS...).

Paper settings (defaults): 200 + 200 chains, 30 x 30 x 120 nm box, 300 K,
Langevin middle integrator (friction 0.01 /ps, 10 fs), Urry contacts (mu=1, delta=0.08),
Debye-Hueckel with Debye length 0.233 nm, 3e8 steps (3 us), frames every 1e5 steps (1 ns).

Usage:
    python run_slab.py --mix k40_mv40 --start start.pdb
    python run_slab.py --mix mk40_v40 --start start.pdb --steps 10000 --report 1000 --platform CPU
The starting structure must contain the chains in order: all A chains, then all B chains.
Writes: start_minimized.pdb, output_two_species.xtc, log.txt, final_structure.pdb
"""
import argparse
import copy

import openmm as mm
import openmm.app as app
import openmm.unit as unit
from openabc.forcefields import HPSModel
from openabc.forcefields.parsers import HPSParser
from openabc.utils.helper_functions import build_straight_CA_chain, write_pdb

LIPID_NTERM = "BBBBGZJOU"  # replaces the first five residues GLYAS
K40 = ("GLYASKLFSNLGVGVPGVGVPGAGVPGVGVPGVGVPGVGVPGVGVPGAGVPGVGVPGVGVPGGKGVGVPGVGVPGAGVPGVGVPGVGVPG"
       "VGVPGVGVPGAGVPGVGVPGVGVPGGKGVGVPGVGVPGAGVPGVGVPGVGVPGVGVPGVGVPGAGVPGVGVPGVGVPGGKGVGVPGVGVP"
       "GAGVPGVGVPGVGVPGVGVPGVGVPGAGVPGVGVPGVGVPGGKGY")
V40 = "GLYASKLFSNLG" + "VGVPG" * 40 + "Y"
SEQS = {"k40": K40, "v40": V40,
        "mk40": LIPID_NTERM + K40[5:], "mv40": LIPID_NTERM + V40[5:]}


def tagged(parser, tag):
    p = copy.deepcopy(parser)
    p.atoms = p.atoms.copy()
    p.atoms["species"] = tag
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mix", required=True, help="k40_v40, k40_mv40, mk40_v40 or mk40_mv40 (A_B)")
    ap.add_argument("--start", default="start.pdb")
    ap.add_argument("--nA", type=int, default=200)
    ap.add_argument("--nB", type=int, default=200)
    ap.add_argument("--box", type=float, nargs=3, default=[30.0, 30.0, 120.0], help="nm")
    ap.add_argument("--ldby", type=float, default=0.233, help="Debye length (nm)")
    ap.add_argument("--temp", type=float, default=300.0, help="K")
    ap.add_argument("--steps", type=int, default=300_000_000)
    ap.add_argument("--report", type=int, default=100_000)
    ap.add_argument("--platform", default="CUDA")
    a = ap.parse_args()

    name_a, name_b = a.mix.lower().split("_")
    seq_a, seq_b = SEQS[name_a], SEQS[name_b]
    print(f"A = {name_a} ({len(seq_a)} beads) x {a.nA}, B = {name_b} ({len(seq_b)} beads) x {a.nB}")

    write_pdb(build_straight_CA_chain(seq_a, r0=0.38), "speciesA_CA.pdb")
    write_pdb(build_straight_CA_chain(seq_b, r0=0.38), "speciesB_CA.pdb")
    parser_a = tagged(HPSParser("speciesA_CA.pdb"), "A")
    parser_b = tagged(HPSParser("speciesB_CA.pdb"), "B")

    protein = HPSModel()
    for _ in range(a.nA):
        protein.append_mol(parser_a)
    for _ in range(a.nB):
        protein.append_mol(parser_b)

    pdb = app.PDBFile(a.start)
    protein.create_system(pdb.getTopology(), box_a=a.box[0], box_b=a.box[1], box_c=a.box[2])
    protein.add_protein_bonds(force_group=1)
    protein.add_contacts("Urry", mu=1, delta=0.08, force_group=2)
    protein.add_dh_elec(ldby=a.ldby * unit.nanometer, force_group=3)

    temperature = a.temp * unit.kelvin
    integrator = mm.LangevinMiddleIntegrator(temperature, 0.01 / unit.picosecond, 10 * unit.femtosecond)
    protein.set_simulation(integrator, a.platform, init_coord=pdb.getPositions())
    protein.simulation.minimizeEnergy()
    state = protein.simulation.context.getState(getPositions=True, getEnergy=True)
    with open("start_minimized.pdb", "w") as f:
        app.PDBFile.writeFile(protein.simulation.topology, state.getPositions(), f)
    print("minimized, potential energy", state.getPotentialEnergy())

    protein.add_reporters(a.report, "output_two_species.xtc")
    protein.simulation.context.setVelocitiesToTemperature(temperature)
    protein.simulation.step(a.steps)

    with open("final_structure.pdb", "w") as f:
        app.PDBFile.writeFile(protein.simulation.topology,
                              protein.simulation.context.getState(getPositions=True).getPositions(), f)
    print("done")


if __name__ == "__main__":
    main()
