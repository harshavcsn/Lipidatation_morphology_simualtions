import MDAnalysis as mda
from MDAnalysis import Universe
import numpy as np
from sklearn.cluster import DBSCAN
import os, string, glob, argparse

# Step 2: find lipid-connected clusters in the CG slab and write each cluster as a PDB,
# unwrapped and centred in the box.
#   Two lipid beads are neighbours if they are closer than --eps (Angstrom, PBC aware);
#   DBSCAN (min_samples=1) on the lipid beads, then whole chains are assigned to clusters.
# Usage:
#   python cluster_slab.py slab_mv40_only.pdb --chain-length 217 --eps 50 --outdir clusters
ap = argparse.ArgumentParser()
ap.add_argument("pdb")
ap.add_argument("--chain-length", type=int, default=217)
ap.add_argument("--eps", type=float, default=50.0, help="DBSCAN distance cut-off between lipid beads (Angstrom)")
ap.add_argument("--outdir", default="clusters")
args = ap.parse_args()

u = mda.Universe(args.pdb)
all_atoms = u.atoms
atoms_per_chain = args.chain_length
n_chains = len(all_atoms) // atoms_per_chain

# --- Get box dimensions ---
box = u.dimensions[:3]  # Extract x, y, z from PDB
if np.any(box == 0):
    print("Warning: Box dimensions are zero, using coordinate bounds")
    box = np.ptp(all_atoms.positions, axis=0)
print(f"Box dimensions: {box}")

lip_atoms = u.select_atoms("resname LIP")
lip_positions = lip_atoms.positions

# --- PBC-aware distance function ---
def pbc_distance_matrix(positions, box):
    """Calculate pairwise distances with minimum image convention"""
    def mic_distance(u, v):
        delta = np.abs(u - v)
        delta = np.minimum(delta, box - delta)
        return np.sqrt(np.sum(delta**2))
    
    # Build distance matrix
    n = len(positions)
    distances = np.zeros((n, n))
    for i in range(n):
        for j in range(i+1, n):
            d = mic_distance(positions[i], positions[j])
            distances[i, j] = d
            distances[j, i] = d
    return distances

# --- Robust unwrap function using connectivity ---
def unwrap_cluster_robust(positions, box, local_atom_indices_per_chain):
    """
    Unwrap cluster by unwrapping each chain relative to its neighbors.
    
    Args:
        positions: array of positions (from selected_atoms.positions)
        box: box dimensions
        local_atom_indices_per_chain: list of lists with LOCAL indices within positions array
    """
    unwrapped = positions.copy()
    
    # First pass: unwrap all chains relative to the first chain
    n_chains = len(local_atom_indices_per_chain)
    
    for chain_idx in range(1, n_chains):
        curr_chain_atoms = local_atom_indices_per_chain[chain_idx]
        prev_chain_atoms = local_atom_indices_per_chain[chain_idx - 1]
        
        # Get center of previous chain
        prev_center = np.mean(unwrapped[prev_chain_atoms], axis=0)
        
        # For each atom in current chain, check if it needs unwrapping
        for atom_idx in curr_chain_atoms:
            delta = unwrapped[atom_idx] - prev_center
            
            for dim in range(3):
                if np.abs(delta[dim]) > box[dim] / 2:
                    if delta[dim] > 0:
                        unwrapped[atom_idx, dim] -= box[dim]
                    else:
                        unwrapped[atom_idx, dim] += box[dim]
    
    return unwrapped

# --- PBC-aware COM calculation ---
def pbc_aware_com(positions, box):
    """Calculate center of mass aware of periodic boundary conditions"""
    # Convert positions to angles
    angles = 2 * np.pi * positions / box
    
    # Average sin and cos to find COM in periodic space
    sin_avg = np.mean(np.sin(angles), axis=0)
    cos_avg = np.mean(np.cos(angles), axis=0)
    
    # Convert back to real space
    com = np.zeros(3)
    for dim in range(3):
        angle_com = np.arctan2(sin_avg[dim], cos_avg[dim])
        com[dim] = box[dim] * angle_com / (2 * np.pi)
        if com[dim] < 0:
            com[dim] += box[dim]
    
    return com

# --- Translate cluster to center ---
def center_cluster(positions, box, target_center=None):
    """Translate cluster so its COM is at target center"""
    if target_center is None:
        target_center = box / 2  # Center of the box
    
    com = pbc_aware_com(positions, box)
    translation = target_center - com
    
    return positions + translation

# --- NEW: Smart wrap keeping chains intact and centered ---
def wrap_keeping_chains_intact(positions, box, cluster_center=None):
    """
    Wrap atoms to stay near cluster center in same image.
    Keeps long chains intact even if they extend outside [0, box].
    All atoms stay as close as possible to the cluster center.
    """
    if cluster_center is None:
        cluster_center = box / 2
    
    wrapped = positions.copy()
    
    for i in range(len(wrapped)):
        for dim in range(3):
            pos = wrapped[i, dim]
            
            # Find which periodic replica of this atom is closest to cluster center
            # Periodic images are at: pos, pos±box, pos±2*box, etc.
            # We want the image closest to cluster_center[dim]
            
            # Calculate how many box widths away to shift
            n_shift = np.round((cluster_center[dim] - pos) / box[dim])
            wrapped[i, dim] = pos + n_shift * box[dim]
    
    return wrapped

print("Computing PBC-aware distance matrix...")
distances = pbc_distance_matrix(lip_positions, box)

# Cluster using precomputed distances
clustering = DBSCAN(eps=args.eps, min_samples=1, metric='precomputed').fit(distances)
labels = clustering.labels_
lip_chain_indices = lip_atoms.indices // atoms_per_chain

print(f"Found {len(set(labels))} clusters")

os.makedirs(args.outdir, exist_ok=True)

for cluster_id in sorted(set(labels)):
    mask = labels == cluster_id
    chains_in_cluster = np.unique(lip_chain_indices[mask])
    
    # Select all atoms in these chains from the original universe
    atom_indices = []
    atom_indices_per_chain = []
    for ci in chains_in_cluster:
        start = ci * atoms_per_chain
        end = min(start + atoms_per_chain, len(all_atoms))
        chain_atoms = list(range(start, end))
        atom_indices.extend(chain_atoms)
        atom_indices_per_chain.append(chain_atoms)
    
    selected_atoms = u.atoms[atom_indices]
    
    # --- FIX: Convert to LOCAL indices within selected_atoms ---
    # Create mapping from universe indices to local indices
    universe_to_local = {uni_idx: local_idx for local_idx, uni_idx in enumerate(atom_indices)}
    
    # Convert atom_indices_per_chain to local indices
    local_atom_indices_per_chain = []
    for chain_atom_list in atom_indices_per_chain:
        local_indices = [universe_to_local[uni_idx] for uni_idx in chain_atom_list]
        local_atom_indices_per_chain.append(local_indices)
    
    # Step 1: Unwrap the cluster properly (with LOCAL indices)
    unwrapped_positions = unwrap_cluster_robust(
        selected_atoms.positions.copy(), 
        box, 
        local_atom_indices_per_chain
    )
    
    # Step 2: Center the unwrapped cluster
    centered_positions = center_cluster(unwrapped_positions, box)
    
    # Step 3: Smart wrap keeping chains intact and centered
    final_positions = wrap_keeping_chains_intact(centered_positions, box, cluster_center=box/2)
    
    selected_atoms.positions = final_positions
    
    outfile = os.path.join(args.outdir, f"cluster_{cluster_id:03d}.pdb")
    selected_atoms.write(outfile)
    print(f"Cluster {cluster_id:03d}: {len(chains_in_cluster)} chains, {len(selected_atoms)} atoms → {outfile}")

# --- sanity check ---
print("\n--- Sanity Check ---")
for f in sorted(glob.glob(os.path.join(args.outdir, "cluster_*.pdb"))):
    uc = mda.Universe(f)
    n  = len(uc.atoms)
    chains = sorted(set(uc.atoms.chainIDs))
    rem    = n % atoms_per_chain
    status = "✓" if rem == 0 else f"✗ remainder={rem}"
    print(f"{f}: {n} atoms ({n//atoms_per_chain} chains) "
          f"chainIDs={chains[:5]}{'...' if len(chains)>5 else ''} {status}")