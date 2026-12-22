import MDAnalysis as mda
import numpy as np
import pandas as pd
import os
from MDAnalysis.transformations import wrap

def center_slab_with_analysis(structure='start_minimized.pdb', trajectory='output_two_species.xtc',
                             output_prefix='centered', selection1='segid A*', selection2='segid B*',
                             selection3='resname LIP', bin_size=10.0, start=None, end=None, step=1,
                             avg_fraction=0.5):
    """
    Centers a slab in the z-direction and calculates density & molar concentration profiles
    for up to three selections (A*, B*, LIP).
    """

    # Load the system
    u = mda.Universe(structure, trajectory)

    all_atoms = u.atoms
    selection_group1 = u.select_atoms(selection1)
    selection_group2 = u.select_atoms(selection2)
    selection_group3 = u.select_atoms(selection3)

    traj_slice = u.trajectory[start:end:step]
    n_frames = len(traj_slice)

    lz = u.dimensions[2]
    n_bins = int(lz / bin_size)
    edges = np.linspace(0, lz, n_bins + 1)
    z = edges[:-1] + bin_size / 2

    # Store densities
    density_all = np.zeros((n_frames, n_bins))
    density_sel1 = np.zeros((n_frames, n_bins))
    density_sel2 = np.zeros((n_frames, n_bins))
    density_sel3 = np.zeros((n_frames, n_bins))
    frame_times = []

    def find_slab_region(z_positions, hist, threshold=0.1):
        normed_hist = hist / np.max(hist)
        slab_mask = normed_hist > threshold
        if not np.any(slab_mask):
            return z_positions, hist
        regions = np.split(np.where(slab_mask)[0], np.where(np.diff(np.where(slab_mask)[0]) != 1)[0] + 1)
        largest_region = max(regions, key=len)
        return z_positions[largest_region], hist[largest_region]

    output_trajectory = f"{output_prefix}_trajectory.xtc"
    with mda.Writer(output_trajectory, all_atoms.n_atoms) as W:
        for t, ts in enumerate(traj_slice):
            frame_times.append(ts.time)
            z_positions = all_atoms.positions[:, 2]
            hist, _ = np.histogram(z_positions, bins=edges)
            zmax = z[np.argmax(hist)]
            all_atoms.translate([0, 0, -zmax + lz / 2])
            ts = wrap(all_atoms)(ts)

            z_positions = all_atoms.positions[:, 2]
            hist, _ = np.histogram(z_positions, bins=edges)
            zpatch, hpatch = find_slab_region(z, hist)
            if len(zpatch) > 0:
                zmid = np.average(zpatch, weights=hpatch)
                all_atoms.translate([0, 0, -zmid + lz / 2])
                ts = wrap(all_atoms)(ts)

            # Calculate histograms
            hist_all, _ = np.histogram(all_atoms.positions[:, 2], bins=edges)
            hist_sel1, _ = np.histogram(selection_group1.positions[:, 2], bins=edges)
            hist_sel2, _ = np.histogram(selection_group2.positions[:, 2], bins=edges)
            hist_sel3, _ = np.histogram(selection_group3.positions[:, 2], bins=edges)

            density_all[t] = hist_all
            density_sel1[t] = hist_sel1
            density_sel2[t] = hist_sel2
            density_sel3[t] = hist_sel3

            W.write(all_atoms)
            if t % 10 == 0:
                print(f"Processed frame {t+1}/{n_frames}, time = {ts.time:.2f} ps")

    avg_start_frame = int(n_frames * (1 - avg_fraction))
    avg_start_time = frame_times[avg_start_frame]
    avg_end_time = frame_times[-1]

    print(f"Averaging over frames {avg_start_frame+1}-{n_frames} "
          f"(last {avg_fraction*100:.0f}% of trajectory, {avg_start_time:.2f}-{avg_end_time:.2f} ps)")

    # Average densities
    avg_all = np.mean(density_all[avg_start_frame:], axis=0)
    avg_sel1 = np.mean(density_sel1[avg_start_frame:], axis=0)
    avg_sel2 = np.mean(density_sel2[avg_start_frame:], axis=0)
    avg_sel3 = np.mean(density_sel3[avg_start_frame:], axis=0)

    # Convert to molar concentrations
    box_xy_area = u.dimensions[0] * u.dimensions[1]
    bin_volume = box_xy_area * bin_size
    bin_volume_L = bin_volume * 1e-27
    N_A = 6.022e23

    conc_sel1 = avg_sel1 / (N_A * bin_volume_L)
    conc_sel2 = avg_sel2 / (N_A * bin_volume_L)
    conc_sel3 = avg_sel3 / (N_A * bin_volume_L)

    # Save profiles
    time_range_str = f"{avg_start_time:.0f}_{avg_end_time:.0f}ps"
    np.savez(f"{output_prefix}_density_profiles_{time_range_str}.npz",
             z=z, avg_all_density=avg_all, avg_sel1_density=avg_sel1,
             avg_sel2_density=avg_sel2, avg_sel3_density=avg_sel3,
             selection1=selection1, selection2=selection2, selection3=selection3)

    np.savez(f"{output_prefix}_concentration_profiles_{time_range_str}.npz",
             z=z, sel1_concentration=conc_sel1, sel2_concentration=conc_sel2,
             sel3_concentration=conc_sel3, selection1=selection1,
             selection2=selection2, selection3=selection3)

    print(f"Saved averaged density and concentration profiles to {output_prefix}_*.npz")

    return z, avg_all, avg_sel1, avg_sel2, avg_sel3, conc_sel1, conc_sel2, conc_sel3, \
           selection1, selection2, selection3, avg_start_time, avg_end_time


# ---------------------------- MAIN EXECUTION ----------------------------
# Usage (paper: 3000 frames of 1 ns; early = frames 0-1500, late = frames 1500-3000):
#   python density_profiles.py --labels k40 mv40 --prefix first  --start 0    --end 1500
#   python density_profiles.py --labels k40 mv40 --prefix second --start 1500 --end 3000
# Run inside the simulation folder (needs start_minimized.pdb and output_two_species.xtc).
# Writes <prefix>_concentration_profiles_<A>_<B>_<t0>_<t1>ps.csv (+ .npz, .png).
if __name__ == "__main__":
    import argparse
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ap = argparse.ArgumentParser()
    ap.add_argument("--labels", nargs=2, required=True, help="names of species A and B, e.g. k40 mv40")
    ap.add_argument("--prefix", default="first")
    ap.add_argument("--start", type=int, default=0, help="first frame")
    ap.add_argument("--end", type=int, default=None, help="last frame (exclusive)")
    ap.add_argument("--structure", default="start_minimized.pdb")
    ap.add_argument("--trajectory", default="output_two_species.xtc")
    ap.add_argument("--bin", type=float, default=10.0, help="bin size (Angstrom)")
    a = ap.parse_args()

    sel1_label, sel2_label = a.labels
    sel3_label = "LIP"
    sel1, sel2, sel3 = "segid A*", "segid B*", "resname LIP"
    output_prefix = a.prefix

    z, all_density, sel1_density, sel2_density, sel3_density, conc_sel1, conc_sel2, conc_sel3, \
    selection1, selection2, selection3, avg_start_time, avg_end_time = center_slab_with_analysis(
        structure=a.structure, trajectory=a.trajectory, output_prefix=output_prefix,
        selection1=sel1, selection2=sel2, selection3=sel3,
        bin_size=a.bin, start=a.start, end=a.end, step=1, avg_fraction=1.0)

    time_range_str = f"{avg_start_time:.0f}_{avg_end_time:.0f}ps"
    z_nm = z / 10.0
    mask = z_nm <= 120.0
    df_concentration = pd.DataFrame({
        'Z_position_nm': z_nm[mask],
        'Z_position_A': z[mask],
        f'{sel1_label}_concentration_mol_L': conc_sel1[mask],
        f'{sel2_label}_concentration_mol_L': conc_sel2[mask],
        f'{sel3_label}_concentration_mol_L': conc_sel3[mask]
    })
    csv_filename = f'{output_prefix}_concentration_profiles_{sel1_label}_{sel2_label}_{time_range_str}.csv'
    df_concentration.to_csv(csv_filename, index=False)
    print(f"Saved concentration data to {csv_filename}")

    plt.figure(figsize=(3, 3))
    plt.plot(z, conc_sel1, label=sel1_label, color='green')
    plt.plot(z, conc_sel2, label=sel2_label, color='purple')
    plt.plot(z, conc_sel3, label=sel3_label, color='red')
    plt.xlabel('Z position (Å)', fontsize=8)
    plt.ylabel('Concentration (mol/L)', fontsize=8)
    plt.legend(fontsize=6)
    plt.tick_params(labelsize=7)
    plt.tight_layout()
    plt.savefig(f'{output_prefix}_concentration_profiles_{sel1_label}_{sel2_label}_{time_range_str}.png', dpi=300)
    plt.close()
