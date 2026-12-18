
# need the msm_2005 environment for the notebook

import os
import pdb
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import mdshare
import pexpect
import random
from itertools import product
import glob 
import deeptime
import random
import mdtraj as md

#============================
def feat_ca_distances(trajectory, topology):
    feat = coordinates.featurizer(topology)
    ca_indices = [a.index for a in mdtraj.load(topology).topology.atoms if a.name == "CA"]
    pairs = [(i, j) for i, j in itertools.combinations(ca_indices, 2)] #itertools.combination generates unique paires of CA
    feat.add_distances(pairs,periodic=False)
    ca_dist = coordinates.load(trajectory,features=feat)

    # Normalize distances
    ca_dist = scaler.fit_transform(ca_dist)
    return ca_dist


#============================

def compute_rmsd(trajectory, topology, reference):
    traj = md.load(trajectory, top=topology)
    rmsd = md.rmsd(target=traj, reference=md.load(reference),frame=0)
    return rmsd,traj

def plot_rmsd(rmsd,features_output_path,save_gf=True,comment=""):
    # Plot RMSD histogram
    plt.figure(figsize=(10,5))
    plt.hist(rmsd, bins=100, density=True)
    plt.xlabel('RMSD (nm)')
    plt.ylabel('Density')
    plt.title('RMSD Histogram')
    plt.grid()
    if save_gf:
        plt.savefig(os.path.join(features_output_path, "RMSD_Histogram{comment}.png"), dpi=300)
        plt.savefig(os.path.join(features_output_path, f"RMSD_Histogram{comment}.svg"), dpi=300)
        print(f"RMSD histogram saved to {features_output_path}")
    plt.show()
    plt.close()

    # Plot RMSD over time
    plt.figure(figsize=(10,5))
    plt.plot(rmsd)
    plt.xlabel('Time (ns)')
    plt.ylabel('RMSD (nm)')
    plt.title('RMSD over Time')
    plt.grid()
    if save_gf:
        plt.savefig(os.path.join(features_output_path, f"RMSD_Over_Time{comment}.png"), dpi=300)
        plt.savefig(os.path.join(features_output_path, f"RMSD_Over_Time{comment}.svg"), dpi=300)
        print(f"RMSD over time saved to {features_output_path}")
    plt.show()
    plt.close()


#============================

def pmf_calculation(x,y):
    xy = np.vstack([x, y])
    kde = gaussian_kde(xy)
    pmf = -kT * np.log(kde(xy))
    # Normalize the PMF
    pmf -= np.min(pmf)
    #pmf /= np.max(pmf)
    return pmf


#============================
def dictionary_residue_ranges(DOMAINS):
    domains_idx = {}
    for domain, ranges in DOMAINS.items():
        print(f"{domain} : {ranges}")
        domains_idx[domain] = []
        for start, end in ranges:
            domains_idx[domain].extend(range(start-1, end))  # shift by 1 to match zero-based indexing
    return domains_idx

#============================
def domain_atom_indices(top, ranges):
    """Return mdtraj atom indices for 1-based inclusive residue ranges."""
    sel = []
    for a in top.atoms:
        r = a.residue.resSeq
        if any(lo <= r <= hi for lo, hi in ranges):
            sel.append(a.index)
    return np.array(sel)

#============================

def domain_backbone_indices(top, ranges):
    idx = domain_atom_indices(top, ranges)
    names = ["N", "CA", "C", "O"]
    bb = [i for i in idx if top.atom(i).name in names]
    return np.array(sorted(bb))




#============================
def visualize_trajectory_with_vmd(pdb_file, trajnames):
    """
    Visualize a trajectory using VMD.
    
    Parameters:
    traj_filename (list of str): The trajectory filenames to visualize.
    pdb_file (str): Path to the PDB file for the structure.
    """

    vmd = pexpect.spawn("vmd") # Ou "/chemin/vers/le/programme"
    vmd.expect("vmd > ")
    for filename in trajnames:
        if not os.path.exists(filename):
            print(f"File {filename} does not exist. Skipping.")
            continue
        if not os.path.exists(pdb_file):
            print(f"PDB file {pdb_file} does not exist. Skipping.")
            continue
        if filename.endswith(".dcd"):
            vmd.sendline(f"mol load pdb {pdb_file} dcd {filename}")
            vmd.expect("vmd > ")
            vmd.sendline("mol representation NewCartoon ")
            vmd.expect("vmd > ")
            vmd.sendline("mol color Structure ")
            vmd.expect("vmd > ")
            vmd.sendline("mol addrep top ")
            vmd.expect("vmd > ")
        else:
            print(f"File {filename} is not a DCD file. Skipping.")
    return vmd

    # Helper functions for computing features and distances between domains

#============================
def com_xyz(traj, MASSES, atom_idx):
    """ Compute the center of mass of a set of atoms in a trajectory.
        
        Inputs
        traj : mdtraj.Trajectory object
        MASSES : array-like of atomic masses for the atoms in the trajectory
        atom_idx : array-like of atom indices for which to compute the center of mass
        
        Output
        Returns an array of shape (n_frames, 3) 
        with the center of mass coordinates for each frame.
    """
    m = MASSES[atom_idx]
    return (traj.xyz[:, atom_idx] * m[None, :, None]).sum(axis=1) / m.sum()
#============================

def feat_BB_positions(traj, atom_idx):
    """
        Compute the backbone positions of the protein for a trajectory.
        Inputs
        traj : mdtraj.Trajectory object
        atom_idx : array-like of atom indices for which to compute the backbone positions
        
        Output  
        returns an array of shape (n_frames, n_atoms, 3) 
        with the backbone positions for each frame.
    """
    return traj.xyz[:, atom_idx]


#============================
def feat_com_distances(traj, MASSES, DOMAINS, ATOMS, dnames = [("LID","CORE"), ("NMP","CORE"), ("NMP","LID")]):
    """
        Compute the center of mass distances between the three domains 
        (CORE, LID, NMP) for a trajectory.
        Inputs
        traj : mdtraj.Trajectory object
        MASSES : array-like of atomic masses for the atoms in the trajectory
        DOMAINS : dict of domain names and their corresponding atom indices
        ATOMS : dict of domain names and their corresponding atom indices
        dnames : list of tuples of domain name pairs 
        for which to compute distances 
        (default: [("LID","CORE"), ("NMP","CORE"), ("NMP","LID")])

        Output  
        returns an array of shape (n_frames, ndistances) 
        with the distances between the centers of mass of the three domains.
    """
    alldomains = []
    for a,b in dnames:
        if a not in DOMAINS or b not in DOMAINS:
            raise ValueError(f"Invalid domain names: {a}, {b}.")
        alldomains.append(a)
        alldomains.append(b)
    alldomains = set(alldomains)
    
    coms = {d: com_xyz(traj, MASSES, ATOMS[d]) for d in alldomains}
    distances = {}
    for a,b in dnames:
        if a not in coms or b not in coms:
            raise ValueError(f"Invalid domain names: {a}, {b}.")
        else :
            distances[f"d_{a}-{b}"] = np.linalg.norm(coms[a]-coms[b], axis=1)

    return distances


#============================

def feat_com_angles(traj, MASSES, DOMAINS, ATOMS, dnames = [("LID","CORE", "NMP")]):
    """
        Compute the center of mass angles between the three domains 
        (CORE, LID, NMP) for a trajectory.
        Inputs
        traj : mdtraj.Trajectory object
        MASSES : array-like of atomic masses for the atoms in the trajectory
        DOMAINS : dict of domain names and their corresponding atom indices
        ATOMS : dict of domain names and their corresponding atom indices
        dnames : list of tuples of domain name triplets 
        for which to compute angles 
        (default: [("LID","CORE", "NMP")])

        Output  
        returns an array of shape (n_frames, 3) 
        with the distances between the centers of mass of the three domains.
    """
    alldomains = []
    for a,b,c in dnames:
        if a not in DOMAINS or b not in DOMAINS or c not in DOMAINS:
            raise ValueError(f"Invalid domain names: {a}, {b}, {c}. Must be one  defined in DOMAINS.")
        alldomains.append(a)
        alldomains.append(b)
        alldomains.append(c)
    alldomains = set(alldomains)

    coms = {d: com_xyz(traj, MASSES, ATOMS[d]) for d in alldomains}
    angles = {}
    for a,b,c in dnames:
        if a not in coms or b not in coms:
            raise ValueError(f"Invalid domain names: {a}, {b}. Must be one of 'CORE', 'LID', 'NMP'.")
        else :
            vab = coms[a] - coms[b]
            vcb = coms[c] - coms[b]
            print(f"Computing angle between {a}-{b}-{c} with vectors vab shape {vab.shape} and vcb shape {vcb.shape}")
            dot_product = np.einsum('ij,ij->i', vab, vcb)
            print(f"Dot product shape: {dot_product.shape}")
            print(f"Norm ab shape: {np.linalg.norm(vab, axis=1).shape}")
            print(f"Norm cb shape: {np.linalg.norm(vcb, axis=1).shape}")
            norm_ab = np.linalg.norm(vab, axis=1)
            norm_cb = np.linalg.norm(vcb, axis=1)
            cos_theta = dot_product / (norm_ab * norm_cb)
            angles[f"a_{a}-{b}-{c}"] = cos_theta

    return angles