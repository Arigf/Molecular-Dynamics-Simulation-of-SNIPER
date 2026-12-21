#!/usr/bin/env python3
"""Load saved SNIPER trajectories for the 300 ns analysis."""

from __future__ import annotations

import os
from pathlib import Path

import mdtraj as md
import numpy as np


SYSTEMS = ("OsDEP1-PM-Full", "OsDEP1-PM-Split", "OsDEP1-MM17-Full", "OsDEP1-MM17-Split")

ROOT = Path(os.getenv("CAS12A_MD_ROOT", Path(__file__).resolve().parents[1]))
PROD = ROOT / ("trajectories" if "CAS12A_MD_ROOT" in os.environ and (ROOT / "trajectories").is_dir()
               else "Cas12a-split-crRNA-MD100-300ns")
TOPOLOGIES = ROOT / "solute_topologies"


def repair_nucleic_bonds(topology) -> None:
    for chain in topology.chains:
        residues = list(chain.residues)
        if residues and residues[0].is_nucleic:
            for left, right in zip(residues[:-1], residues[1:]):
                o3 = next((atom for atom in left.atoms if atom.name in {"O3'", "O3*"}), None)
                p = next((atom for atom in right.atoms if atom.name == "P"), None)
                if o3 is not None and p is not None:
                    topology.add_bond(o3, p)


def load_frames(system: str, topology):
    """Combine ordered DCD segments on the common 0.1 ns time grid."""
    paths = sorted((PROD / system).glob("prod_*_solute.dcd"))
    if not paths:
        raise FileNotFoundError(f"No production trajectories in {PROD / system}")
    chunks = []
    for index, path in enumerate(paths, 1):
        if int(path.name.split("_")[1]) != index:
            raise ValueError(f"{system}: missing or duplicate segment at {path}")
        chunk = md.load_dcd(str(path), top=topology)
        if system == "OsDEP1-MM17-Split" and len(paths) == 7 and index <= 5:
            if chunk.n_frames != 20:
                raise ValueError(f"Expected 20 frames in {path}")
            # These five 1 ns segments start at 0.05 ns and save twice as often.
            chunk = chunk[1::2]
        chunks.append(chunk)
    trajectory = md.join(chunks, discard_overlapping_frames=False)
    if trajectory.n_frames != 3000:
        raise ValueError(f"{system}: expected 3000 frames, got {trajectory.n_frames}")
    trajectory.time = np.arange(1, 3001) * 100.0  # ps
    return trajectory


def load_system(system: str, start_ns: float = 20.0, end_ns: float = 300.0,
                stride_ns: float = 0.1):
    """Return trajectory, topology and times in ns, including both endpoints."""
    if system not in SYSTEMS:
        raise ValueError(f"Unknown system: {system}")
    if not 0 <= start_ns <= end_ns <= 300:
        raise ValueError("Invalid analysis window")
    step = round(stride_ns * 10)
    if step < 1 or not np.isclose(step, stride_ns * 10):
        raise ValueError("Stride must be a positive multiple of 0.1 ns")
    topology = md.load_pdb(str(TOPOLOGIES / f"{system}.pdb")).topology
    repair_nucleic_bonds(topology)
    trajectory = load_frames(system, topology)
    times = trajectory.time / 1000.0
    mask = np.flatnonzero((times >= start_ns) & (times <= end_ns))[::step]
    if not mask.size:
        raise ValueError("No frames in the requested window")
    trajectory = trajectory[mask]
    selected_times = times[mask]
    molecules = list(topology.find_molecules())
    anchor = max(molecules, key=len)
    trajectory = trajectory.image_molecules(
        anchor_molecules=[anchor],
        other_molecules=[mol for mol in molecules if mol is not anchor],
        make_whole=True,
    )

    return trajectory, topology, selected_times


def atom_indices(topology, predicate) -> np.ndarray:
    return np.array([atom.index for atom in topology.atoms if predicate(atom)], dtype=int)


def residue_heavy_atoms(topology, chain_id: str, resseq: int) -> np.ndarray:
    return atom_indices(
        topology,
        lambda atom: (
            atom.residue.chain.chain_id == chain_id
            and atom.residue.resSeq == resseq
            and atom.element is not None
            and atom.element.symbol != "H"
        ),
    )
