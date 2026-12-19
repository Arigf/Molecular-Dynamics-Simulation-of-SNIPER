#!/usr/bin/env python3
"""Stream 300 ns OsDEP1 DCD segments and calculate backbone and RuvC RMSD."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import MDAnalysis as mda
import numpy as np


SYSTEMS = (
    "OsDEP1-PM-Full",
    "OsDEP1-PM-Split",
    "OsDEP1-MM17-Full",
    "OsDEP1-MM17-Split",
)
CATALYTIC_RESIDUES = (832, 925, 1180)
FRAME_NS = 0.1
EXPECTED_FRAMES = 3000


def rmsd(moving: np.ndarray, reference: np.ndarray) -> float:
    moving_centered = moving - moving.mean(axis=0)
    reference_centered = reference - reference.mean(axis=0)
    u, _, vt = np.linalg.svd(moving_centered.T @ reference_centered)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(u @ vt)
    aligned = moving_centered @ u @ correction @ vt
    return float(np.sqrt(np.mean(np.sum((aligned - reference_centered) ** 2, axis=1))))


def analyze(system: str, trajectory_root: Path, topology_root: Path, writer: csv.DictWriter, start_ns: float) -> int:
    system_dir = trajectory_root / system
    segments = sorted(system_dir.glob("prod_*_solute.dcd"))
    if not segments:
        raise FileNotFoundError(f"{system}: no DCD segments in {system_dir}")

    topology_path = topology_root / f"{system}.pdb"
    if not topology_path.is_file():
        raise FileNotFoundError(f"{system}: matching solute topology required at {topology_path}")

    universe = mda.Universe(str(topology_path), [str(path) for path in segments])
    if len(universe.trajectory) != EXPECTED_FRAMES:
        raise ValueError(f"{system}: expected {EXPECTED_FRAMES} frames for 300 ns, got {len(universe.trajectory)}")

    protein = universe.select_atoms("protein and backbone")
    if not len(protein):
        raise ValueError(f"{system}: protein backbone selection is empty")

    pocket = universe.select_atoms("protein and resid 832 925 1180 and not name H*")
    magnesium = universe.select_atoms("name MG Mg mg")
    if not len(pocket):
        raise ValueError(f"{system}: catalytic residue selection is empty: {CATALYTIC_RESIDUES}")
    pocket_indices = np.concatenate((pocket.indices, magnesium.indices))
    pocket_atoms = universe.atoms[pocket_indices]

    universe.trajectory[0]
    protein_reference = protein.positions.astype(np.float64).copy()
    pocket_reference = pocket_atoms.positions.astype(np.float64).copy()
    written = 0
    for frame in universe.trajectory:
        time_ns = frame.frame * FRAME_NS
        if time_ns < start_ns:
            continue
        writer.writerow({
            "system": system,
            "time_ns": f"{time_ns:.1f}",
            "protein_backbone_rmsd_A": f"{rmsd(protein.positions, protein_reference):.6f}",
            "catalytic_pocket_rmsd_A": f"{rmsd(pocket_atoms.positions, pocket_reference):.6f}",
            "protein_backbone_atom_count": len(protein),
            "catalytic_pocket_atom_count": len(pocket_atoms),
        })
        written += 1
    return written


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--trajectory-root", required=True, type=Path, help="Directory containing the four OsDEP1 system directories")
    parser.add_argument("--topology-root", required=True, type=Path, help="Directory containing matching solute topology PDBs named <system>.pdb")
    parser.add_argument("--output", type=Path, default=Path("osdep1_300ns_rmsd.csv"))
    parser.add_argument("--start-ns", type=float, default=20.0)
    args = parser.parse_args()
    if not 0 <= args.start_ns < 300:
        parser.error("--start-ns must be at least 0 and less than 300")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    fields = ("system", "time_ns", "protein_backbone_rmsd_A", "catalytic_pocket_rmsd_A", "protein_backbone_atom_count", "catalytic_pocket_atom_count")
    with args.output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for system in SYSTEMS:
            count = analyze(system, args.trajectory_root, args.topology_root, writer, args.start_ns)
            print(f"{system}: {count} frames")
    print(args.output)


if __name__ == "__main__":
    main()

