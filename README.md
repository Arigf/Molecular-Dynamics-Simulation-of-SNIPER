# Molecular-Dynamics-Simulation-of-SNIPER

Systems: `OsDEP1-PM-Full`, `OsDEP1-PM-Split`, `OsDEP1-MM17-Full`, `OsDEP1-MM17-Split`.

Starting structures: `data/raw_pdb/`. Trajectories: `Cas12a-split-crRNA-MD100-300ns.rar.part001` and `Cas12a-split-crRNA-MD100-300ns.rar.part002`.

## New 300 ns simulation

```bash
python -m pip install -r scripts/environment/requirements.txt
python scripts/run_md_simulation.py OsDEP1-PM-Full
```

[Reconstructed protocol and output files](scripts/README.md#running-the-reconstructed-protocol)

## Archived trajectory analysis

On Windows, reconstruct the archive:

```cmd
copy /b Cas12a-split-crRNA-MD100-300ns.rar.part001+Cas12a-split-crRNA-MD100-300ns.rar.part002 Cas12a-split-crRNA-MD100-300ns.rar
```

Extract the RAR in the repository root. Place each matching production solute PDB in `solute_topologies/<system>.pdb` with atoms in DCD order.

```bash
python -m pip install -r scripts/environment/requirements.txt
python scripts/calculate_ruvc_pocket_backbone_rmsd.py
```

[Simulation methods and analysis](scripts/README.md)
