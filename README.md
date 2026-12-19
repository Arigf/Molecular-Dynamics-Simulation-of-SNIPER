# Molecular Dynamics Simulation of SNIPER

Systems: `OsDEP1-PM-Full`, `OsDEP1-PM-Split`, `OsDEP1-MM17-Full`, `OsDEP1-MM17-Split`.

Starting structures: `data/raw_pdb/`. Trajectories: `Cas12a-split-crRNA-MD100-300ns.rar.part001` and `Cas12a-split-crRNA-MD100-300ns.rar.part002`.

On Windows, reconstruct the archive:

```cmd
copy /b Cas12a-split-crRNA-MD100-300ns.rar.part001+Cas12a-split-crRNA-MD100-300ns.rar.part002 Cas12a-split-crRNA-MD100-300ns.rar
```

Extract the RAR. Install the analysis dependencies from `analysis_202608/environment/requirements.txt`. Place matching solute topology PDBs named `<system>.pdb` in one directory, then run:

```bash
python analysis_202608/analysis_scripts/analyze_osdep1_300ns.py --trajectory-root Cas12a-split-crRNA-MD100-300ns --topology-root path/to/solute_topologies --output osdep1_300ns_rmsd.csv
```
