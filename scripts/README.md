# Molecular-Dynamics-Simulation-of-SNIPER

## System preparation

Initial structures of the four Cas12a-crRNA-DNA complexes (OsDEP1-PM-Full, OsDEP1-PM-Split, OsDEP1-MM17-Full and OsDEP1-MM17-Split) were generated using AlphaFold3 and processed to remove steric clashes and unfavorable atomic contacts. The 5’ termini of the split crRNA fragments were modeled as 5’-OH ends. Two catalytic Mg²⁺ ions were positioned in the RuvC catalytic pocket by local structural alignment to the reference Cas12a structure (PDB ID: 8SFO).

## Solvation and ion placement

Each complex was centered in a cubic periodic box with 1.2 nm of solvent padding and solvated with TIP3P water. MgCl₂ and KCl were added at nominal concentrations of 2.5 mM and 37.5 mM, respectively. Additional K⁺ ions were introduced to ensure charge neutrality.

## Simulation settings

MD simulations were performed using OpenMM 8.5.2 with the AMBER14 all-atom force field and the TIP3P water model. Calculations were accelerated on NVIDIA GPUs using the CUDA platform with mixed precision. Long-range electrostatic interactions were treated using the particle mesh Ewald (PME) method with a real-space cutoff of 1.0 nm and an Ewald error tolerance of 5 × 10⁻⁴. Nonbonded interactions used a 1.0 nm cutoff. Bonds involving hydrogen atoms were constrained, rigid water was used, and periodic boundary conditions were applied in all three dimensions.

## Energy minimization and equilibration

Each system underwent staged energy minimization of solvent molecules and ions, interfacial regions and the entire system. This was followed by 20 ps of NVT heating to 310.15 K, 50 ps of restrained NPT density equilibration and 20 ps of unrestrained NPT equilibration at 310.15 K and 1 atm.

## Production simulations

Following equilibration, a single 300-ns production MD simulation was performed for each system under unrestrained NPT conditions at 310.15 K and 1 atm, using an integration time step of 2 fs. Production trajectories were recorded in DCD format for subsequent structural analyses.

## Running the reconstructed protocol

[run_md_simulation.py](run_md_simulation.py) adapts the July 2026 handoff restraint selection and follows the supplied Methods. The original production driver was unavailable. Reconstruction choices include pH 7 for hydrogen placement, bulk-water replacement for salt placement, harmonic restraints of 1,000 kJ mol⁻¹ nm⁻², a Langevin middle integrator (1 ps⁻¹), and a Monte Carlo barostat every 25 steps. Minimization progressively releases solute heavy atoms, retaining backbone, catalytic and magnesium restraints in the intermediate stage. Heating starts at 10 K.

Before adding water, the driver applies the handoff's restrained, nonperiodic minimization to the hydrogenated structure. It then builds the periodic system and performs the three solvent-phase minimization stages.

Run from the repository root with OpenMM 8.5.2. Replace the system name for each complex.

```bash
python scripts/run_md_simulation.py OsDEP1-PM-Split --smoke
python scripts/run_md_simulation.py OsDEP1-PM-Split
```

CUDA mixed precision is the default. Use `--platform CPU` for CPU execution. The short test writes to `runs/smoke/`. Each full run writes a matched solute PDB in `runs/solute_topologies/` and a 3,000-frame DCD, stage structures, production state, checkpoint and final coordinates in `runs/trajectories/<system>/`. Use a fresh `--output` directory for a repeat.

## RMSD analysis

[trajectory_io.py](trajectory_io.py) reads the saved production trajectories. [calculate_ruvc_pocket_backbone_rmsd.py](calculate_ruvc_pocket_backbone_rmsd.py) calculates separate RMSDs for the RuvC pocket and protein backbone relative to the first selected frame (20 ns). The analysis includes 20–300 ns at 0.1 ns intervals.

After all four new runs, set `CAS12A_MD_ROOT` to the absolute path of `runs/`. For archived data, follow the [input setup](../README.md) using the original matching topologies. Run from the repository root.

```bash
python scripts/calculate_ruvc_pocket_backbone_rmsd.py
```

Time series and summary CSV files are saved in `scripts/outputs/ruvc_pocket_backbone_rmsd/`.
