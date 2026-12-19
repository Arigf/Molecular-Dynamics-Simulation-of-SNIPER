# Molecular Dynamics Simulation of SNIPER

Molecular dynamics data for four LbCas12a OsDEP1 systems:

- `OsDEP1-PM-Full`: perfect match, full-length crRNA
- `OsDEP1-PM-Split`: perfect match, split crRNA
- `OsDEP1-MM17-Full`: mismatch at protospacer position 17, full-length crRNA
- `OsDEP1-MM17-Split`: mismatch at protospacer position 17, split crRNA

The four starting structures are in `data/raw_pdb/`. See `SYSTEM_DESCRIPTION.md` for chain and register definitions.

## Trajectory archive

`Cas12a-split-crRNA-MD100-300ns.rar` is stored as two Git LFS parts in the repository root. Download both parts, concatenate them in numeric order, and verify the reconstructed RAR SHA-256:

`3b34c531a1cd5cc60eaae2fad178dbae0018a52a17bc935ccdad4bd6d8c229ed`

The archive contains 13 solute-only DCD trajectory segments under the four full system names. Three systems have `prod_0001_100ns_solute.dcd` and `prod_0002_200ns_solute.dcd`; `OsDEP1-MM17-Split` has seven segments ending in `prod_0007_200ns_solute.dcd`. Segment names describe durations, not a complete standalone production script. The archive does not include topology, solute atom-index files, or production simulation scripts.

## Analysis status

`analysis_202608/` contains legacy first-batch analysis code configured for the 20-100 ns window and older system labels. It has not been validated against the archived 300 ns segments. Do not treat it as a 300 ns production or analysis script.

## MD method

LbCas12a complexes were predicted with AlphaFold3 (v3.0.3) using LbCas12a, target DNA, and crRNA inputs. Simulations used OpenMM 8.5.2, Amber14, TIP3P water, PME electrostatics, a 1.0 nm nonbonded cutoff, HBonds constraints, a 2 fs timestep, 310.15 K, and 1 atm. Each system underwent staged minimization, 20 ps NVT heating, 50 ps restrained NPT equilibration, and 20 ps unrestrained NPT equilibration. The reported production target was 300 ns per system.
