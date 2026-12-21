# System Description

This dataset contains the Cas12a MD systems used to compare full-length versus split crRNA and perfect-match versus M17-mismatch guide-target hybrids.

## Systems
 
 `OsDEP1-PM-Full` : Full-length crRNA with perfect-match guide-target pairing. 
 
 `OsDEP1-PM-Split` : Split crRNA with perfect-match guide-target pairing. 
 
 `OsDEP1-MM17-Full` : Full-length crRNA with a mismatch at protospacer position 17.
 
 `OsDEP1-MM17-Split` : Split crRNA with a mismatch at protospacer position 17.
 

## Chain identifiers

The starting PDBs use A for Cas12a, D for target DNA, E for full-length crRNA or the first fragment, F for the second fragment in split systems and M for magnesium. DNA residue D21 is C in PM and G in MM17.

## Analysis register

In the original analysis numbering, chain B is target DNA and chain C contains guide positions 1–44 (1–34 in split systems). Chain D residues 1–10 in the split topology correspond to guide positions 35–44. Guide positions 14–44 map to target residues B50–B20 (64 minus the guide position). Positions 1–13 have no mapped target residue in this register.

## MD Setup

The simulations used OpenMM 8.5.2 with:

- `amber14-all.xml`
- `amber14/tip3p.xml`
- TIP3P water
- PME electrostatics
- 1.0 nm nonbonded cutoff
- HBonds constraints and rigid water
- 310.15 K
- 1 atm
- 2 fs timestep
- nominal 2.5 mM MgCl2 and 37.5 mM KCl

The production trajectories are solute-only DCD files. Use the matching solute topology for each trajectory as described in the [README](README.md).
