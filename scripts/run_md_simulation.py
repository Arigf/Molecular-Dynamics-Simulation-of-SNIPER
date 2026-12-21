"""Reconstructed SNIPER protocol using the July 2026 OpenMM handoff and Methods."""
import argparse
import random
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit as u

ROOT = Path(__file__).resolve().parents[1]
SYSTEMS = ("OsDEP1-PM-Full", "OsDEP1-PM-Split", "OsDEP1-MM17-Full", "OsDEP1-MM17-Split")
TARGET = 310.15*u.kelvin
DT = 2*u.femtoseconds
PRODUCTION_STEPS = 150_000_000
INTERVAL = 50_000


RESTRAIN_BACKBONE_ATOMS = {"N", "CA", "C", "O", "P", "OP1", "OP2", "O3'", "O5'", "C3'", "C4'", "C5'"}
CATALYTIC_RESIDUES = {832, 925, 1180}


def is_heavy(atom) -> bool:
    return atom.element is not None and atom.element.symbol != "H"


def should_restrain(atom) -> bool:
    residue = atom.residue
    if residue.name == "MG":
        return True
    if residue.chain.id == "A" and int(residue.id) in CATALYTIC_RESIDUES:
        return is_heavy(atom)
    return atom.name in RESTRAIN_BACKBONE_ATOMS


def relax(model, ff, platform, properties, iterations):
    """Restrained pre-solvation relaxation from the OpenMM handoff."""
    system = ff.createSystem(model.topology, nonbondedMethod=app.NoCutoff,
                             constraints=app.HBonds)
    restraint = mm.CustomExternalForce("500*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for key in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(key)
    for atom in model.topology.atoms():
        if should_restrain(atom):
            restraint.addParticle(atom.index, model.positions[atom.index].value_in_unit(u.nanometer))
    system.addForce(restraint)
    ctx = mm.Context(system, mm.VerletIntegrator(DT), platform, properties)
    ctx.setPositions(model.positions)
    mm.LocalEnergyMinimizer.minimize(ctx, maxIterations=iterations)
    state = ctx.getState(positions=True, energy=True)
    model.positions = state.getPositions()
    print("Pre-solvation relaxation", state.getPotentialEnergy(), flush=True)


def solvate(model, ff):
    """Neutralize with K+, then replace bulk waters with the two salts."""
    model.addSolvent(ff, model="tip3p", padding=1.2*u.nanometer,
                     boxShape="cube", positiveIon="K+", neutralize=True)
    xyz = np.asarray(model.positions.value_in_unit(u.nanometer))
    side = model.topology.getUnitCellDimensions()[0].value_in_unit(u.nanometer)
    mg, k = [round(c * side**3 * 0.602214076) for c in (0.0025, 0.0375)]
    elements = [app.element.magnesium]*mg + [app.element.potassium]*k
    elements += [app.element.chlorine]*(2*mg + k)
    waters, other = [], []
    for r in model.topology.residues():
        if r.name == "HOH":
            waters.append(r)
        else:
            other.extend(a.index for a in r.atoms())
    random.shuffle(waters)
    chosen, points = [], []
    occupied = xyz[other]
    for water in waters:
        point = xyz[next(water.atoms()).index]
        delta = occupied - point
        delta -= side*np.rint(delta/side)
        if np.min(np.sum(delta**2, axis=1)) < 0.5**2:
            continue
        chosen.append(water)
        points.append(mm.Vec3(*point))
        occupied = np.vstack((occupied, point))
        if len(points) == len(elements):
            break
    if len(points) != len(elements):
        raise ValueError("Insufficient bulk water for salts")
    model.delete(chosen)
    chain = model.topology.addChain()
    for element, point in zip(elements, points):
        name = element.symbol.upper()
        residue = model.topology.addResidue(name, chain)
        model.topology.addAtom(name, element, residue)
        model.positions.append(point*u.nanometer)
    print("Salt pairs (MgCl2, KCl):", mg, k, flush=True)


def run(name, platform, root, smoke):
    folder = root / "trajectories" / name
    folder.mkdir(parents=True, exist_ok=False)
    top = root / "solute_topologies" / (name+".pdb")
    top.parent.mkdir(parents=True, exist_ok=True)
    pdb = app.PDBFile(str(ROOT/"data"/"raw_pdb"/name/(name+".pdb")))
    ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
    model = app.Modeller(pdb.topology, pdb.positions)
    model.addHydrogens(ff, pH=7.0)
    props = {"Precision": "mixed"} if platform == "CUDA" else {}
    device = mm.Platform.getPlatformByName(platform)
    relax(model, ff, device, props, 50 if smoke else 500)
    subset = list(range(model.topology.getNumAtoms()))
    with top.open("x") as f:
        app.PDBFile.writeFile(model.topology, model.positions, f, keepIds=True)
    solvate(model, ff)
    system = ff.createSystem(model.topology, nonbondedMethod=app.PME,
                             nonbondedCutoff=1*u.nanometer, constraints=app.HBonds,
                             rigidWater=True, ewaldErrorTolerance=5e-4)
    nb = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    charge = sum(nb.getParticleParameters(i)[0].value_in_unit(u.elementary_charge)
                 for i in range(nb.getNumParticles()))
    if abs(charge) > 1e-4:
        raise ValueError(f"Nonneutral box: {charge}")
    print(name, platform, "atoms", system.getNumParticles(), flush=True)
    # Handoff backbone, catalytic heavy atom and Mg restraints, solute only.
    force = mm.CustomExternalForce("0.5*(kb*b+ks*(1-b))*periodicdistance(x,y,z,x0,y0,z0)^2")
    for key in ("kb", "ks"):
        force.addGlobalParameter(key, 0.0)
    for key in ("b", "x0", "y0", "z0"):
        force.addPerParticleParameter(key)
    for atom in model.topology.atoms():
        if atom.index >= len(subset):
            break
        if atom.element != app.element.hydrogen:
            pos = model.positions[atom.index].value_in_unit(u.nanometer)
            force.addParticle(atom.index, [int(should_restrain(atom)), *pos])
    system.addForce(force)
    pressure = mm.MonteCarloBarostat(1*u.atmosphere, TARGET, 0)
    system.addForce(pressure)
    integrator = mm.LangevinMiddleIntegrator(10*u.kelvin, 1/u.picosecond, DT)
    sim = app.Simulation(model.topology, system, integrator, device, props)
    ctx = sim.context
    ctx.setPositions(model.positions)

    def save(stage):
        state = ctx.getState(positions=True, energy=True)
        energy = state.getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
        if not np.isfinite(energy):
            raise ValueError(stage)
        print(stage, energy, flush=True)
        model.topology.setPeriodicBoxVectors(state.getPeriodicBoxVectors())
        with (folder/f"{stage}.pdb").open("w") as f:
            app.PDBFile.writeFile(model.topology, state.getPositions(), f)

    save("solvated")
    for stage, kb, ks in [("em_solvent", 1000, 1000), ("em_interface", 1000, 0),
                          ("em_full", 0, 0)]:
        ctx.setParameter("kb", kb)
        ctx.setParameter("ks", ks)
        sim.minimizeEnergy(maxIterations=50 if smoke else 500)
        save(stage)
    ctx.setParameter("kb", 1000)
    ctx.setVelocitiesToTemperature(10*u.kelvin)
    for temperature in np.linspace(10, 310.15, 20):
        integrator.setTemperature(float(temperature)*u.kelvin)
        sim.step(1 if smoke else 500)
    save("nvt")
    pressure.setFrequency(25)
    ctx.reinitialize(preserveState=True)
    sim.step(25 if smoke else 25000)
    save("npt_restrained")
    ctx.setParameter("kb", 0)
    sim.step(25 if smoke else 10000)
    save("npt_free")
    sim.currentStep = 0
    ctx.setTime(0*u.picosecond)
    sim.saveState(str(folder/"production_start.xml"))
    (folder/"system.xml").write_text(mm.XmlSerializer.serialize(system))
    interval = 2 if smoke else INTERVAL
    sim.reporters.append(app.DCDReporter(str(folder/"prod_0001_solute.dcd"), interval,
                                         atomSubset=subset, enforcePeriodicBox=False))
    sim.reporters.append(app.StateDataReporter(str(folder/"production.csv"), interval,
                         step=True, time=True, temperature=True, potentialEnergy=True,
                         density=True, volume=True))
    sim.reporters.append(app.CheckpointReporter(str(folder/"production.chk"), interval*10))
    sim.step(4 if smoke else PRODUCTION_STEPS)
    sim.saveCheckpoint(str(folder/"production.chk"))
    save("final")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("system", choices=SYSTEMS)
    parser.add_argument("--platform", choices=["CPU", "CUDA"], default="CUDA")
    parser.add_argument("--output", type=Path, default=ROOT/"runs")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    run(args.system, args.platform, args.output/"smoke" if args.smoke else args.output, args.smoke)
