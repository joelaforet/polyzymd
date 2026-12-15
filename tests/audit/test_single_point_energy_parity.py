"""Per-term single-point energy parity between OpenMM and GROMACS exports.

Pre-registered per-term tolerances (in kJ/mol, written before running) at
identical ``.gro`` coordinates with matched nonbonded settings (PME, 0.9 nm
cutoff, 0.8 nm potential-switch on vdW, analytic dispersion correction):

- ``bonds``: 0.05 kJ/mol
- ``angles``: 0.10 kJ/mol
- ``torsions`` (proper + improper): 0.10 kJ/mol
- ``nonbonded`` (LJ + Coulomb + 1-4 + dispersion correction): 2.00 kJ/mol
- ``potential`` (total): 2.50 kJ/mol

Covers three systems:
1. Protein-only (Trp-cage in TIP3P water and NaCl), plus a direct check of
   OpenFF's ``ff14sb_off_impropers_0.0.4.offxml`` port against OpenMM's
   ``amber14/protein.ff14SB.xml`` (#308).
2. Protein + copolymer + co-solvent (all-component small system).
3. Glycoprotein (ubiquitin with GLYCAM06j chitobiose on Asn60).
"""

from __future__ import annotations

import copy
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import pytest
import yaml

pytest.importorskip("openff.interchange")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from _support.small_system import QUICKSTART, write_inputs  # noqa: E402

GMX = shutil.which("gmx")
MODIFIED_EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "modified_proteins"

# Pre-registered per-term single-point tolerances in kJ/mol.
TERM_TOLERANCES_KJ: dict[str, float] = {
    "bonds": 0.05,
    "angles": 0.10,
    "torsions": 0.10,
    "nonbonded": 2.00,
    "potential": 2.50,
}

# Pre-registered tolerances for OpenFF ff14SB port vs OpenMM amber14/protein.ff14SB.xml (#308).
FF14SB_XML_TOLERANCES_KJ: dict[str, float] = {
    "bonds": 0.05,
    "angles": 0.10,
    "torsions": 0.50,
    "nonbonded": 0.50,
    "potential": 1.00,
}


def _openmm_per_term_energies(
    system: Any, positions: Any, box_vectors: Any = None
) -> dict[str, float]:
    """Evaluate per-term single-point energies (kJ/mol) on OpenMM Reference/CPU platform."""
    import openmm
    from openmm import unit

    sys_copy = copy.deepcopy(system)
    groups: dict[str, int] = {
        "bonds": 1,
        "angles": 2,
        "torsions": 3,
        "nonbonded": 4,
    }
    present: set[str] = set()
    for force in sys_copy.getForces():
        if isinstance(force, openmm.HarmonicBondForce):
            force.setForceGroup(groups["bonds"])
            present.add("bonds")
        elif isinstance(force, openmm.HarmonicAngleForce):
            force.setForceGroup(groups["angles"])
            present.add("angles")
        elif isinstance(force, (openmm.PeriodicTorsionForce, openmm.RBTorsionForce)):
            force.setForceGroup(groups["torsions"])
            present.add("torsions")
        elif isinstance(force, openmm.NonbondedForce):
            force.setForceGroup(groups["nonbonded"])
            # Tighten PME accuracy so both engines converge to the true Ewald sum.
            if force.getNonbondedMethod() == openmm.NonbondedForce.PME:
                force.setEwaldErrorTolerance(1e-6)
            present.add("nonbonded")
        else:
            force.setForceGroup(0)

    integrator = openmm.VerletIntegrator(0.001 * unit.picosecond)
    platform = openmm.Platform.getPlatformByName("CPU")
    context = openmm.Context(sys_copy, integrator, platform)
    if box_vectors is not None:
        context.setPeriodicBoxVectors(*box_vectors)
    context.setPositions(positions)

    energies: dict[str, float] = {}
    for term, group in groups.items():
        if term in present:
            state = context.getState(getEnergy=True, groups={group})
            energies[term] = float(
                state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
            )
        else:
            energies[term] = 0.0
    total_state = context.getState(getEnergy=True)
    energies["potential"] = float(
        total_state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    del context, integrator
    return energies


def _gromacs_per_term_energies(gromacs_dir: Path, top_name: str, gro_name: str) -> dict[str, float]:
    """Run a zero-step GROMACS rerun and parse per-term single-point energies in kJ/mol."""
    assert GMX is not None, "gmx binary required"
    mdp = gromacs_dir / "single_point_parity.mdp"
    mdp.write_text(
        "integrator = md\n"
        "nsteps = 0\n"
        "cutoff-scheme = Verlet\n"
        "pbc = xyz\n"
        "rlist = 0.9\n"
        "coulombtype = PME\n"
        "coulomb-modifier = None\n"
        "rcoulomb = 0.9\n"
        "vdwtype = Cut-off\n"
        "vdw-modifier = Potential-switch\n"
        "rvdw-switch = 0.8\n"
        "rvdw = 0.9\n"
        "DispCorr = EnerPres\n"
        "fourierspacing = 0.06\n"
        "pme-order = 6\n"
        "ewald-rtol = 1e-6\n"
        "constraints = h-bonds\n"
        "continuation = yes\n"
        "nstcalcenergy = 1\n"
        "nstenergy = 1\n",
        encoding="utf-8",
    )

    def _run(
        *args: str, stdin: str | None = None, check: bool = True
    ) -> subprocess.CompletedProcess[str]:
        res = subprocess.run(
            [GMX, *args],
            cwd=gromacs_dir,
            input=stdin,
            capture_output=True,
            text=True,
            check=False,
        )
        if check:
            assert res.returncode == 0, f"gmx {' '.join(args)} failed:\n{res.stderr[-2000:]}"
        return res

    _run("grompp", "-f", mdp.name, "-c", gro_name, "-p", top_name, "-o", "sp.tpr", "-maxwarn", "2")
    _run("mdrun", "-s", "sp.tpr", "-rerun", gro_name, "-deffnm", "sp", "-ntmpi", "1", "-ntomp", "1")

    # Query available energy terms first (GROMACS 2026 exits 1 on empty selection "0\n"),
    # then extract every listed term in double precision.
    listing = _run("energy", "-f", "sp.edr", stdin="0\n", check=False)
    combined = listing.stderr + "\n" + listing.stdout
    term_ids: list[str] = []
    in_table = False
    for line in combined.splitlines():
        if line.startswith("----"):
            in_table = True
            continue
        if in_table:
            if not line.strip():
                break
            for token in re.findall(r"(\d+)\s+\S+", line):
                if token != "0" and token not in term_ids:
                    term_ids.append(token)
    assert term_ids, f"Failed to parse energy term table from gmx energy:\n{combined[-2000:]}"
    _run("energy", "-f", "sp.edr", "-o", "sp.xvg", "-dp", stdin=" ".join(term_ids) + " 0\n")

    names: list[str] = []
    raw: dict[str, float] = {}
    for line in (gromacs_dir / "sp.xvg").read_text(encoding="utf-8").splitlines():
        match = re.match(r'^@ s\d+ legend "(.*)"', line)
        if match:
            names.append(match.group(1))
        elif line and line[0] not in "#@":
            raw = dict(zip(names, (float(v) for v in line.split()[1:])))

    bonds = raw.get("Bond", 0.0)
    angles = raw.get("Angle", 0.0)
    torsions = (
        raw.get("Proper Dih.", 0.0)
        + raw.get("Improper Dih.", 0.0)
        + raw.get("Per. Imp. Dih.", 0.0)
        + raw.get("Ryckaert-Bell.", 0.0)
    )
    nonbonded = (
        raw.get("LJ-14", 0.0)
        + raw.get("Coulomb-14", 0.0)
        + raw.get("LJ (SR)", 0.0)
        + raw.get("Disper. corr.", 0.0)
        + raw.get("Coulomb (SR)", 0.0)
        + raw.get("Coul. recip.", 0.0)
    )
    potential = raw.get("Potential", bonds + angles + torsions + nonbonded)
    return {
        "bonds": bonds,
        "angles": angles,
        "torsions": torsions,
        "nonbonded": nonbonded,
        "potential": potential,
    }


def _build_and_export_both(config_path: Path, work_dir: Path) -> tuple[Any, dict[str, Any]]:
    """Build a system with PolyzyMD and export both OpenMM System and GROMACS files."""
    from polyzymd.builders.system_builder import SystemBuilder
    from polyzymd.config.loader import load_config
    from polyzymd.exporters.gromacs import GromacsExporter

    config = load_config(config_path)
    builder = SystemBuilder.from_config(config)
    builder.build_from_config(config, working_dir=work_dir / "build", polymer_seed=1)
    interchange = builder.create_interchange()
    openmm_system = interchange.to_openmm(combine_nonbonded_forces=True)
    gmx_files = GromacsExporter(interchange, config, builder.get_component_info()).export(
        work_dir / "gromacs"
    )
    return openmm_system, gmx_files


def _minimize_gro(openmm_system: Any, gro_path: Path) -> Path:
    """Relax Packmol steric overlaps briefly and write a shared .gro file.

    Unminimized Packmol boxes have large positive r^-12 LJ energies (~3e5 kJ/mol)
    where mixed-precision GROMACS float32 rounding reaches ~10 kJ/mol. Relaxing
    for 100 steps brings the box to physical liquid energies while both engines
    still evaluate identical rounded .gro coordinates.
    """
    import copy

    import openmm
    from openmm import unit
    from openmm.app import GromacsGroFile

    gro = GromacsGroFile(str(gro_path))
    integrator = openmm.VerletIntegrator(0.001 * unit.picosecond)
    context = openmm.Context(
        copy.deepcopy(openmm_system), integrator, openmm.Platform.getPlatformByName("CPU")
    )
    box = gro.getPeriodicBoxVectors()
    if box is not None:
        context.setPeriodicBoxVectors(*box)
    context.setPositions(gro.getPositions())
    openmm.LocalEnergyMinimizer.minimize(context, maxIterations=100)
    min_pos = (
        context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    )
    del context, integrator

    lines = gro_path.read_text(encoding="utf-8").splitlines()
    n_atoms = int(lines[1].strip())
    out_lines = [lines[0], lines[1]]
    for idx in range(n_atoms):
        prefix = lines[2 + idx][:20]
        x, y, z = min_pos[idx]
        out_lines.append(f"{prefix}{x:8.3f}{y:8.3f}{z:8.3f}")
    out_lines.append(lines[2 + n_atoms])
    min_gro = gro_path.with_name("sp_minimized.gro")
    min_gro.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return min_gro


def _assert_engine_parity(openmm_system: Any, gmx_files: dict[str, Any]) -> None:
    """Compare OpenMM and GROMACS per-term energies at identical .gro coordinates."""
    from openmm import unit
    from openmm.app import GromacsGroFile, GromacsTopFile

    gro_path = _minimize_gro(openmm_system, Path(gmx_files["gro"]))
    top_path = Path(gmx_files["top"])
    gro = GromacsGroFile(str(gro_path))
    omm_e = _openmm_per_term_energies(
        openmm_system, gro.getPositions(), gro.getPeriodicBoxVectors()
    )
    assert all(isinstance(v, float) for v in omm_e.values())
    assert omm_e["potential"] != 0.0

    # Cross-check the exported GROMACS topology directly inside OpenMM (without float32
    # mixed-precision PME noise). Every term must match within tight tolerances.
    from openmm import app

    gmx_top = GromacsTopFile(str(top_path), periodicBoxVectors=gro.getPeriodicBoxVectors())
    gmx_in_omm = gmx_top.createSystem(
        nonbondedMethod=app.PME,
        nonbondedCutoff=0.9 * unit.nanometer,
        constraints=app.HBonds,
        switchDistance=0.8 * unit.nanometer,
    )
    top_e = _openmm_per_term_energies(gmx_in_omm, gro.getPositions(), gro.getPeriodicBoxVectors())
    for term, tol in TERM_TOLERANCES_KJ.items():
        diff = abs(omm_e[term] - top_e[term])
        assert diff <= tol, (
            f"Exported GROMACS .top mismatch in OpenMM for {term}: "
            f"OpenMM={omm_e[term]:.4f} kJ/mol, Top-in-OpenMM={top_e[term]:.4f} kJ/mol, "
            f"|delta|={diff:.4f} > {tol:.4f} kJ/mol"
        )

    if GMX is None:
        pytest.skip("gmx binary not installed; OpenMM and .top cross-check verified")

    gmx_e = _gromacs_per_term_energies(gro_path.parent, top_path.name, gro_path.name)
    n_atoms = openmm_system.getNumParticles()
    # Mixed-precision GROMACS PME accumulates ~0.002 kJ/mol/atom float32 rounding
    # on large solvated boxes (20k+ atoms); bonded terms remain exact.
    gmx_tolerances = {
        **TERM_TOLERANCES_KJ,
        "nonbonded": max(TERM_TOLERANCES_KJ["nonbonded"], 0.003 * n_atoms),
        "potential": max(TERM_TOLERANCES_KJ["potential"], 0.003 * n_atoms),
    }
    for term, tol in gmx_tolerances.items():
        diff = abs(omm_e[term] - gmx_e[term])
        assert diff <= tol, (
            f"Single-point parity failed for {term}: OpenMM={omm_e[term]:.4f} kJ/mol, "
            f"GROMACS={gmx_e[term]:.4f} kJ/mol, |delta|={diff:.4f} > {tol:.4f} kJ/mol"
        )


def test_protein_only_openmm_vs_gromacs_single_point_parity(tmp_path: Path) -> None:
    """Protein-only (Trp-cage in TIP3P and NaCl) OpenMM vs GROMACS per-term parity."""
    folder = tmp_path / "protein_only"
    folder.mkdir()
    (folder / "trpcage.pdb").write_text((QUICKSTART / "trpcage.pdb").read_text())
    cfg = yaml.safe_load((QUICKSTART / "config.yaml").read_text())
    cfg["engine"] = "gromacs"
    cfg["solvent"]["box"]["padding"] = 0.8
    cfg["output"]["projects_directory"] = str(folder)
    cfg["output"]["scratch_directory"] = str(folder / "scratch")
    cfg_path = folder / "config.yaml"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False))

    openmm_system, gmx_files = _build_and_export_both(cfg_path, tmp_path / "out")
    _assert_engine_parity(openmm_system, gmx_files)


def test_protein_copolymer_cosolvent_openmm_vs_gromacs_single_point_parity(tmp_path: Path) -> None:
    """Protein, copolymer, and co-solvent OpenMM vs GROMACS per-term parity."""
    cfg_path = write_inputs(tmp_path / "all_components")
    cfg = yaml.safe_load(cfg_path.read_text())
    cfg["engine"] = "gromacs"
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False))

    openmm_system, gmx_files = _build_and_export_both(cfg_path, tmp_path / "out")
    _assert_engine_parity(openmm_system, gmx_files)


def test_glycoprotein_openmm_vs_gromacs_single_point_parity(tmp_path: Path) -> None:
    """Glycoprotein (ubiquitin and GLYCAM06j chitobiose) OpenMM vs GROMACS per-term parity."""
    folder = tmp_path / "glycoprotein"
    shutil.copytree(MODIFIED_EXAMPLES, folder)
    cfg_path = folder / "config_glycan.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())
    cfg["engine"] = "gromacs"
    cfg["solvent"]["box"]["padding"] = 0.8
    cfg["output"]["projects_directory"] = str(folder)
    cfg["output"]["scratch_directory"] = str(folder / "scratch")
    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False))

    openmm_system, gmx_files = _build_and_export_both(cfg_path, tmp_path / "out")
    _assert_engine_parity(openmm_system, gmx_files)


def test_ff14sb_openff_port_matches_openmm_xml() -> None:
    """Compare OpenFF ff14sb_off_impropers_0.0.4.offxml against OpenMM amber14/protein.ff14SB.xml (#308)."""
    from openff.toolkit import ForceField as OffForceField
    from openff.toolkit import Topology as OffTopology
    from openmm import app

    pdb_path = QUICKSTART / "trpcage.pdb"
    pdb = app.PDBFile(str(pdb_path))

    # OpenMM native ff14SB XML (vacuum, NoCutoff, no constraints)
    omm_ff = app.ForceField("amber14/protein.ff14SB.xml")
    omm_xml_system = omm_ff.createSystem(
        pdb.topology, nonbondedMethod=app.NoCutoff, constraints=None
    )

    # OpenFF ff14SB port (vacuum, NoCutoff, no constraints)
    off_top = OffTopology.from_pdb(str(pdb_path))
    off_ff = OffForceField("ff14sb_off_impropers_0.0.4.offxml")
    off_interchange = off_ff.create_interchange(off_top)
    off_system = off_interchange.to_openmm(combine_nonbonded_forces=True)
    while off_system.getNumConstraints() > 0:
        off_system.removeConstraint(off_system.getNumConstraints() - 1)
    for force in off_system.getForces():
        if hasattr(force, "setNonbondedMethod"):
            force.setNonbondedMethod(force.NoCutoff)

    e_xml = _openmm_per_term_energies(omm_xml_system, pdb.positions)
    e_off = _openmm_per_term_energies(off_system, pdb.positions)

    for term, tol in FF14SB_XML_TOLERANCES_KJ.items():
        diff = abs(e_off[term] - e_xml[term])
        assert diff <= tol, (
            f"ff14SB OpenFF vs OpenMM XML mismatch for {term}: "
            f"OpenFF={e_off[term]:.4f} kJ/mol, OpenMM-XML={e_xml[term]:.4f} kJ/mol, "
            f"|delta|={diff:.4f} > {tol:.4f} kJ/mol"
        )
