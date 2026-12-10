"""
Simulation runner for executing MD simulations with OpenMM.

This module handles running equilibration and production phases
with configurable parameters, reporters, and checkpoint management.
"""

from __future__ import annotations

import json
import logging
import os
from dataclasses import asdict
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Literal, Optional, Tuple, Union

from polyzymd.utils.version import record_provenance, runtime_provenance

if TYPE_CHECKING:
    import openmm
    from openmm import XmlSerializer
    from openmm import unit as omm_unit
    from openmm.app import CheckpointReporter, DCDReporter, PDBFile, Simulation, StateDataReporter

    from polyzymd.config.schema import (
        EquilibrationStageConfig,
        SimulationConfig,
        SimulationPhasesConfig,
    )
    from polyzymd.core.atom_groups import AtomGroupResolver
    from polyzymd.core.parameters import SimulationParameters
else:
    openmm = None
    XmlSerializer = None
    omm_unit = None
    CheckpointReporter = None
    DCDReporter = None
    PDBFile = None
    Simulation = None
    StateDataReporter = None

LOGGER = logging.getLogger(__name__)


def _require_npt_pressure(stages: List[Any], pressure: float | None) -> None:
    """Raise ``ValueError`` if an NPT stage in ``stages`` has no pressure to run at.

    NVT stages run no barostat and need no pressure, so ``None`` is valid when
    no stage is NPT. PolyzyMD never assumes a pressure for an NPT stage.
    """
    from polyzymd.config.schema import Ensemble

    if pressure is not None:
        return
    npt = [stage.name for stage in stages if stage.ensemble == Ensemble.NPT]
    if npt:
        raise ValueError(
            f"NPT equilibration stage(s) {', '.join(npt)} need a pressure "
            "(thermodynamics.pressure), but none was given"
        )


# Phase types
PhaseType = Literal["equilibration", "production"]

# Force constant (kJ/mol/nm^2) of the harmonic bond that stands in for a constraint
# between a frozen heavy atom and a mobile hydrogen while minimizing on the frozen
# copy of the System.  OpenMM refuses constraints on massless particles, so the
# surrogate is what pulls the hydrogen onto its constraint length; the value is of
# the same order as a real X-H bond force constant, which leaves a residual well
# below CONSTRAINT_TOLERANCE_ANGSTROM.
CONSTRAINT_SURROGATE_FORCE_CONSTANT = 500000.0

# Largest constraint violation (Angstrom) tolerated in the minimized state before
# Context.applyConstraints is invoked to project the coordinates back onto the
# constraint manifold.
CONSTRAINT_TOLERANCE_ANGSTROM = 0.01

# Heavy atoms must not move during frozen minimization.  applyConstraints, if it
# has to run, redistributes a residual violation by inverse mass and so can nudge
# a heavy partner by roughly 1/12 of it; this is the ceiling checked afterwards.
FROZEN_HEAVY_DISPLACEMENT_TOLERANCE_ANGSTROM = 0.02

# A bond stretched beyond this fraction of its equilibrium length after
# minimization is torn, not strained: thermal fluctuations of a bond are a few
# percent of r0, and a 50 % stretch costs hundreds of kJ/mol even for a soft bond.
TORN_BOND_FRACTION = 0.5

# OpenMM stops when the RMS force reaches ``tolerance``.  The guard measures the
# same quantity after projecting out the constraint forces, which shifts it a
# little, so a run capped by ``max_iterations`` counts as converged within 25 %.
# An uncapped run is not held to this: with constraints, OpenMM finishes with
# stiff-restraint passes that can end well above the tolerance (rigid TIP3P
# water measured 0.9-2.2 x at tolerance 10 and 9-15 x at tolerance 1), and that
# state is what OpenMM itself returns as converged.
CONVERGENCE_SLACK = 1.25


class MinimizationFailed(RuntimeError):
    """Minimization ended in an unusable state; ``quality`` holds its measurements."""

    def __init__(self, message: str, quality: Dict[str, Any]) -> None:
        super().__init__(message)
        self.quality = quality


def _ensure_openmm_loaded() -> None:
    """Load OpenMM symbols used by the simulation runner lazily.

    Returns
    -------
    None
        The module globals are populated on first use.
    """
    global CheckpointReporter, DCDReporter, PDBFile, Simulation, StateDataReporter
    global XmlSerializer, omm_unit, openmm

    if openmm is not None:
        return

    import openmm as _openmm
    from openmm import XmlSerializer as _XmlSerializer
    from openmm import unit as _omm_unit
    from openmm.app import (
        CheckpointReporter as _CheckpointReporter,
    )
    from openmm.app import (
        DCDReporter as _DCDReporter,
    )
    from openmm.app import (
        PDBFile as _PDBFile,
    )
    from openmm.app import (
        Simulation as _Simulation,
    )
    from openmm.app import (
        StateDataReporter as _StateDataReporter,
    )

    openmm = _openmm
    XmlSerializer = _XmlSerializer
    omm_unit = _omm_unit
    CheckpointReporter = _CheckpointReporter
    DCDReporter = _DCDReporter
    PDBFile = _PDBFile
    Simulation = _Simulation
    StateDataReporter = _StateDataReporter


def production_dynamics(production: Any) -> Dict[str, Any]:
    """Return the ``run_production`` arguments the config's production phase sets.

    Parameters
    ----------
    production : SimulationPhaseConfig
        ``simulation_phases.production`` of the config.

    Returns
    -------
    dict
        ``ensemble``, ``thermostat``, ``friction`` (1/ps, the inverse of
        ``thermostat_timescale``) and ``barostat_frequency``.
    """
    return {
        "ensemble": production.ensemble.value,
        "thermostat": production.thermostat.value if production.thermostat else "LangevinMiddle",
        "friction": 1.0 / production.thermostat_timescale,
        "barostat_frequency": production.barostat_frequency,
    }


#: Files an interrupted segment leaves for the next one to resume from.
STALE_RESUME_FILES = (
    "INTERRUPTED",
    "interrupted_state.xml",
    "interrupted_system.xml",
    "interrupted_checkpoint.chk",
    "restart_state.xml",
    "restart_system.xml",
)


def _remove_stale_resume_files(phase_dir: Path, phase_name: str) -> Path | None:
    """Move the resume files of an earlier attempt at a segment that starts over.

    A segment that runs from its first step replaces the trajectory of any
    earlier attempt. That attempt's ``INTERRUPTED`` marker and saved states
    would otherwise stay beside the new files and make the segment look
    interrupted. They are moved into ``earlier-attempt-<UTC time>/`` in the
    segment folder, never deleted.

    Returns
    -------
    Path or None
        The folder they were moved to, or ``None`` when there were none.
    """
    from datetime import datetime, timezone

    stale = [phase_dir / name for name in STALE_RESUME_FILES if (phase_dir / name).exists()]
    if not stale:
        return None
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    target = phase_dir / f"earlier-attempt-{stamp}"
    suffix = 1
    while target.exists():
        target = phase_dir / f"earlier-attempt-{stamp}-{suffix}"
        suffix += 1
    target.mkdir()
    for path in stale:
        path.rename(target / path.name)
    LOGGER.warning(
        f"{phase_name} starts from its first step; moved "
        f"{', '.join(path.name for path in stale)} left by an earlier attempt to {target}"
    )
    return target


class SimulationRunner:
    """Runner for executing OpenMM molecular dynamics simulations.

    This class manages:
    - Equilibration and production phase execution
    - Checkpoint saving and state data reporting
    - Energy minimization
    - Unique force group assignment for energy decomposition

    Example:
        >>> runner = SimulationRunner(
        ...     topology=omm_topology,
        ...     system=omm_system,
        ...     positions=omm_positions,
        ...     working_dir="output/",
        ... )
        >>> runner.minimize()
        >>> runner.run_equilibration(temperature=300, config=sim_config.simulation_phases)
        >>> runner.run_production(temperature=300, duration_ns=100)
    """

    #: Seeds of the running production segment, recorded in ``progress.json``.
    _segment_seeds: Optional[Dict[str, int]] = None

    def __init__(
        self,
        topology: Any,
        system: openmm.System,
        positions: Any,
        working_dir: Union[str, Path],
        platform: str = "CUDA",
        precision: str = "mixed",
        device_index: str | None = None,
        replicate: int | None = None,
    ) -> None:
        """Initialize the SimulationRunner.

        Args:
            topology: OpenMM Topology.
            system: OpenMM System.
            positions: Initial positions with units.
            working_dir: Working directory for output files.
            platform: Compute platform (CUDA, OpenCL, CPU).
            replicate: The replicate number, which seeds the initial
                velocities and the thermostat noise of every phase
                (:func:`polyzymd.simulation.seeds.dynamics_seed`). ``None``
                lets OpenMM choose random seeds.
        """
        _ensure_openmm_loaded()

        self._topology = topology
        self._system = system
        self._positions = positions
        self._working_dir = Path(working_dir)
        self._platform_name = platform
        self._platform_precision = precision
        self._platform_device_index = device_index
        self._replicate = replicate

        self._simulation: Optional[Simulation] = None
        self._current_positions = positions
        self._current_velocities = None  # Carried between equilibration stages
        self._current_box_vectors = None  # Updated during NPT stages
        self._current_step_count = 0
        self._current_time = None
        self._history: Dict[str, Any] = {}
        # Reporter that tracks the frames written by the running production
        # segment; set by run_production().
        self._production_tracker: Any = None

        # Ensure working directory exists
        self._working_dir.mkdir(parents=True, exist_ok=True)

        # Apply unique force groups for energy decomposition
        self._impose_unique_force_groups()

    @property
    def simulation(self) -> Optional[Simulation]:
        """Get the current OpenMM Simulation object."""
        return self._simulation

    @property
    def working_dir(self) -> Path:
        """Get the working directory path."""
        return self._working_dir

    @property
    def history(self) -> Dict[str, Any]:
        """Get the simulation history."""
        return self._history

    def _impose_unique_force_groups(self) -> None:
        """Assign unique force groups to each force for energy decomposition."""
        from polyzymd.utils import impose_unique_force_groups

        impose_unique_force_groups(self._system)
        LOGGER.debug("Assigned unique force groups")

    def _get_platform(self) -> Any:
        """Get the compute platform selection.

        Returns:
            Resolved platform and Context properties.
        """
        _ensure_openmm_loaded()

        from polyzymd.simulation.platform import resolve_platform

        return resolve_platform(
            self._platform_name,
            precision=self._platform_precision,
            device_index=self._platform_device_index,
        )

    def _create_simulation(self, integrator: openmm.Integrator) -> Simulation:
        """Create a Simulation using the configured platform and properties."""
        selection = self._get_platform()
        return Simulation(
            self._topology,
            self._system,
            integrator,
            selection.platform,
            selection.properties,
        )

    def _create_integrator(
        self,
        temperature: float,
        friction: float = 1.0,
        timestep: float = 2.0,
        thermostat: str = "LangevinMiddle",
        phase: str | None = None,
    ) -> openmm.Integrator:
        """Create an integrator for the simulation.

        Args:
            temperature: Temperature in Kelvin.
            friction: Friction coefficient in 1/ps.
            timestep: Time step in femtoseconds.
            thermostat: Thermostat type.
            phase: The phase this integrator runs, such as
                ``"equilibration:0:0"``; with the replicate number it seeds
                the thermostat noise.

        Returns:
            OpenMM Integrator.
        """
        temp = temperature * omm_unit.kelvin
        fric = friction / omm_unit.picosecond
        dt = timestep * omm_unit.femtosecond

        if thermostat == "LangevinMiddle":
            integrator = openmm.LangevinMiddleIntegrator(temp, fric, dt)
        elif thermostat == "Langevin":
            integrator = openmm.LangevinIntegrator(temp, fric, dt)
        else:
            LOGGER.warning(f"Unknown thermostat {thermostat}, using LangevinMiddle")
            integrator = openmm.LangevinMiddleIntegrator(temp, fric, dt)
        seed = self._seed(phase)
        if seed is not None:
            integrator.setRandomNumberSeed(seed)
            LOGGER.info(f"Thermostat noise of {phase}: seed {seed}")
        return integrator

    def _seed(self, phase: str | None) -> int | None:
        """Return the seed of ``phase`` from the replicate number, or ``None`` without one."""
        if self._replicate is None or phase is None:
            return None
        from polyzymd.simulation.seeds import dynamics_seed

        return dynamics_seed(self._replicate, phase)

    def _set_velocities(self, temperature: float, phase: str) -> int:
        """Draw Maxwell-Boltzmann velocities at ``temperature`` K, seeded by the replicate number.

        Returns the seed, or 0 when OpenMM chose a random one.
        """
        seed = self._seed(f"velocities:{phase}")
        if seed is None:
            self._simulation.context.setVelocitiesToTemperature(temperature * omm_unit.kelvin)
            return 0
        self._simulation.context.setVelocitiesToTemperature(temperature * omm_unit.kelvin, seed)
        return seed

    def _add_barostat(
        self,
        pressure: float = 1.0,
        temperature: float = 300.0,
        frequency: int = 25,
        phase: str | None = None,
    ) -> None:
        """Add a Monte Carlo barostat to the system.

        Args:
            pressure: Pressure in atmospheres.
            temperature: Temperature in Kelvin.
            frequency: Update frequency in steps.
            phase: The phase the barostat runs in. With a replicate number,
                it seeds the barostat's random volume moves.
        """
        barostat = openmm.MonteCarloBarostat(
            pressure * omm_unit.atmosphere,
            temperature * omm_unit.kelvin,
            frequency,
        )
        seed = self._seed(None if phase is None else f"barostat:{phase}")
        if seed is not None:
            barostat.setRandomNumberSeed(seed)
        self._system.addForce(barostat)
        LOGGER.info(f"Added MC barostat: {pressure} atm, {temperature} K")

    def _remove_barostat(self) -> None:
        """Remove any barostat from the system."""
        forces_to_remove = []
        for i in range(self._system.getNumForces()):
            force = self._system.getForce(i)
            if isinstance(force, openmm.MonteCarloBarostat):
                forces_to_remove.append(i)

        for i in reversed(forces_to_remove):
            self._system.removeForce(i)
            LOGGER.debug("Removed barostat")

    def _solute_atom_indices(self) -> List[int]:
        """Indices of every protein and substrate atom (see ``AtomGroupResolver``)."""
        return self._resolve_atom_group("solute")

    def _solute_heavy_atom_indices(self) -> List[int]:
        """Indices of every non-hydrogen protein and substrate atom."""
        return self._resolve_atom_group("solute_heavy")

    def _resolve_atom_group(self, group_name: str) -> List[int]:
        """Resolve a predefined atom group against this runner's topology."""
        from polyzymd.core.atom_groups import AtomGroupResolver, SystemComponentInfo

        component_info = SystemComponentInfo.from_topology(self._topology)
        return AtomGroupResolver(self._topology, component_info).resolve(group_name)

    def _frozen_copy_of_system(self, frozen_indices: List[int]) -> openmm.System:
        """Return a copy of the System in which *frozen_indices* cannot move.

        The frozen set is the solute *heavy* atoms; solute hydrogens stay mobile so
        that the minimizer can pull them onto the force field's X-H constraint
        lengths.  OpenMM's minimizer leaves massless particles exactly where they
        are, but it refuses to build a Context for any constraint that involves a
        massless particle ("A constraint cannot involve a massless particle"), so a
        heavy--hydrogen constraint cannot simply be carried over into the copy.
        Dropping it outright is also wrong: with ``constraints=HBonds`` the force
        field emits no harmonic term for a constrained bond, so an unconstrained
        hydrogen has nothing holding it to its parent atom.  Each frozen--mobile
        constraint is therefore replaced by a stiff harmonic bond at the constraint
        distance, which reproduces the constraint to within the minimizer's
        tolerance; :meth:`minimize` then verifies the real System's constraints and
        applies them exactly if any residual remains.  Constraints whose two
        particles are both frozen are removed (they are satisfied trivially because
        neither atom moves); there are normally none, since every solute constraint
        involves a hydrogen.  The real System is untouched.
        """
        frozen_system = XmlSerializer.deserialize(XmlSerializer.serialize(self._system))
        frozen = set(frozen_indices)
        for index in frozen:
            frozen_system.setParticleMass(index, 0.0)

        surrogate = openmm.HarmonicBondForce()
        surrogate.setName("FrozenSoluteConstraintSurrogate")
        removed = 0
        replaced = 0
        for constraint_index in range(frozen_system.getNumConstraints() - 1, -1, -1):
            p1, p2, distance = frozen_system.getConstraintParameters(constraint_index)
            first_frozen = p1 in frozen
            second_frozen = p2 in frozen
            if first_frozen and second_frozen:
                frozen_system.removeConstraint(constraint_index)
                removed += 1
            elif first_frozen or second_frozen:
                frozen_system.removeConstraint(constraint_index)
                surrogate.addBond(p1, p2, distance, CONSTRAINT_SURROGATE_FORCE_CONSTANT)
                replaced += 1
        if replaced:
            frozen_system.addForce(surrogate)
        LOGGER.info("%d solute heavy atoms are fixed for minimization.", len(frozen))
        if replaced:
            LOGGER.info(
                "%d bonds between those atoms and mobile hydrogen are constrained to be "
                "stiff springs at the intended bond length.",
                replaced,
            )
        if removed:
            LOGGER.info("%d constraints between two fixed atoms are removed.", removed)
        return frozen_system

    @staticmethod
    def _max_displacement_angstrom(before: Any, after: Any, indices: List[int]) -> float:
        """Largest per-atom displacement (Angstrom) over *indices*."""
        import numpy as np

        if not indices:
            return 0.0
        a = np.asarray(before.value_in_unit(omm_unit.angstrom))[indices]
        b = np.asarray(after.value_in_unit(omm_unit.angstrom))[indices]
        return float(np.sqrt(((a - b) ** 2).sum(axis=1)).max())

    @staticmethod
    def _max_constraint_violation_angstrom(system: "openmm.System", positions: Any) -> float:
        """Largest |distance - constraint length| (Angstrom) over the System's constraints.

        Equilibration starts by setting these positions on a constrained integrator;
        a state whose constraints are violated can make CCMA diverge on the very
        first step ("Particle coordinate is NaN"), so the value is checked and
        logged before the minimized coordinates leave this method's caller.
        """
        import numpy as np

        count = system.getNumConstraints()
        if count == 0:
            return 0.0
        coordinates = np.asarray(positions.value_in_unit(omm_unit.angstrom))
        first = np.empty(count, dtype=int)
        second = np.empty(count, dtype=int)
        lengths = np.empty(count, dtype=float)
        for index in range(count):
            p1, p2, distance = system.getConstraintParameters(index)
            first[index] = p1
            second[index] = p2
            lengths[index] = distance.value_in_unit(omm_unit.angstrom)
        actual = np.sqrt(((coordinates[first] - coordinates[second]) ** 2).sum(axis=1))
        return float(np.abs(actual - lengths).max())

    @staticmethod
    def _bond_stretches(
        system: Any, positions_nm: Any, fixed: Any
    ) -> Tuple[Tuple[float, Any], Tuple[float, Any]]:
        """Most stretched unconstrained HarmonicBondForce bond, split by mobility.

        Returns ``((stretch, (a, b)), (stretch, (a, b)))``: the largest
        ``(r - r0) / r0`` over bonds with at least one atom free to move, and the
        largest over bonds whose two atoms are both *fixed*.  Minimization cannot
        change the second kind.
        """
        import numpy as np

        constrained = {
            frozenset(system.getConstraintParameters(i)[:2])
            for i in range(system.getNumConstraints())
        }
        mobile_worst: Tuple[float, Any] = (0.0, None)
        fixed_worst: Tuple[float, Any] = (0.0, None)
        for force in system.getForces():
            if not isinstance(force, openmm.HarmonicBondForce):
                continue
            for index in range(force.getNumBonds()):
                a, b, r0, _k = force.getBondParameters(index)
                if frozenset((a, b)) in constrained:
                    continue
                r0_nm = r0.value_in_unit(omm_unit.nanometer)
                if r0_nm <= 0:
                    continue
                stretch = float(np.linalg.norm(positions_nm[a] - positions_nm[b]) / r0_nm - 1.0)
                if a in fixed and b in fixed:
                    if stretch > fixed_worst[0]:
                        fixed_worst = (stretch, (a, b))
                elif stretch > mobile_worst[0]:
                    mobile_worst = (stretch, (a, b))
        return mobile_worst, fixed_worst

    @staticmethod
    def _atom_label(topology: Any, index: int) -> str:
        """``chain:RESnum:atom`` label of atom *index*."""
        atom = list(topology.atoms())[index]
        residue = atom.residue
        return f"{residue.chain.id}:{residue.name}{residue.id}:{atom.name}"

    @classmethod
    def _minimization_quality(
        cls, context: Any, system: Any, topology: Any, fixed: Any = ()
    ) -> Dict[str, Any]:
        """Convergence measure and the most stretched bond of a minimized state.

        ``rms_force`` is the quantity OpenMM 8.4's LocalEnergyMinimizer compares
        with its tolerance: ``sqrt(sum_i |F_i|^2 / N)``, where ``F_i`` is the
        full force vector on particle ``i`` and ``N`` counts every particle.
        Particles the minimizer cannot move -- massless ones (frozen atoms,
        virtual sites) and the indices in ``fixed`` -- contribute zero force but
        still count in ``N``.  ``max_force`` is the largest ``|F_i|``.

        The forces are first projected onto the constraint manifold: components
        along constrained bonds (rigid water, X-H constraints) are held by the
        constraints and never relax, so a converged state with rigid water still
        has a raw RMS force of hundreds of kJ/mol/nm. The projection uses
        OpenMM's own velocity constraints on ``F / m`` (massless atoms are left
        out), and the context's velocities are zeroed afterwards.

        ``worst_bond_stretch`` is the largest ``(r - r0) / r0`` over
        HarmonicBondForce terms between atoms that are not constrained and not
        both fixed; ``fixed_bond_stretch`` is the same over bonds whose two atoms
        are both fixed, which minimization cannot change.
        """
        import numpy as np

        state = context.getState(getForces=True, getPositions=True)
        raw = np.asarray(
            state.getForces(asNumpy=True).value_in_unit(
                omm_unit.kilojoule_per_mole / omm_unit.nanometer
            )
        )
        count = system.getNumParticles()
        masses = np.array(
            [system.getParticleMass(i).value_in_unit(omm_unit.dalton) for i in range(count)]
        )
        massive = masses > 0
        safe = np.where(massive, masses, 1.0)[:, None]
        if system.getNumConstraints():
            context.setVelocities(
                np.where(massive[:, None], raw / safe, 0.0)
                * (omm_unit.nanometer / omm_unit.picosecond)
            )
            context.applyVelocityConstraints(1e-8)
            projected = np.asarray(
                context.getState(getVelocities=True)
                .getVelocities(asNumpy=True)
                .value_in_unit(omm_unit.nanometer / omm_unit.picosecond)
            )
            forces = projected * np.where(massive, masses, 0.0)[:, None]
            context.setVelocities(np.zeros_like(raw) * (omm_unit.nanometer / omm_unit.picosecond))
        else:
            forces = raw
        immobile = ~massive
        fixed_set = {int(i) for i in fixed}
        if fixed_set:
            immobile[sorted(fixed_set)] = True
        forces = np.where(immobile[:, None], 0.0, forces)
        norms = np.linalg.norm(forces, axis=1)
        rms_force = float(np.sqrt((norms**2).sum() / count)) if count else 0.0
        max_force = float(norms.max()) if count else 0.0

        positions = np.asarray(state.getPositions(asNumpy=True).value_in_unit(omm_unit.nanometer))
        fixed_all = fixed_set | {int(i) for i in np.flatnonzero(~massive)}
        worst, fixed_worst = cls._bond_stretches(system, positions, fixed_all)

        def _names(pair: Any) -> Any:
            return None if pair is None else tuple(cls._atom_label(topology, i) for i in pair)

        return {
            "rms_force": rms_force,
            "max_force": max_force,
            "worst_bond_stretch": worst[0],
            "worst_bond": _names(worst[1]),
            "fixed_bond_stretch": fixed_worst[0],
            "fixed_bond": _names(fixed_worst[1]),
        }

    @staticmethod
    def _minimize_energy(simulation: Any, tolerance: float, max_iterations: int) -> None:
        """``simulation.minimizeEnergy`` that stops early when a signal arrives.

        A MinimizationReporter checks the interrupt flag after every L-BFGS
        iteration; an interrupted minimization raises GracefulExit, leaving the
        phase record unfinished so the next job minimizes again.
        """
        from polyzymd.simulation import signals

        class _InterruptReporter(openmm.MinimizationReporter):
            def __init__(self) -> None:
                super().__init__()
                self.stopped = False

            def report(self, iteration, x, grad, args):  # noqa: ARG002
                if signals.is_interrupted():
                    self.stopped = True
                    return True
                return False

        reporter = _InterruptReporter()
        simulation.minimizeEnergy(
            tolerance=tolerance * omm_unit.kilojoule_per_mole / omm_unit.nanometer,
            maxIterations=max_iterations,
            reporter=reporter,
        )
        if reporter.stopped:
            LOGGER.warning("Minimization stopped by a signal before it finished")
            raise signals.GracefulExit(signals.get_interrupt_signal())

    def _check_minimized(
        self,
        simulation: Any,
        system: Any,
        tolerance: float,
        capped: bool,
        fixed: Any = (),
    ) -> Dict[str, Any]:
        """Continue an unconverged or torn minimization once, then fail if it is still torn.

        A minimizer capped by ``max_iterations`` can stop far from a minimum, and
        a GPU minimization occasionally ends in a strained state with torn bonds;
        either one sends equilibration to NaN. A torn bond, or a *capped* run
        whose RMS force is above ``tolerance * CONVERGENCE_SLACK``, is continued
        to convergence once (uncapped); MinimizationFailed is raised if a bond is
        still torn. A torn bond between two fixed atoms cannot be repaired by
        minimizing, so it fails at once.
        """
        quality = self._minimization_quality(simulation.context, system, self._topology, fixed)
        self._refuse_torn_fixed_bond(quality)

        def _torn(q: Dict[str, Any]) -> bool:
            return q["worst_bond_stretch"] > TORN_BOND_FRACTION

        reminimized = False
        if _torn(quality) or (capped and quality["rms_force"] > tolerance * CONVERGENCE_SLACK):
            LOGGER.warning(
                "Minimization stopped before converging or with a torn bond (RMS force "
                "%.1f kJ/mol/nm, tolerance %.1f; worst bond %s stretched %.0f%%); "
                "continuing it to convergence",
                quality["rms_force"],
                tolerance,
                quality["worst_bond"],
                100 * quality["worst_bond_stretch"],
            )
            self._minimize_energy(simulation, tolerance, 0)
            reminimized = True
            quality = self._minimization_quality(simulation.context, system, self._topology, fixed)
            if _torn(quality):
                quality["reminimized"] = True
                raise MinimizationFailed(
                    "Energy minimization did not reach a usable state: RMS force "
                    f"{quality['rms_force']:.1f} kJ/mol/nm (tolerance {tolerance:.1f}), "
                    f"largest force {quality['max_force']:.1f} kJ/mol/nm, worst bond "
                    f"{quality['worst_bond']} stretched {100 * quality['worst_bond_stretch']:.0f}% "
                    f"over its equilibrium length (limit {100 * TORN_BOND_FRACTION:.0f}%). "
                    "Equilibration from this state would fail; check the structure "
                    "around those atoms.",
                    quality,
                )
        LOGGER.info(
            "Minimized state: RMS force %.2f kJ/mol/nm (tolerance %.1f), largest force "
            "%.1f kJ/mol/nm, worst bond stretch %.1f%%%s",
            quality["rms_force"],
            tolerance,
            quality["max_force"],
            100 * quality["worst_bond_stretch"],
            " after continuing the minimization" if reminimized else "",
        )
        if quality["rms_force"] > tolerance * CONVERGENCE_SLACK:
            LOGGER.info(
                "OpenMM's minimizer finished above the tolerance; this is usual with "
                "constraints, whose final stiff-restraint passes stop early"
            )
        quality["converged"] = True
        quality["reminimized"] = reminimized
        return quality

    @staticmethod
    def _refuse_torn_fixed_bond(quality: Dict[str, Any]) -> None:
        """Raise if a bond between two fixed atoms is torn; minimizing cannot fix it."""
        if quality["fixed_bond_stretch"] > TORN_BOND_FRACTION:
            failed = dict(quality)
            failed["worst_bond"] = quality["fixed_bond"]
            failed["worst_bond_stretch"] = quality["fixed_bond_stretch"]
            raise MinimizationFailed(
                "The input structure has a stretched bond between fixed solute atoms: "
                f"{quality['fixed_bond']} is {100 * quality['fixed_bond_stretch']:.0f}% over "
                f"its equilibrium length (limit {100 * TORN_BOND_FRACTION:.0f}%). Those "
                "atoms are held fixed during minimization, so it cannot repair the bond; "
                "fix the input structure.",
                failed,
            )

    def minimize(
        self,
        max_iterations: int = 0,
        tolerance: float = 10.0,
        *,
        freeze_solute: bool = True,
    ) -> float:
        """Run energy minimization.

        Args:
            max_iterations: Maximum iterations (0 = until convergence). A capped
                run that ends unconverged, or any run that leaves a torn bond,
                is continued to convergence once; a bond still torn after that
                raises MinimizationFailed.
            tolerance: Energy tolerance in kJ/mol/nm.
            freeze_solute: Hold every protein and substrate *heavy* atom fixed so
                that only solvent, polymers, and the solute hydrogens relax.  The
                prepared heavy-atom structure then enters equilibration with its
                coordinates unchanged; the method verifies this and raises if any
                frozen atom moved.  Solute hydrogens are deliberately left mobile
                so the minimizer can place them on the force field's X-H
                constraint lengths instead of keeping the input PDB's.

        Returns:
            Final potential energy in kJ/mol.

        Raises:
            RuntimeError: If ``freeze_solute`` is set and a frozen heavy atom moved.
            MinimizationFailed: If a bond stays torn after the continued run, or a bond
                between two frozen atoms is torn. The phase record keeps the
                measurements with ``converged`` false.
            GracefulExit: If a signal arrives during minimization.
        """
        from polyzymd.simulation.phase_state import phase_completed, write_phase_record
        from polyzymd.simulation.signals import GracefulExit, get_interrupt_signal, is_interrupted

        phase_dir = self._working_dir / "minimization"
        record_path = phase_dir / "phase.json"
        state_path = phase_dir / "minimized_state.xml"
        phase_dir.mkdir(exist_ok=True)

        if phase_completed(record_path) and state_path.exists():
            LOGGER.info("Loading completed minimization state from %s", state_path)
            integrator = openmm.VerletIntegrator(1.0 * omm_unit.femtosecond)
            simulation = self._create_simulation(integrator)
            simulation.loadState(str(state_path))
            state = simulation.context.getState(getEnergy=True, getPositions=True)
            self._current_positions = state.getPositions()
            self._current_box_vectors = state.getPeriodicBoxVectors()
            return state.getPotentialEnergy().value_in_unit(omm_unit.kilojoule_per_mole)

        write_phase_record(record_path, phase="minimization", status="started")
        if is_interrupted():
            raise GracefulExit(get_interrupt_signal())
        LOGGER.info("Running energy minimization")

        starting_positions = self._current_positions
        frozen_indices: List[int] = []
        hydrogen_indices: List[int] = []
        if freeze_solute:
            frozen_indices = self._solute_heavy_atom_indices()
            hydrogen_indices = sorted(set(self._solute_atom_indices()) - set(frozen_indices))
        integrator = openmm.VerletIntegrator(1.0 * omm_unit.femtosecond)

        try:
            simulation, quality, frozen_rmsd, hydrogen_displacement = self._minimize_phase(
                starting_positions,
                frozen_indices,
                hydrogen_indices,
                integrator,
                max_iterations,
                tolerance,
            )
        except MinimizationFailed as failure:
            q = failure.quality
            write_phase_record(
                record_path,
                phase="minimization",
                status="started",
                frozen_atoms=len(frozen_indices) if frozen_indices else None,
                rms_force=q["rms_force"],
                max_force=q["max_force"],
                worst_bond_stretch=q["worst_bond_stretch"],
                worst_bond=None if q["worst_bond"] is None else " - ".join(q["worst_bond"]),
                converged=False,
                reminimized=q.get("reminimized", False),
            )
            raise

        # Measure the state that is actually saved: the real System, after any
        # applyConstraints above, with the frozen heavy atoms counted as fixed.
        saved = self._minimization_quality(
            simulation.context, self._system, self._topology, frozen_indices
        )
        LOGGER.info(
            "Saved minimized state: RMS force %.2f kJ/mol/nm on the real System "
            "(tolerance %.1f), worst bond stretch %.1f%%",
            saved["rms_force"],
            tolerance,
            100 * saved["worst_bond_stretch"],
        )
        quality = {
            **saved,
            "converged": quality["converged"],
            "reminimized": quality["reminimized"],
        }

        # Get final state (including box vectors for proper handoff to equilibration)
        state = simulation.context.getState(getEnergy=True, getPositions=True)
        energy = state.getPotentialEnergy().value_in_unit(omm_unit.kilojoule_per_mole)
        self._current_positions = state.getPositions()
        self._current_box_vectors = state.getPeriodicBoxVectors()

        temporary_state = state_path.with_name(f".{state_path.name}.tmp")
        temporary_state.write_text(XmlSerializer.serialize(state))
        os.replace(temporary_state, state_path)
        write_phase_record(
            record_path,
            phase="minimization",
            status="completed",
            state_path=str(state_path.resolve()),
            frozen_atoms=len(frozen_indices) if frozen_indices else None,
            frozen_rmsd_angstrom=frozen_rmsd,
            hydrogen_max_displacement_angstrom=hydrogen_displacement,
            rms_force=quality["rms_force"],
            max_force=quality["max_force"],
            worst_bond_stretch=quality["worst_bond_stretch"],
            worst_bond=None if quality["worst_bond"] is None else " - ".join(quality["worst_bond"]),
            converged=quality["converged"],
            reminimized=quality["reminimized"],
        )

        LOGGER.info(f"Minimization complete: E = {energy:.2f} kJ/mol")
        if is_interrupted():
            # A signal that arrived after minimization finished is honored only
            # now, after the result is saved, so the next job does not redo it.
            raise GracefulExit(get_interrupt_signal())

        return energy

    def _minimize_phase(
        self,
        starting_positions: Any,
        frozen_indices: List[int],
        hydrogen_indices: List[int],
        integrator: Any,
        max_iterations: int,
        tolerance: float,
    ) -> Tuple[Any, Dict[str, Any], float | None, float | None]:
        """Minimize (on a frozen copy if *frozen_indices*) and enforce constraints.

        Returns the Simulation on the real System holding the minimized
        coordinates, the convergence measurements, and the frozen and hydrogen
        displacements (None without freezing).
        """
        frozen_rmsd: float | None = None
        hydrogen_displacement: float | None = None
        selection = self._get_platform()
        if frozen_indices:
            # Minimize on a copy in which the solute heavy atoms are massless (hence
            # fixed), then hand the relaxed solvent/polymer/hydrogen coordinates to
            # the real System.
            frozen_system = self._frozen_copy_of_system(frozen_indices)
            frozen_simulation = Simulation(
                self._topology, frozen_system, integrator, selection.platform, selection.properties
            )
            frozen_simulation.context.setPositions(starting_positions)
            # A torn bond between two frozen atoms cannot be minimized away.
            self._refuse_torn_fixed_bond(
                self._minimization_quality(frozen_simulation.context, frozen_system, self._topology)
            )
            self._minimize_energy(frozen_simulation, tolerance, max_iterations)
            quality = self._check_minimized(
                frozen_simulation, frozen_system, tolerance, capped=max_iterations > 0
            )
            minimized_positions = frozen_simulation.context.getState(
                getPositions=True
            ).getPositions()
            del frozen_simulation
            frozen_rmsd = self._max_displacement_angstrom(
                starting_positions, minimized_positions, frozen_indices
            )
            if frozen_rmsd > 1e-4:
                raise RuntimeError(
                    f"Frozen-solute minimization moved a solute heavy atom by "
                    f"{frozen_rmsd:.4f} A; the prepared structure must enter "
                    "equilibration unchanged."
                )
            hydrogen_displacement = self._max_displacement_angstrom(
                starting_positions, minimized_positions, hydrogen_indices
            )
            LOGGER.info(
                "Solute heavy atoms held fixed during minimization "
                "(max displacement %.2e A over %d atoms); %d solute hydrogens relaxed "
                "onto their constraint lengths (max displacement %.3f A)",
                frozen_rmsd,
                len(frozen_indices),
                len(hydrogen_indices),
                hydrogen_displacement,
            )
            integrator = openmm.VerletIntegrator(1.0 * omm_unit.femtosecond)
            simulation = self._create_simulation(integrator)
            simulation.context.setPositions(minimized_positions)
        else:
            simulation = self._create_simulation(integrator)
            simulation.context.setPositions(starting_positions)
            self._minimize_energy(simulation, tolerance, max_iterations)
            quality = self._check_minimized(
                simulation, self._system, tolerance, capped=max_iterations > 0
            )

        # Equilibration starts by setting these coordinates on a constrained
        # integrator, so the constraints of the *real* System must hold before the
        # positions leave this method.
        final_positions = simulation.context.getState(getPositions=True).getPositions()
        violation = self._max_constraint_violation_angstrom(self._system, final_positions)
        LOGGER.info(
            "Max constraint violation in the minimized state: %.5f A over %d constraints",
            violation,
            self._system.getNumConstraints(),
        )
        if violation > CONSTRAINT_TOLERANCE_ANGSTROM:
            # The minimizer holds constraints only approximately, so this is
            # routine: the coordinates are put back onto the exact lengths.
            simulation.context.applyConstraints(1e-6)
            final_positions = simulation.context.getState(getPositions=True).getPositions()
            corrected = self._max_constraint_violation_angstrom(self._system, final_positions)
            if corrected > CONSTRAINT_TOLERANCE_ANGSTROM:
                LOGGER.warning(
                    "Minimized state violates a constraint by %.5f A, and %.5f A remains "
                    "after applyConstraints (> %.3f A)",
                    violation,
                    corrected,
                    CONSTRAINT_TOLERANCE_ANGSTROM,
                )
            else:
                LOGGER.info(
                    "Minimized state was %.5f A off its constraints (> %.3f A); put back "
                    "onto them with applyConstraints (%.1e A remains)",
                    violation,
                    CONSTRAINT_TOLERANCE_ANGSTROM,
                    corrected,
                )
            if frozen_indices:
                # applyConstraints splits the correction by inverse mass, so a frozen
                # heavy atom can move by roughly 1/12 of the residual violation.
                frozen_rmsd = self._max_displacement_angstrom(
                    starting_positions, final_positions, frozen_indices
                )
                hydrogen_displacement = self._max_displacement_angstrom(
                    starting_positions, final_positions, hydrogen_indices
                )
                if frozen_rmsd > FROZEN_HEAVY_DISPLACEMENT_TOLERANCE_ANGSTROM:
                    raise RuntimeError(
                        f"Enforcing the constraints after frozen-solute minimization moved "
                        f"a solute heavy atom by {frozen_rmsd:.4f} A "
                        f"(> {FROZEN_HEAVY_DISPLACEMENT_TOLERANCE_ANGSTROM} A); "
                        "the prepared structure must enter equilibration unchanged."
                    )

        return simulation, quality, frozen_rmsd, hydrogen_displacement

    def run_equilibration(
        self,
        temperature: float,
        config: "SimulationPhasesConfig",
        pressure: float | None = None,
    ) -> Dict[str, Any]:
        """Run equilibration phase.

        Staged equilibration is required. Position
        restraints and temperature ramping are handled automatically.
        Component information is derived from the topology's chain IDs.

        Args:
            temperature: Temperature in Kelvin
            config: SimulationPhasesConfig containing equilibration stages
            pressure: Pressure in atmospheres for NPT stages (the config's
                ``thermodynamics.pressure``). ``None`` is allowed when every
                stage is NVT; an NPT stage without a pressure raises
                ``ValueError`` before any stage runs.

        Returns:
            Dictionary with equilibration results
        """
        from polyzymd.core.atom_groups import AtomGroupResolver, SystemComponentInfo

        LOGGER.info(
            f"Starting staged equilibration with {len(config.equilibration_stages)} stage(s):"
        )
        for i, stage in enumerate(config.equilibration_stages):
            restraint_info = (
                ", ".join(f"{r.group}@{r.force_constant:.0f}" for r in stage.position_restraints)
                or "none"
            )
            if stage.is_temperature_ramping:
                temp_info = (
                    f"{stage.temperature_start}K -> {stage.temperature_end}K, "
                    f"+{stage.temperature_increment:g} K every "
                    f"{stage.temperature_interval_steps} steps "
                    f"(derived duration {stage.resolved_duration:.6f} ns)"
                )
            else:
                temp_info = f"{stage.temperature}K"
            LOGGER.info(
                f"  Stage {i}: {stage.name} - {stage.resolved_duration:.6f} ns, "
                f"{stage.ensemble.value}, {temp_info}, restraints: [{restraint_info}]"
            )

        component_info = SystemComponentInfo.from_topology(self._topology)
        resolver = AtomGroupResolver(self._topology, component_info)

        return self.run_staged_equilibration(
            stages=config.equilibration_stages,
            atom_group_resolver=resolver,
            target_temperature=temperature,
            pressure=pressure,
        )

    def run_equilibration_stage(
        self,
        stage: "EquilibrationStageConfig",
        reference_positions: Any,
        atom_group_resolver: "AtomGroupResolver",
        stage_index: int,
        default_timestep: float = 2.0,
        default_friction: float = 1.0,
        resume_from_step: int = 0,
        resume_temperature: float | None = None,
        pressure: float | None = None,
    ) -> Dict[str, Any]:
        """Run a single equilibration stage with optional position restraints.

        This method runs one stage of a multi-stage equilibration protocol.
        It supports:
        - Position restraints on predefined atom groups
        - Temperature ramping (simulated annealing)
        - NVT or NPT ensembles
        - Graceful interruption and mid-stage resume

        Args:
            stage: EquilibrationStageConfig with stage settings
            reference_positions: Positions to restrain atoms to (typically post-minimization)
            atom_group_resolver: Resolver for predefined atom group names
            stage_index: Index of this stage (for output naming)
            default_timestep: Default time step in fs if not specified in stage
            default_friction: Default friction coefficient in 1/ps
            resume_from_step: Step to resume from within this stage (0 = start fresh).
                When resuming, the simulation must already be loaded from checkpoint.
            resume_temperature: Current temperature when resuming a temperature-ramping
                stage. Only used when ``resume_from_step > 0`` and the stage uses
                temperature ramping.
            pressure: Pressure in atmospheres for an NPT stage (the config's
                ``thermodynamics.pressure``). An NVT stage runs no barostat and
                ignores it, so it may be ``None``; an NPT stage without one
                raises ``ValueError``.

        Returns:
            Dictionary with stage results
        """
        from polyzymd.config.schema import Ensemble
        from polyzymd.simulation.signals import raise_if_interrupted

        raise_if_interrupted(resume_from_step)
        from polyzymd.core.position_restraints import (
            add_position_restraints_to_system,
            remove_position_restraints_from_system,
        )
        from polyzymd.simulation.progress import _now_iso

        started_at = _now_iso()
        stage_name = f"equilibration_{stage_index}_{stage.name}"
        LOGGER.info(
            f"Starting equilibration stage: {stage.name} ({stage.resolved_duration:.6f} ns)"
        )

        # Create output directory for this stage
        phase_dir = self._working_dir / stage_name
        phase_dir.mkdir(exist_ok=True)

        # Get stage parameters (with defaults)
        timestep_fs = stage.time_step if stage.time_step is not None else default_timestep
        thermostat_timescale = stage.thermostat_timescale if stage.thermostat_timescale else 1.0
        friction = 1.0 / thermostat_timescale  # friction (1/ps) = 1 / timescale (ps)

        # Calculate steps and reporting interval
        total_steps = int(round(stage.resolved_duration * 1e6 / timestep_fs))
        report_interval = max(1, total_steps // stage.samples)

        # Handle ensemble - add/remove barostat
        barostat_freq = None
        if stage.ensemble == Ensemble.NPT:
            _require_npt_pressure([stage], pressure)
            self._remove_barostat()
            barostat_freq = stage.barostat_frequency if stage.barostat_frequency else 25
            start_temp = stage.get_start_temperature()
            self._add_barostat(
                pressure=pressure,
                temperature=start_temp,
                frequency=barostat_freq,
                phase=f"equilibration:{stage_index}:{resume_from_step}",
            )
        else:
            # NVT - ensure no barostat
            self._remove_barostat()

        # Add position restraints
        restraint_force_indices = []
        for restraint_config in stage.position_restraints:
            atom_indices = atom_group_resolver.resolve(restraint_config.group)
            if atom_indices:
                force_idx = add_position_restraints_to_system(
                    system=self._system,
                    atom_indices=atom_indices,
                    positions=reference_positions,
                    force_constant=restraint_config.force_constant,
                )
                if force_idx >= 0:
                    restraint_force_indices.append(force_idx)
                LOGGER.info(
                    f"Added position restraints to {len(atom_indices)} atoms "
                    f"in group '{restraint_config.group}' "
                    f"(k={restraint_config.force_constant:.1f} kJ/mol/nm^2)"
                )
            else:
                LOGGER.warning(
                    f"No atoms found for group '{restraint_config.group}' - skipping restraint"
                )

        # Create integrator with starting temperature
        start_temp = stage.get_start_temperature()
        integrator = self._create_integrator(
            temperature=start_temp,
            friction=friction,
            timestep=timestep_fs,
            thermostat=stage.thermostat.value if stage.thermostat else "LangevinMiddle",
            # A resumed stage draws new noise, not a repeat of its start.
            phase=f"equilibration:{stage_index}:{resume_from_step}",
        )
        # Create simulation
        self._simulation = self._create_simulation(integrator)
        raise_if_interrupted(resume_from_step)

        # Set box vectors BEFORE positions - critical for NPT stage transitions
        # where box dimensions may have changed from previous stage
        if self._current_box_vectors is not None:
            self._simulation.context.setPeriodicBoxVectors(*self._current_box_vectors)

        self._simulation.context.setPositions(self._current_positions)

        if resume_from_step > 0:
            if self._current_step_count != resume_from_step:
                raise RuntimeError(
                    f"Equilibration resume marker is at step {resume_from_step}, but "
                    f"the saved state is at step {self._current_step_count}"
                )
            self._simulation.currentStep = self._current_step_count
            if self._current_time is not None:
                self._simulation.context.setTime(self._current_time)

        # Velocity initialization: only generate fresh Maxwell-Boltzmann
        # velocities for the first stage. Subsequent stages inherit velocities
        # from the previous stage for physical continuity — matching the
        # GROMACS convention (gen_vel=yes only for stage 0).
        velocity_seed = None
        if (stage_index == 0 and resume_from_step == 0) or self._current_velocities is None:
            velocity_seed = self._set_velocities(start_temp, f"equilibration:{stage_index}")
            LOGGER.info(f"Stage {stage_index}: initialized velocities at {start_temp} K")
        else:
            self._simulation.context.setVelocities(self._current_velocities)
            LOGGER.info(f"Stage {stage_index}: inherited velocities from previous stage")

        from polyzymd.simulation.seeds import openmm_seeds

        seeds = openmm_seeds(self._simulation, velocity_seed)

        # Log initial energy
        _state = self._simulation.context.getState(getEnergy=True)
        _energy = _state.getPotentialEnergy().value_in_unit(omm_unit.kilojoule_per_mole)
        LOGGER.info(f"Stage {stage_index} ({stage_name}): initial PE = {_energy:.2f} kJ/mol")

        # Set up reporters
        traj_path = phase_dir / f"{stage_name}_trajectory.dcd"
        state_path = phase_dir / f"{stage_name}_state_data.csv"
        pdb_path = phase_dir / f"{stage_name}_topology.pdb"

        append_trajectory = (
            resume_from_step > 0 and traj_path.exists() and traj_path.stat().st_size > 0
        )
        append_state_data = (
            resume_from_step > 0 and state_path.exists() and state_path.stat().st_size > 0
        )
        self._simulation.reporters.append(
            DCDReporter(str(traj_path), report_interval, append=append_trajectory)
        )
        self._simulation.reporters.append(
            StateDataReporter(
                str(state_path),
                report_interval,
                step=True,
                time=True,
                potentialEnergy=True,
                kineticEnergy=True,
                totalEnergy=True,
                temperature=True,
                volume=True,
                density=True,
                speed=True,
                append=append_state_data,
            )
        )

        # Save initial topology
        with open(pdb_path, "w") as f:
            PDBFile.writeFile(
                self._topology,
                self._current_positions,
                f,
            )

        # Periodic checkpoint reporter so state survives hard kills
        eq_chk_path = phase_dir / f"{stage_name}_checkpoint.chk"
        self._simulation.reporters.append(CheckpointReporter(str(eq_chk_path), report_interval))

        # Install signal handlers for graceful shutdown
        from polyzymd.simulation.signals import (
            GracefulExit,
            get_interrupt_signal,
            install_handlers,
            is_interrupted,
        )

        install_handlers()

        if self._simulation is None:
            raise RuntimeError("Equilibration simulation was not initialized")

        from functools import partial

        from polyzymd.simulation.phase_state import load_phase_record
        from polyzymd.simulation.phase_state import write_phase_record as _write_record

        phase_record_path = phase_dir / "phase.json"
        earlier = load_phase_record(phase_record_path) if resume_from_step > 0 else None
        seeds_by_attempt = [*(earlier.seeds_by_attempt if earlier else []), seeds]
        write_phase_record = partial(_write_record, seeds_by_attempt=seeds_by_attempt)
        write_phase_record(
            phase_record_path,
            phase=stage_name,
            status="started",
            total_steps=total_steps,
        )

        # Helper: save a synchronized recovery point for mid-stage resume
        def _save_eq_interrupted(steps_done: int, current_temp: float) -> None:
            self._simulation.saveCheckpoint(str(eq_chk_path))
            interrupted_state = self._simulation.context.getState(
                getPositions=True,
                getVelocities=True,
                getParameters=True,
            )
            state_path = phase_dir / f"{stage_name}_state.xml"
            state_path.write_text(XmlSerializer.serialize(interrupted_state))
            marker_path = phase_dir / "EQ_INTERRUPTED"
            marker_lines = [
                f"stage_index={stage_index}",
                f"stage_name={stage.name}",
                f"steps_completed={steps_done}",
                f"total_steps={total_steps}",
                f"current_temperature={current_temp}",
                f"is_temperature_ramping={stage.is_temperature_ramping}",
            ]
            if stage.is_temperature_ramping:
                marker_lines.extend(
                    [
                        f"temperature_start={stage.temperature_start}",
                        f"temperature_end={stage.temperature_end}",
                        f"temperature_increment={stage.temperature_increment}",
                        f"temperature_interval_steps={stage.temperature_interval_steps}",
                    ]
                )
            marker_path.write_text("\n".join(marker_lines) + "\n")
            write_phase_record(
                phase_record_path,
                phase=stage_name,
                status="recovery",
                step=steps_done,
                total_steps=total_steps,
                temperature=current_temp,
                state_path=str(state_path.resolve()),
            )
            LOGGER.info(
                f"Saved synchronized equilibration state, checkpoint, and "
                f"EQ_INTERRUPTED marker: stage {stage_index}, "
                f"step {steps_done}/{total_steps}, scheduled temperature "
                f"{current_temp} K"
            )

        # Track steps completed (starting from resume point)
        steps_done = resume_from_step

        # Run simulation with temperature ramping if needed
        if stage.is_temperature_ramping:
            ramp_start = stage.get_start_temperature()
            ramp_end = stage.get_final_temperature()
            ramp_increment = stage.temperature_increment
            temperature_update_steps = stage.temperature_interval_steps
            assert ramp_increment is not None
            assert temperature_update_steps is not None
            LOGGER.info(
                f"Temperature ramping: {ramp_start} K -> {ramp_end} K "
                f"by {ramp_increment:g} K every {temperature_update_steps} steps; "
                f"derived duration {stage.resolved_duration:.6f} ns "
                f"({stage.temperature_ramp_updates} updates, {total_steps} total steps "
                f"at {timestep_fs:g} fs)"
            )
            current_temp = stage.temperature_at_step(resume_from_step, total_steps)
            if resume_from_step > 0 and resume_temperature is not None:
                LOGGER.info(
                    f"Resuming temperature ramp from step {resume_from_step}, "
                    f"saved temp {resume_temperature} K, calculated schedule temp "
                    f"{current_temp:.6f} K"
                )

            # Hold each target for the requested step interval, then increment it.
            while steps_done < total_steps:
                current_temp = stage.temperature_at_step(steps_done, total_steps)
                integrator.setTemperature(current_temp * omm_unit.kelvin)
                if stage.ensemble == Ensemble.NPT:
                    self._simulation.context.setParameter(
                        openmm.MonteCarloBarostat.Temperature(),
                        current_temp * omm_unit.kelvin,
                    )

                steps_to_update = temperature_update_steps - (steps_done % temperature_update_steps)
                # Preserve the ramp schedule while bounding interrupt latency.
                steps_this_chunk = min(1000, steps_to_update, total_steps - steps_done)
                self._simulation.step(steps_this_chunk)
                steps_done += steps_this_chunk
                current_temp = stage.temperature_at_step(steps_done, total_steps)

                if is_interrupted():
                    LOGGER.warning(
                        f"Interrupt during equilibration stage {stage_index} "
                        f"at step {steps_done}/{total_steps} (ramping, T={current_temp:.1f} K)"
                    )
                    _save_eq_interrupted(steps_done, current_temp)
                    raise GracefulExit(
                        signal_number=get_interrupt_signal(), steps_completed=steps_done
                    )

            # Pin both coupling algorithms to the exact requested endpoint.
            integrator.setTemperature(ramp_end * omm_unit.kelvin)
            if stage.ensemble == Ensemble.NPT:
                self._simulation.context.setParameter(
                    openmm.MonteCarloBarostat.Temperature(),
                    ramp_end * omm_unit.kelvin,
                )
            current_temp = ramp_end
        else:
            # Constant temperature - run in chunks with signal checking
            current_temp = stage.get_start_temperature()
            steps_remaining = total_steps - resume_from_step
            if resume_from_step > 0:
                LOGGER.info(
                    f"Resuming constant-temp stage from step {resume_from_step}, "
                    f"{steps_remaining} steps remaining"
                )
            else:
                LOGGER.info(f"Running {total_steps} steps at {current_temp} K")

            chunk_size = min(1000, report_interval, steps_remaining)
            while steps_remaining > 0:
                this_chunk = min(chunk_size, steps_remaining)
                self._simulation.step(this_chunk)
                steps_done += this_chunk
                steps_remaining -= this_chunk

                if is_interrupted():
                    LOGGER.warning(
                        f"Interrupt during equilibration stage {stage_index} "
                        f"at step {steps_done}/{total_steps}"
                    )
                    _save_eq_interrupted(steps_done, current_temp)
                    raise GracefulExit(
                        signal_number=get_interrupt_signal(), steps_completed=steps_done
                    )

        # Get final state (including box vectors for NPT stages)
        state = self._simulation.context.getState(
            getPositions=True, getVelocities=True, getEnergy=True
        )
        self._current_positions = state.getPositions()
        self._current_velocities = state.getVelocities()
        self._current_box_vectors = state.getPeriodicBoxVectors()

        state_xml_path = phase_dir / f"{stage_name}_state.xml"
        state_xml_path.write_text(XmlSerializer.serialize(state))

        # Log final energy for diagnostics
        final_energy = state.getPotentialEnergy().value_in_unit(omm_unit.kilojoule_per_mole)
        LOGGER.info(f"Stage {stage_index} ({stage_name}): final PE = {final_energy:.2f} kJ/mol")

        # Save checkpoint
        checkpoint_path = phase_dir / f"{stage_name}_checkpoint.chk"
        self._simulation.saveCheckpoint(str(checkpoint_path))

        write_phase_record(
            phase_record_path,
            phase=stage_name,
            status="completed",
            step=total_steps,
            total_steps=total_steps,
            temperature=stage.get_final_temperature(),
            state_path=str(state_xml_path.resolve()),
        )

        # Remove EQ_INTERRUPTED marker if present (stage completed successfully)
        eq_interrupted_marker = phase_dir / "EQ_INTERRUPTED"
        if eq_interrupted_marker.exists():
            eq_interrupted_marker.unlink()
            LOGGER.info("Removed EQ_INTERRUPTED marker — stage completed successfully")

        # Remove position restraints from system for next stage
        if restraint_force_indices:
            LOGGER.info(
                f"Removing {len(restraint_force_indices)} position restraint force(s) for next stage"
            )
            remove_position_restraints_from_system(self._system, restraint_force_indices)

        # Build results
        final_temp = stage.get_final_temperature()
        results = {
            "stage_index": stage_index,
            "stage_name": stage.name,
            "ensemble": stage.ensemble.value,
            "pressure_atm": pressure if stage.ensemble == Ensemble.NPT else None,
            "duration_ns": stage.resolved_duration,
            "total_steps": total_steps,
            "temperature_start_K": stage.get_start_temperature(),
            "temperature_end_K": final_temp,
            "is_temperature_ramping": stage.is_temperature_ramping,
            "temperature_increment_K": stage.temperature_increment,
            "temperature_interval_steps": stage.temperature_interval_steps,
            "position_restraints": [
                {"group": r.group, "force_constant": r.force_constant}
                for r in stage.position_restraints
            ],
            "final_energy_kJ_mol": state.getPotentialEnergy().value_in_unit(
                omm_unit.kilojoule_per_mole
            ),
            "trajectory_path": str(traj_path),
            "checkpoint_path": str(checkpoint_path),
            "started_at": started_at,
            "finished_at": _now_iso(),
            "seeds": seeds,
            "seeds_by_attempt": seeds_by_attempt,
        }

        LOGGER.info(f"Equilibration stage '{stage.name}' complete")
        return results

    def _find_completed_eq_stages(
        self,
        stages: List["EquilibrationStageConfig"],
    ) -> List[int]:
        """Find equilibration stages whose checkpoints exist on disk.

        Scans ``equilibration_N_name/`` directories for checkpoint files.
        Stops at the first gap — stages must be contiguous from index 0.
        An interrupted stage (has ``EQ_INTERRUPTED`` marker) is NOT
        considered completed and stops the scan.

        Parameters
        ----------
        stages : list of EquilibrationStageConfig
            The full list of stages from the config.

        Returns
        -------
        list of int
            Indices of completed stages (contiguous from 0).
        """
        completed: List[int] = []
        for i, stage in enumerate(stages):
            stage_name = f"equilibration_{i}_{stage.name}"
            stage_dir = self._working_dir / stage_name
            from polyzymd.simulation.phase_state import phase_completed

            if phase_completed(stage_dir / "phase.json"):
                completed.append(i)
            else:
                break  # Stop at first gap — can't skip stages
        return completed

    def _find_interrupted_eq_stage(
        self,
        stages: List["EquilibrationStageConfig"],
        completed_indices: List[int],
    ) -> Dict[str, Any] | None:
        """Check if the next unfinished equilibration stage was interrupted mid-run.

        Looks for an ``EQ_INTERRUPTED`` marker in the stage directory that
        follows the last completed stage. If found, parses resume metadata.

        Parameters
        ----------
        stages : list of EquilibrationStageConfig
            The full list of stages from the config.
        completed_indices : list of int
            Indices of fully completed stages (from ``_find_completed_eq_stages``).

        Returns
        -------
        dict or None
            Dictionary with ``stage_index``, ``steps_completed``, ``total_steps``,
            and ``current_temperature`` if an interrupted stage is found;
            ``None`` otherwise.
        """
        next_idx = len(completed_indices)
        if next_idx >= len(stages):
            return None

        stage = stages[next_idx]
        stage_name = f"equilibration_{next_idx}_{stage.name}"
        stage_dir = self._working_dir / stage_name
        marker_path = stage_dir / "EQ_INTERRUPTED"

        if not marker_path.exists():
            return None

        # Parse the marker
        info: Dict[str, Any] = {"stage_index": next_idx}
        try:
            text = marker_path.read_text()
            for line in text.strip().splitlines():
                key, _, value = line.partition("=")
                key = key.strip()
                value = value.strip()
                if key == "steps_completed":
                    info["steps_completed"] = int(value)
                elif key == "total_steps":
                    info["total_steps"] = int(value)
                elif key == "current_temperature":
                    info["current_temperature"] = float(value)
                elif key == "is_temperature_ramping":
                    info["is_temperature_ramping"] = value.lower() == "true"
                elif key in {
                    "temperature_start",
                    "temperature_end",
                    "temperature_increment",
                }:
                    info[key] = float(value)
                elif key == "temperature_interval_steps":
                    info[key] = int(value)
        except (ValueError, OSError) as exc:
            LOGGER.warning(f"Could not parse EQ_INTERRUPTED marker {marker_path}: {exc}")
            return None

        # Resuming loads the stage's portable state; without it the stage restarts.
        state_xml = stage_dir / f"{stage_name}_state.xml"
        if not state_xml.exists():
            LOGGER.warning(
                f"EQ_INTERRUPTED marker found for stage {next_idx} but no "
                f"{state_xml.name} — will restart stage from beginning"
            )
            return None

        LOGGER.info(
            f"Found interrupted equilibration stage {next_idx} ({stage.name}): "
            f"{info.get('steps_completed', 0)}/{info.get('total_steps', '?')} steps, "
            f"T={info.get('current_temperature', '?')} K"
        )
        return info

    def _load_eq_stage_state(
        self,
        stage_index: int,
        stage_name: str,
    ) -> None:
        """Load positions, velocities, and box vectors from a completed equilibration stage.

        Reads the stage's ``*_state.xml`` and stores the state on ``self`` so
        the next stage or production starts from it.

        Parameters
        ----------
        stage_index : int
            Index of the completed stage.
        stage_name : str
            Name of the completed stage (used in directory/file naming).
        """
        dir_name = f"equilibration_{stage_index}_{stage_name}"
        stage_dir = self._working_dir / dir_name
        state_path = stage_dir / f"{dir_name}_state.xml"
        if not state_path.exists():
            raise FileNotFoundError(f"Equilibration state not found: {state_path}")

        state = XmlSerializer.deserialize(state_path.read_text())
        self._current_positions = state.getPositions()
        self._current_velocities = state.getVelocities()
        self._current_box_vectors = state.getPeriodicBoxVectors()
        self._current_step_count = int(state.getStepCount())
        self._current_time = state.getTime()
        LOGGER.info(
            f"Loaded portable state from equilibration stage {stage_index} "
            f"({stage_name}) at step {self._current_step_count}"
        )

    @staticmethod
    def _validate_eq_resume_metadata(
        stage: "EquilibrationStageConfig",
        resume_step: int,
        saved_total_steps: int | None,
        saved_temperature: float | None,
        saved_temperature_start: float | None,
        saved_temperature_end: float | None,
        saved_temperature_increment: float | None,
        saved_temperature_interval_steps: int | None,
    ) -> None:
        """Reject resume markers created with a different stage schedule."""
        timestep_fs = stage.time_step or 2.0
        expected_total_steps = int(round(stage.resolved_duration * 1e6 / timestep_fs))
        if saved_total_steps is not None and saved_total_steps != expected_total_steps:
            raise RuntimeError(
                f"Cannot resume equilibration stage '{stage.name}': marker has "
                f"{saved_total_steps} total steps, but the current configuration "
                f"requires {expected_total_steps}"
            )

        if stage.is_temperature_ramping:
            if saved_temperature is None:
                raise RuntimeError(
                    f"Cannot resume temperature ramp '{stage.name}': marker does not "
                    "contain the scheduled temperature"
                )
            saved_schedule = (
                saved_temperature_start,
                saved_temperature_end,
                saved_temperature_increment,
                saved_temperature_interval_steps,
            )
            if any(value is None for value in saved_schedule):
                raise RuntimeError(
                    f"Cannot resume temperature ramp '{stage.name}': marker does not "
                    "contain the complete increment schedule"
                )
            current_schedule = (
                stage.temperature_start,
                stage.temperature_end,
                stage.temperature_increment,
                stage.temperature_interval_steps,
            )
            if saved_schedule != current_schedule:
                raise RuntimeError(
                    f"Cannot resume temperature ramp '{stage.name}': marker schedule "
                    f"{saved_schedule} does not match current schedule {current_schedule}"
                )
            expected_temperature = stage.temperature_at_step(
                resume_step,
                expected_total_steps,
            )
            if abs(saved_temperature - expected_temperature) > 1e-6:
                raise RuntimeError(
                    f"Cannot resume temperature ramp '{stage.name}': marker temperature "
                    f"is {saved_temperature} K, but the current schedule requires "
                    f"{expected_temperature} K at step {resume_step}"
                )

    def run_staged_equilibration(
        self,
        stages: List["EquilibrationStageConfig"],
        atom_group_resolver: "AtomGroupResolver",
        target_temperature: float,
        pressure: float | None = None,
    ) -> Dict[str, Any]:
        """Run complete multi-stage equilibration protocol.

        This method executes a sequence of equilibration stages, each with
        potentially different:
        - Temperature (constant or ramping)
        - Position restraints on different atom groups
        - Thermodynamic ensemble (NVT/NPT)

        Positions carry over between stages, and restraint forces are
        added/removed as needed. If a previous run was interrupted, completed
        stages are detected on disk via their checkpoint files and skipped
        automatically.

        Args:
            stages: List of EquilibrationStageConfig objects
            atom_group_resolver: Resolver for predefined atom group names
            target_temperature: Final target temperature (for logging)
            pressure: Pressure in atmospheres for NPT stages (the config's
                ``thermodynamics.pressure``), passed to every stage. ``None``
                is allowed when every stage is NVT; an NPT stage without a
                pressure raises ``ValueError`` before any stage runs.

        Returns:
            Dictionary with all stage results and summary
        """
        _require_npt_pressure(stages, pressure)
        import shutil

        LOGGER.info(f"Starting multi-stage equilibration with {len(stages)} stages")

        # Store reference positions for restraints BEFORE loading any checkpoint.
        # These are the post-minimization positions that restraint forces target.
        # Must be captured before _load_eq_stage_state() overwrites _current_positions.
        reference_positions = self._current_positions

        # Detect stages that already completed (checkpoint exists on disk)
        completed_indices = self._find_completed_eq_stages(stages)
        if completed_indices:
            last_idx = completed_indices[-1]
            last_stage = stages[last_idx]
            LOGGER.info(
                f"Found {len(completed_indices)} completed equilibration stage(s) "
                f"on disk — resuming after stage {last_idx} ({last_stage.name})"
            )
            self._load_eq_stage_state(last_idx, last_stage.name)

        # Check if the next stage was interrupted mid-run (has EQ_INTERRUPTED marker)
        interrupted_info = self._find_interrupted_eq_stage(stages, completed_indices)

        results: Dict[str, Any] = {
            "type": "staged_equilibration",
            "num_stages": len(stages),
            "stages": [],
            "total_duration_ns": 0.0,
        }

        for i, stage in enumerate(stages):
            if i in completed_indices:
                LOGGER.info(f"Skipping completed equilibration stage {i}: {stage.name}")
                results["stages"].append(
                    {
                        "stage_index": i,
                        "stage_name": stage.name,
                        "skipped": True,
                        "duration_ns": stage.resolved_duration,
                    }
                )
                results["total_duration_ns"] += stage.resolved_duration
                continue

            stage_dir_name = f"equilibration_{i}_{stage.name}"
            partial_dir = self._working_dir / stage_dir_name

            # Check if this stage was interrupted and can be resumed
            if interrupted_info is not None and interrupted_info["stage_index"] == i:
                # Resume mid-stage from checkpoint
                resume_step = interrupted_info.get("steps_completed", 0)
                resume_temp = interrupted_info.get("current_temperature")
                self._validate_eq_resume_metadata(
                    stage=stage,
                    resume_step=resume_step,
                    saved_total_steps=interrupted_info.get("total_steps"),
                    saved_temperature=resume_temp,
                    saved_temperature_start=interrupted_info.get("temperature_start"),
                    saved_temperature_end=interrupted_info.get("temperature_end"),
                    saved_temperature_increment=interrupted_info.get("temperature_increment"),
                    saved_temperature_interval_steps=interrupted_info.get(
                        "temperature_interval_steps"
                    ),
                )
                LOGGER.info(
                    f"Resuming interrupted equilibration stage {i} ({stage.name}) "
                    f"from step {resume_step}"
                )
                self._load_eq_stage_state(i, stage.name)

                stage_result = self.run_equilibration_stage(
                    stage=stage,
                    reference_positions=reference_positions,
                    atom_group_resolver=atom_group_resolver,
                    stage_index=i,
                    resume_from_step=resume_step,
                    resume_temperature=resume_temp,
                    pressure=pressure,
                )
                results["stages"].append(stage_result)
                results["total_duration_ns"] += stage.resolved_duration
                continue

            # Clean up partial stage directory (exists but no checkpoint and
            # no EQ_INTERRUPTED marker — truly failed, restart from scratch)
            if partial_dir.exists():
                LOGGER.warning(
                    f"Stage {i} ({stage.name}) directory exists without checkpoint "
                    f"— removing partial output and re-running"
                )
                shutil.rmtree(partial_dir)

            stage_result = self.run_equilibration_stage(
                stage=stage,
                reference_positions=reference_positions,
                atom_group_resolver=atom_group_resolver,
                stage_index=i,
                pressure=pressure,
            )
            results["stages"].append(stage_result)
            results["total_duration_ns"] += stage.resolved_duration

        # Get final energy
        if results["stages"]:
            # Find last non-skipped result
            last_result = None
            for r in reversed(results["stages"]):
                if not r.get("skipped"):
                    last_result = r
                    break
            if last_result:
                results["final_energy_kJ_mol"] = last_result["final_energy_kJ_mol"]
                results["final_temperature_K"] = last_result["temperature_end_K"]

        self._history["equilibration"] = results
        skipped = len(completed_indices)
        ran = len(stages) - skipped
        LOGGER.info(
            f"Multi-stage equilibration complete: {len(stages)} stages "
            f"({skipped} skipped, {ran} ran), "
            f"{results['total_duration_ns']:.3f} ns total"
        )

        return results

    def run_production(
        self,
        temperature: float,
        duration_ns: float,
        num_samples: int = 2500,
        timestep_fs: float = 2.0,
        friction: float = 1.0,
        pressure: float = 1.0,
        barostat_frequency: int = 25,
        output_prefix: str = "production",
        segment_index: int = 0,
        *,
        report_interval: int,
        checkpoint_interval_s: float,
        ensemble: str = "NPT",
        thermostat: str = "LangevinMiddle",
    ) -> Dict[str, Any]:
        """Run production in the configured ensemble (NPT or NVT).

        :func:`production_dynamics` gives ``friction``, ``barostat_frequency``,
        ``ensemble`` and ``thermostat`` from the config's production phase.

        Args:
            temperature: Temperature in Kelvin.
            duration_ns: Duration in nanoseconds.
            num_samples: Number of trajectory frames to save.
            timestep_fs: Time step in femtoseconds.
            friction: Friction coefficient in 1/ps.
            pressure: Pressure in atmospheres.
            barostat_frequency: Barostat update frequency (NPT only).
            output_prefix: Prefix for output files.
            segment_index: Segment index for multi-segment production.
            report_interval: Explicit reporter interval in steps.
            checkpoint_interval_s: Wall-time interval in seconds between
                portable restart checkpoints. Also controls how frequently
                the loop checks for SLURM preemption signals.

        Returns:
            Dictionary with phase results.
        """
        if ensemble not in ("NPT", "NVT"):
            raise ValueError(f"production ensemble must be NPT or NVT, got {ensemble!r}")
        if thermostat not in ("LangevinMiddle", "Langevin"):
            # The parameters record the thermostat, so it must be the one that runs.
            raise ValueError(
                f"OpenMM production runs LangevinMiddle or Langevin, not {thermostat!r}"
            )
        npt = ensemble == "NPT"
        LOGGER.info(
            f"Starting production: {duration_ns} ns at {temperature} K"
            + (f", {pressure} atm" if npt else "")
            + f" ({ensemble}, {thermostat}, friction {friction:g}/ps"
            + (f", barostat every {barostat_frequency} steps)" if npt else ")")
        )

        self._remove_barostat()
        if npt:
            self._add_barostat(
                pressure=pressure,
                temperature=temperature,
                frequency=barostat_frequency,
                phase=f"production:{segment_index}",
            )

        # Create output directory
        phase_name = f"{output_prefix}_{segment_index}"
        phase_dir = self._working_dir / phase_name
        phase_dir.mkdir(exist_ok=True)
        _remove_stale_resume_files(phase_dir, phase_name)

        # Calculate steps
        total_steps = int(duration_ns * 1e6 / timestep_fs)

        if report_interval <= 0:
            raise ValueError("report_interval must be a positive integer")
        if checkpoint_interval_s <= 0:
            raise ValueError("checkpoint_interval_s must be positive")

        # Create integrator and simulation
        integrator = self._create_integrator(
            temperature=temperature,
            friction=friction,
            timestep=timestep_fs,
            thermostat=thermostat,
            phase=f"production:{segment_index}",
        )
        self._simulation = self._create_simulation(integrator)

        # Set box vectors BEFORE positions - critical for correct periodic boundary handling
        if self._current_box_vectors is not None:
            self._simulation.context.setPeriodicBoxVectors(*self._current_box_vectors)

        self._simulation.context.setPositions(self._current_positions)

        # Log initial energy
        _state = self._simulation.context.getState(getEnergy=True)
        _energy = _state.getPotentialEnergy().value_in_unit(omm_unit.kilojoule_per_mole)
        LOGGER.info(f"Production segment {segment_index}: initial PE = {_energy:.2f} kJ/mol")

        # Save system XML early so it exists on disk even if the segment is
        # hard-killed (SIGKILL / OOM).  This is required for checkpoint-based
        # recovery: loadCheckpoint() needs a matching System object.  The file
        # is overwritten at segment completion with the final state.
        system_xml_path = phase_dir / f"{phase_name}_system.xml"
        with open(system_xml_path, "w") as f:
            f.write(XmlSerializer.serialize(self._system))
        LOGGER.info(f"Saved initial system to {system_xml_path}")

        from polyzymd.audit.runtime import record_system_check

        record_system_check(self._system, self._working_dir, phase_dir, phase_name, segment_index)

        # Set velocities for production
        # - If we have velocities from equilibration, use them (physical continuity)
        # - Otherwise generate new velocities at target temperature
        # Note: For continuation segments (segment > 0), ContinuationManager uses
        # loadState() which restores both positions and velocities from the XML state file
        velocity_seed = None
        if segment_index == 0:
            if self._current_velocities is not None:
                self._simulation.context.setVelocities(self._current_velocities)
                LOGGER.info("Using velocities preserved from equilibration")
            else:
                velocity_seed = self._set_velocities(temperature, "production")
                LOGGER.info("Initialized velocities from Maxwell-Boltzmann distribution")
        from polyzymd.simulation.seeds import openmm_seeds

        self._segment_seeds = openmm_seeds(self._simulation, velocity_seed)

        # Add reporters
        traj_path = phase_dir / f"{phase_name}_trajectory.dcd"
        state_path = phase_dir / f"{phase_name}_state_data.csv"
        pdb_path = phase_dir / f"{phase_name}_topology.pdb"

        from polyzymd.simulation.report_state import production_dcd_reporter

        self._simulation.reporters.append(production_dcd_reporter(traj_path, report_interval))
        self._simulation.reporters.append(
            StateDataReporter(
                str(state_path),
                report_interval,
                step=True,
                time=True,
                potentialEnergy=True,
                kineticEnergy=True,
                totalEnergy=True,
                temperature=True,
                volume=True,
                density=True,
                speed=True,
            )
        )

        # Periodic checkpoint reporter — ensures a .chk file is written every
        # report_interval steps.  Without this, segment 0 has NO checkpoint on
        # disk until the very end, so a hard kill (SIGKILL / OOM / node failure)
        # would lose all progress.  Matches the behavior already present in
        # continuation.py for segments >= 1.
        prod_chk_path = phase_dir / f"{phase_name}_checkpoint.chk"
        self._simulation.reporters.append(CheckpointReporter(str(prod_chk_path), report_interval))

        # Last reporter: rewrites restart_state.xml after each frame has been
        # written by the reporters above, and records the step of that frame.
        from polyzymd.simulation.report_state import ReportedStateTracker, save_state_after_crash

        tracker = ReportedStateTracker(
            phase_dir, report_interval, int(self._simulation.context.getStepCount())
        )
        self._simulation.reporters.append(tracker)
        self._production_tracker = tracker

        # Save topology
        with open(pdb_path, "w") as f:
            PDBFile.writeFile(
                self._topology,
                self._current_positions,
                f,
            )

        # Save parameters JSON before the simulation loop so it exists even
        # if the segment is interrupted (continuation.py requires this file)
        # Save parameters JSON (needed for continuation across segments)
        params_dict = {
            "__class__": "SimulationParameters",
            "provenance": runtime_provenance(self._simulation),
            "__values__": {
                "thermo_params": {
                    "__class__": "ThermoParameters",
                    "__values__": {
                        "temperature": {
                            "__class__": "Quantity",
                            "__values__": {"value": temperature, "unit": "kelvin"},
                        },
                        "thermostat_params": {
                            "__class__": "ThermostatParameters",
                            "__values__": {
                                "temperature": {
                                    "__class__": "Quantity",
                                    "__values__": {"value": temperature, "unit": "kelvin"},
                                },
                                "timescale": {
                                    "__class__": "Quantity",
                                    "__values__": {"value": friction, "unit": "/picosecond"},
                                },
                                "thermostat": thermostat,
                            },
                        },
                        "barostat_params": {
                            "__class__": "BarostatParameters",
                            "__values__": {
                                "pressure": {
                                    "__class__": "Quantity",
                                    "__values__": {"value": pressure, "unit": "atmosphere"},
                                },
                                "temperature": {
                                    "__class__": "Quantity",
                                    "__values__": {"value": temperature, "unit": "kelvin"},
                                },
                                "frequency": barostat_frequency,
                            },
                        },
                    },
                },
                "integ_params": {
                    "__class__": "IntegratorParameters",
                    "__values__": {
                        "time_step": {
                            "__class__": "Quantity",
                            "__values__": {"value": timestep_fs, "unit": "femtosecond"},
                        },
                        "total_time": {
                            "__class__": "Quantity",
                            "__values__": {"value": duration_ns, "unit": "nanosecond"},
                        },
                        "num_samples": num_samples,
                    },
                },
                "reporter_params": {
                    "__class__": "ReporterParameters",
                    "__values__": {
                        "report_interval": report_interval,
                        "report_trajectory": True,
                        "report_state_data": True,
                    },
                },
            },
        }
        if not npt:
            # Continuation adds a barostat only when these parameters name one.
            del params_dict["__values__"]["thermo_params"]["__values__"]["barostat_params"]
        params_path = phase_dir / f"{phase_name}_parameters.json"
        with open(params_path, "w") as f:
            json.dump(params_dict, f, indent=2)
        LOGGER.info(f"Saved parameters to {params_path}")

        # Install signal handlers for graceful shutdown (SIGUSR1 / SIGTERM)
        from polyzymd.simulation.signals import (
            GracefulExit,
            get_interrupt_signal,
            install_handlers,
            interrupted_state_save_exceptions,
            is_interrupted,
            save_interrupted_state,
        )

        install_handlers()

        # Mark this segment as RUNNING in progress.json so that
        # check-progress can distinguish actively running simulations
        # from interrupted ones.
        self._write_segment_started(segment_index, total_steps)

        # Run simulation with adaptive sub-chunks for interrupt responsiveness
        # and periodic wall-time restart checkpoints for preemption resilience.
        LOGGER.info(f"Running {total_steps} steps...")
        steps_done = 0
        import time as _time

        from polyzymd.simulation.progress import PROGRESS_UPDATE_INTERVAL_SECONDS

        _last_progress_write = _time.monotonic()
        _last_checkpoint_write = _time.monotonic()
        _loop_start = _time.monotonic()

        # Calibrate immediately with at most 1,000 steps, then keep every
        # blocking OpenMM call near five seconds independent of reporter rate.
        sub_chunk = min(1000, report_interval, total_steps)
        _adapted = False

        try:
            while steps_done < total_steps:
                remaining = total_steps - steps_done
                this_chunk = min(sub_chunk, remaining)
                self._simulation.step(this_chunk)
                steps_done += this_chunk

                _now = _time.monotonic()

                # Adaptive sub-chunk calibration (once, after first interval)
                if not _adapted:
                    elapsed = _now - _loop_start
                    steps_per_sec = steps_done / elapsed if elapsed > 0 else 1.0
                    target_seconds = 5.0
                    new_sub_chunk = max(10, int(steps_per_sec * target_seconds))
                    # Sub-chunk must be a divisor-friendly size relative to
                    # report_interval to avoid misaligned reporter writes.
                    # Round down to the nearest multiple of report_interval,
                    # or use report_interval itself if it's already smaller.
                    if new_sub_chunk >= report_interval:
                        new_sub_chunk = report_interval
                    else:
                        # Ensure sub_chunk divides evenly into report_interval
                        # so reporters fire at exact multiples.
                        # Find largest divisor of report_interval <= new_sub_chunk
                        best = new_sub_chunk
                        for candidate in [
                            report_interval // k
                            for k in range(1, report_interval // max(1, new_sub_chunk) + 2)
                        ]:
                            if candidate <= new_sub_chunk and report_interval % candidate == 0:
                                best = candidate
                                break
                        new_sub_chunk = max(10, best)

                    if new_sub_chunk != sub_chunk:
                        LOGGER.info(
                            f"Adaptive sub-chunk: {sub_chunk} -> {new_sub_chunk} steps "
                            f"(~{new_sub_chunk / steps_per_sec:.1f}s at "
                            f"{steps_per_sec:.0f} steps/s)"
                        )
                        sub_chunk = new_sub_chunk
                    _adapted = True

                # Periodically update RUNNING record so check-progress
                # can display real-time remaining nanoseconds.
                if _now - _last_progress_write >= PROGRESS_UPDATE_INTERVAL_SECONDS:
                    self._update_progress_running(
                        segment_index=segment_index,
                        steps_done=steps_done,
                        timestep_fs=timestep_fs,
                    )
                    _last_progress_write = _now

                # Wall-time restart checkpoint
                if (
                    (_now - _last_checkpoint_write) >= checkpoint_interval_s
                    and steps_done < total_steps  # skip if we're about to finish
                ):
                    tracker.save_restart(self._simulation)
                    _last_checkpoint_write = _now
                if is_interrupted():
                    LOGGER.warning(f"Interrupt detected at step {steps_done}/{total_steps}")
                    save_interrupted_state(
                        simulation=self._simulation,
                        output_dir=phase_dir,
                        segment_index=segment_index,
                        steps_completed=steps_done,
                        total_steps=total_steps,
                    )
                    # Update progress tracker (interrupted)
                    self._update_progress_interrupted(
                        segment_index=segment_index,
                        steps_done=steps_done,
                        total_steps=total_steps,
                        duration_ns=duration_ns,
                        timestep_fs=timestep_fs,
                    )
                    raise GracefulExit(
                        signal_number=get_interrupt_signal(), steps_completed=steps_done
                    )
        except GracefulExit:
            raise  # Re-raise so caller can handle exit code
        except interrupted_state_save_exceptions():
            # On unexpected crash (for example a trajectory write raising
            # OSError), save only a state whose frames were all written.
            try:
                saved_steps = save_state_after_crash(
                    simulation=self._simulation,
                    tracker=tracker,
                    output_dir=phase_dir,
                    segment_index=segment_index,
                    total_steps=total_steps,
                )
                self._update_progress_interrupted(
                    segment_index=segment_index,
                    steps_done=saved_steps,
                    total_steps=total_steps,
                    duration_ns=duration_ns,
                    timestep_fs=timestep_fs,
                )
            except interrupted_state_save_exceptions() as save_exc:
                LOGGER.exception(
                    "Failed to save interrupted state after crash: %s",
                    save_exc,
                )
            raise

        # Get final state (no enforcePeriodicBox to preserve molecular continuity)
        state = self._simulation.context.getState(
            getPositions=True,
            getVelocities=True,
            getEnergy=True,
            getForces=True,
            getParameters=True,
        )
        self._current_positions = state.getPositions()

        # Save checkpoint
        checkpoint_path = phase_dir / f"{phase_name}_checkpoint.chk"
        self._simulation.saveCheckpoint(str(checkpoint_path))

        # Save state XML (needed for continuation across segments)
        state_xml_path = phase_dir / f"{phase_name}_state.xml"
        with open(state_xml_path, "w") as f:
            f.write(XmlSerializer.serialize(state))
        LOGGER.info(f"Saved state to {state_xml_path}")

        # Save system XML (needed for continuation across segments)
        system_xml_path = phase_dir / f"{phase_name}_system.xml"
        with open(system_xml_path, "w") as f:
            f.write(XmlSerializer.serialize(self._system))
        LOGGER.info(f"Saved system to {system_xml_path}")

        from polyzymd.simulation.progress import flush_reporters

        # The trajectory is hashed into progress.json: make sure it is all on disk.
        flush_reporters(self._simulation)

        # Update progress tracker (successful completion)
        self._update_progress_completed(
            segment_index=segment_index,
            total_steps=total_steps,
            num_samples=tracker.frames_written,
            duration_ns=duration_ns,
            timestep_fs=timestep_fs,
        )

        results = {
            "phase": "production",
            "segment": segment_index,
            "ensemble": ensemble,
            "temperature_K": temperature,
            "pressure_atm": pressure if npt else None,
            "duration_ns": duration_ns,
            "total_steps": total_steps,
            "final_energy_kJ_mol": state.getPotentialEnergy().value_in_unit(
                omm_unit.kilojoule_per_mole
            ),
            "trajectory_path": str(traj_path),
            "checkpoint_path": str(checkpoint_path),
        }

        self._history[phase_name] = results
        LOGGER.info(f"Production segment {segment_index} complete")

        return results

    def _apply_frame_fields(self, record: Any) -> None:
        """Copy the production tracker's frame bookkeeping onto a progress record.

        Sets ``report_interval``, ``start_step``, ``last_reported_step`` and
        ``samples_written``; does nothing before :meth:`run_production` has
        attached a tracker.
        """
        if self._production_tracker is None:
            return
        for name, value in self._production_tracker.frame_fields().items():
            if value is not None:
                setattr(record, name, value)

    def _write_segment_started(
        self,
        segment_index: int,
        total_steps: int,
    ) -> None:
        """Write a RUNNING segment record to progress.json at segment start.

        This marks the segment as actively executing so that
        ``check-progress`` can distinguish a running simulation from
        one that was interrupted. The record is later updated to
        COMPLETED or INTERRUPTED by the corresponding handler.

        Parameters
        ----------
        segment_index : int
            Production segment index (0 for initial production).
        total_steps : int
            Total steps planned for this segment.
        """
        from polyzymd.simulation.progress import (
            PROGRESS_UPDATE_INTERVAL_SECONDS,
            SegmentRecord,
            SegmentStatus,
            SimulationStatus,
            _update_or_append_segment,
            load_progress,
            save_progress,
        )

        progress = load_progress(self._working_dir)
        if progress is None:
            LOGGER.warning("No progress file found — skipping segment-started write")
            return

        record = SegmentRecord(
            index=segment_index,
            steps_completed=0,
            steps_requested=total_steps,
            samples_written=0,
            status=SegmentStatus.RUNNING,
            seeds=self._segment_seeds,
            **record_provenance(self._simulation),
        )
        self._apply_frame_fields(record)

        _update_or_append_segment(progress, record)
        progress.status = SimulationStatus.RUNNING

        save_progress(self._working_dir, progress)
        LOGGER.info(f"Marked segment {segment_index} as RUNNING in progress file")

    def _update_progress_running(
        self,
        segment_index: int,
        steps_done: int,
        timestep_fs: float,
    ) -> None:
        """Periodically update the RUNNING segment's step count.

        Called during the simulation loop to keep ``progress.json``
        up to date so that ``check-progress`` can show real-time
        remaining nanoseconds.

        Parameters
        ----------
        segment_index : int
            Production segment index.
        steps_done : int
            Steps completed so far in this segment.
        timestep_fs : float
            Integration timestep in femtoseconds.
        """
        from polyzymd.simulation.progress import (
            SegmentStatus,
            SimulationStatus,
            _update_or_append_segment,
            load_progress,
            save_progress,
        )

        progress = load_progress(self._working_dir)
        if progress is None:
            return

        # Find and update the existing RUNNING record
        for seg in progress.segments:
            if seg.index == segment_index and seg.status == SegmentStatus.RUNNING:
                seg.steps_completed = steps_done
                seg.duration_ns = (steps_done * timestep_fs) / 1e6
                self._apply_frame_fields(seg)
                break
        else:
            # No RUNNING record found — shouldn't happen, but be safe
            return

        progress.status = SimulationStatus.RUNNING
        save_progress(self._working_dir, progress)
        LOGGER.debug(f"Updated running progress: segment {segment_index}, {steps_done} steps")

    def _update_progress_completed(
        self,
        segment_index: int,
        total_steps: int,
        num_samples: int,
        duration_ns: float,
        timestep_fs: float,
    ) -> None:
        """Update progress file after successful segment completion.

        Parameters
        ----------
        segment_index : int
            Production segment index (0 for initial production).
        total_steps : int
            Steps completed in this segment.
        num_samples : int
            Samples written in this segment.
        duration_ns : float
            Simulation time of this segment in nanoseconds.
        timestep_fs : float
            Integration timestep in femtoseconds.
        """
        from polyzymd.simulation.progress import (
            SegmentRecord,
            SegmentStatus,
            SimulationStatus,
            _now_iso,
            _update_or_append_segment,
            load_progress,
            save_progress,
        )

        progress = load_progress(self._working_dir)
        if progress is None:
            LOGGER.warning("No progress file found — skipping progress update")
            return

        from polyzymd.simulation.progress import trajectory_digest

        segment_dir = Path(self._working_dir) / f"production_{segment_index}"
        record = SegmentRecord(
            index=segment_index,
            steps_completed=total_steps,
            steps_requested=total_steps,
            samples_written=num_samples,
            status=SegmentStatus.COMPLETED,
            duration_ns=duration_ns,
            seeds=self._segment_seeds,
            **record_provenance(self._simulation),
            **trajectory_digest(segment_dir / f"production_{segment_index}_trajectory.dcd"),
        )
        record.finished_at = _now_iso()
        self._apply_frame_fields(record)

        _update_or_append_segment(progress, record)

        # Update overall status
        if progress.is_complete:
            progress.status = SimulationStatus.COMPLETED
        else:
            progress.status = SimulationStatus.RUNNING

        save_progress(self._working_dir, progress)
        LOGGER.info(
            f"Progress updated: {progress.total_steps_completed}/"
            f"{progress.total_steps_requested} steps "
            f"({progress.fraction_complete():.1%})"
        )

    def _update_progress_interrupted(
        self,
        segment_index: int,
        steps_done: int,
        total_steps: int,
        duration_ns: float,
        timestep_fs: float,
    ) -> None:
        """Update progress file after segment interruption.

        Parameters
        ----------
        segment_index : int
            Production segment index.
        steps_done : int
            Steps completed before interruption.
        total_steps : int
            Steps that were planned for this segment.
        duration_ns : float
            Planned simulation time of this segment in nanoseconds.
        timestep_fs : float
            Integration timestep in femtoseconds.
        """
        from polyzymd.simulation.progress import (
            SegmentRecord,
            SegmentStatus,
            SimulationStatus,
            _now_iso,
            _update_or_append_segment,
            load_progress,
            save_progress,
        )

        progress = load_progress(self._working_dir)
        if progress is None:
            LOGGER.warning("No progress file found — skipping progress update")
            return

        # Calculate actual duration completed
        actual_duration_ns = (steps_done * timestep_fs) / 1e6

        record = SegmentRecord(
            index=segment_index,
            steps_completed=steps_done,
            steps_requested=total_steps,
            samples_written=0,  # Replaced by the tracker's count when known
            status=SegmentStatus.INTERRUPTED,
            duration_ns=actual_duration_ns,
            finished_at=_now_iso(),
            seeds=self._segment_seeds,
            **record_provenance(self._simulation),
        )
        self._apply_frame_fields(record)

        _update_or_append_segment(progress, record)
        progress.status = SimulationStatus.INTERRUPTED

        save_progress(self._working_dir, progress)
        LOGGER.info(
            f"Progress updated (interrupted): {steps_done}/{total_steps} steps "
            f"in segment {segment_index}"
        )

    def load_checkpoint(self, checkpoint_path: Union[str, Path]) -> None:
        """Load state from a checkpoint file.

        Args:
            checkpoint_path: Path to checkpoint file.
        """
        checkpoint_path = Path(checkpoint_path)

        if not checkpoint_path.exists():
            raise FileNotFoundError(f"Checkpoint not found: {checkpoint_path}")

        if self._simulation is None:
            raise RuntimeError(
                "No active simulation. Create a simulation first with "
                "run_equilibration or run_production."
            )

        self._simulation.loadCheckpoint(str(checkpoint_path))

        # Update current positions, velocities, and box vectors
        state = self._simulation.context.getState(getPositions=True, getVelocities=True)
        self._current_positions = state.getPositions()
        self._current_velocities = state.getVelocities()
        self._current_box_vectors = state.getPeriodicBoxVectors()

        LOGGER.info(f"Loaded checkpoint from {checkpoint_path}")
