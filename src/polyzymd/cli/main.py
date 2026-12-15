"""
PolyzyMD Command Line Interface.

This module provides the main CLI entry point for PolyzyMD, using Click
for argument parsing and command organization.

Usage:
    polyzymd --help
    polyzymd build --config simulation.yaml --replicates 1-3
    polyzymd run --config simulation.yaml --replicates 1-3 --engine openmm
    polyzymd submit --config simulation.yaml --replicates 1-5
    polyzymd run-segment --config simulation.yaml --replicate 1
"""

from __future__ import annotations

import logging
import os
import sys
from pathlib import Path

import click
import yaml
from pydantic import ValidationError

from polyzymd.cli.colors import colored_echo, echo_logo, setup_colored_logging
from polyzymd.cli.config_errors import (
    CONFIG_LOAD_ERRORS,
    config_load_lines,
    load_config_or_exit,
    report_config_error,
)
from polyzymd.cli.env_warnings import (
    polyzymd_import_path,
    warn_if_user_site_install,
    warn_if_wrong_pixi_env,
)
from polyzymd.simulation.artifact_integrity import ArtifactIntegrityError
from polyzymd.workflow.slurm import PRESET_NAMES

# Bootstrap a minimal root handler so suppress_openff_logs() works at import
# time.  setup_colored_logging() replaces this handler when the CLI runs.
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
)
LOGGER = logging.getLogger("polyzymd")
BUILD_PIXI_ENVS = ("build",)
SIM_PIXI_ENVS = ("sim-cuda-12-0", "sim-cuda-12-4", "sim-cuda-12-6")
KNOWN_SPLIT_PIXI_ENVS = (*BUILD_PIXI_ENVS, *SIM_PIXI_ENVS, "analysis", "test", "docs")


def _shown(path: object) -> str:
    """Return ``path`` without ``..`` parts, for printing.

    The config keeps its output paths as written (``../../runs/...``), so
    its hash does not change; only the printed path is shortened. The path
    is resolved as the operating system resolves it, so a folder reached
    through a symlink is printed where it really is.
    """
    try:
        return str(Path(str(path)).resolve())
    except (OSError, RuntimeError):
        return os.path.normpath(str(path))


def _refuse_own_protocol(working_dir: Path, action: str) -> None:
    """Exit with the refusal when the replicate was run with the user's own protocol."""
    from polyzymd.simulation.own_protocol import OwnProtocolError, require_polyzymd_run

    try:
        require_polyzymd_run(working_dir, action)
    except OwnProtocolError as error:
        colored_echo(str(error), err=True, level=logging.ERROR)
        sys.exit(1)


def _echo_audit(working_dir: Path, phase: str) -> None:
    """Print the build's physics audit result, each warning or accepted finding,
    and where the readable build record is."""
    import json

    from polyzymd.simulation.artifact_integrity import PROVENANCE_MARKDOWN, build_record_path

    record = build_record_path(working_dir)
    if not record.is_file():
        return
    audit = json.loads(record.read_text()).get("audit") or {}
    numbers = audit.get("counts", {})
    order = ("PASS", "WARN", "ACCEPTED", "INFO", "FAIL")
    counts = ", ".join(f"{numbers[s]} {s.lower()}" for s in order if numbers.get(s))
    result = "PASSED" if audit.get("passed") else "FAILED"
    colored_echo(f"Physics audit: {result} ({counts})", phase=phase)
    for finding in audit.get("findings", []):
        if finding["status"] in ("WARN", "ACCEPTED"):
            colored_echo(
                f"  {finding['status']} {finding['check']} ({finding['component']}): "
                f"{finding['detail']}",
                phase=phase,
            )
    colored_echo(f"Build record: {_shown(Path(working_dir) / PROVENANCE_MARKDOWN)}", phase=phase)


def _echo_branding() -> None:
    """Print the PolyzyMD ASCII logo for top-level user-facing commands."""
    echo_logo()


def suppress_openff_logs() -> None:
    """Suppress verbose OpenFF Interchange and Toolkit log messages.

    OpenFF libraries generate extensive INFO-level logs during system building,
    including per-atom messages for charge assignment and parameter collisions.
    For large systems (>10,000 atoms), this can produce millions of log lines.

    This function sets OpenFF-related loggers to WARNING level to suppress
    these messages while still showing important warnings and errors.
    """
    # Suppress OpenFF Interchange, Toolkit, Pablo, and NAGL INFO logs
    logging.getLogger("openff.interchange").setLevel(logging.WARNING)
    logging.getLogger("openff.toolkit").setLevel(logging.WARNING)
    logging.getLogger("openff.pablo").setLevel(logging.WARNING)
    logging.getLogger("openff.nagl").setLevel(logging.WARNING)

    # Suppress root logger INFO messages from OpenFF (e.g., "Key collision" messages)
    # These come from OpenFF but are logged to root logger
    # We set a filter to suppress INFO messages that look like OpenFF messages
    root_logger = logging.getLogger()

    class OpenFFFilter(logging.Filter):
        """Filter out verbose OpenFF messages from the root logger."""

        def filter(self, record: logging.LogRecord) -> bool:
            # Allow all non-INFO messages
            if record.levelno != logging.INFO:
                return True
            # Suppress known verbose OpenFF message patterns
            msg = record.getMessage()
            if "Key collision" in msg:
                return False
            if "associated_handler" in msg:
                return False
            return True

    root_logger.addFilter(OpenFFFilter())


class _PintRedefinitionFilter(logging.Filter):
    """Drop pint's notice that OpenFF Units redefines ``[electric_potential]``."""

    def filter(self, record: logging.LogRecord) -> bool:
        return not record.getMessage().startswith("Redefining '[electric_potential]'")


def silence_known_library_warnings() -> None:
    """Hide two known, harmless notices that every command printed.

    - pint logs ``Redefining '[electric_potential]'`` at WARNING when
      OpenFF Units adds its own definition of that dimension to the unit
      registry; the definition is the one OpenFF intends.
    - Interchange's ``_clear_caches`` walks every live object and reads its
      ``__module__``; on ``torch.distributed.reduce_op`` that raises torch's
      deprecation ``FutureWarning``. PolyzyMD never uses that torch name.

    Each filter matches that one message only; other pint and torch warnings
    still show.
    """
    import warnings

    pint_logger = logging.getLogger("pint.util")
    if not any(isinstance(f, _PintRedefinitionFilter) for f in pint_logger.filters):
        pint_logger.addFilter(_PintRedefinitionFilter())
    warnings.filterwarnings(
        "ignore",
        message=r"`torch\.distributed\.reduce_op` is deprecated",
        category=FutureWarning,
        module=r"openff\.interchange",
    )


def enable_openff_logs() -> None:
    """Re-enable OpenFF log messages for debugging.

    Sets OpenFF loggers back to INFO level and removes the root logger filter.
    """
    logging.getLogger("openff.interchange").setLevel(logging.INFO)
    logging.getLogger("openff.toolkit").setLevel(logging.INFO)
    logging.getLogger("openff.pablo").setLevel(logging.INFO)
    logging.getLogger("openff.nagl").setLevel(logging.INFO)

    # Remove OpenFF filter from root logger
    root_logger = logging.getLogger()
    for f in root_logger.filters[:]:
        if f.__class__.__name__ == "OpenFFFilter":
            root_logger.removeFilter(f)


# Suppress OpenFF logs by default
suppress_openff_logs()
silence_known_library_warnings()


def _resolve_replicates_option(
    replicates: str | None,
) -> list[int]:
    """Resolve ``--replicates`` into a list of replicate numbers.

    Parameters
    ----------
    replicates : str or None
        Value from ``--replicates`` (range syntax, e.g. ``"1-3"``)

    Returns
    -------
    list[int]
        Sorted, deduplicated list of replicate numbers

    Raises
    ------
    click.BadParameter
        If the replicate range is invalid.
    """
    from polyzymd.utils.replicates import parse_replicate_range

    if replicates is not None:
        try:
            return parse_replicate_range(replicates)
        except ValueError as e:
            raise click.BadParameter(str(e), param_hint="'--replicates'") from e

    # Default to a single replicate
    return [1]


def _resolve_engine_name(sim_config: object, override: str | None = None) -> str:
    """Resolve the required simulation engine from CLI override or config.

    The engine must be configured unless a CLI override is provided.

    Parameters
    ----------
    sim_config : object
        Simulation configuration with optional ``engine`` attribute.
    override : str or None
        CLI-provided engine override (takes priority).

    Returns
    -------
    str
        Resolved engine name (lowercase).
    """
    if override:
        return override.lower()
    engine = getattr(sim_config, "engine", None)
    if not engine:
        raise click.UsageError("Configure 'engine' in the simulation config or pass --engine.")
    return str(engine).lower()


def _resolve_submission_pixi_env(preset: str, engine_name: str, pixi_env: str | None = None) -> str:
    """Resolve the pixi environment for submit and recover jobs.

    Parameters
    ----------
    preset : str
        SLURM preset name used to choose OpenMM default environments.
    engine_name : str
        Resolved simulation engine name.
    pixi_env : str or None, optional
        Explicit CLI override from ``--pixi-env``.

    Returns
    -------
    str
        Pixi environment name for generated SLURM jobs.
    """
    from polyzymd.workflow.slurm import PRESET_DEFAULT_PIXI_ENV

    if engine_name.lower() == "gromacs":
        if pixi_env and pixi_env != "auto":
            return pixi_env
        return "build"
    if pixi_env and pixi_env != "auto":
        return pixi_env
    return PRESET_DEFAULT_PIXI_ENV.get(preset, "sim-cuda-12-4")


def _warn_for_site_pixi_override(
    preset: str,
    engine_name: str,
    resolved_pixi_env: str,
    explicit_pixi_env: str | None,
) -> None:
    """Warn when an explicit OpenMM environment differs from site policy."""
    from polyzymd.workflow.slurm import PRESET_DEFAULT_PIXI_ENV

    site_environment = PRESET_DEFAULT_PIXI_ENV.get(preset)
    if (
        engine_name.lower() != "openmm"
        or explicit_pixi_env in (None, "auto")
        or site_environment in (None, "auto")
        or resolved_pixi_env == site_environment
    ):
        return

    click.secho(
        f"Warning: preset '{preset}' uses '{site_environment}' by policy, but the explicit "
        f"override selects '{resolved_pixi_env}'. Keep one OpenMM environment for all "
        "segments of a replica.",
        fg="yellow",
        err=True,
    )


def _warn_for_submission_pixi_env(
    command: str,
    engine_name: str,
    resolved_pixi_env: str,
    explicit_pixi_env: str | None,
) -> None:
    """Warn when a scheduler command starts from an unexpected pixi environment.

    Submission commands generate SLURM scripts rather than executing simulations
    locally. The build environment is therefore valid for orchestration, while
    the generated job scripts target the resolved runtime environment.

    Parameters
    ----------
    command : str
        User-facing command name to include in the warning.
    engine_name : str
        Resolved simulation engine name.
    resolved_pixi_env : str
        Pixi environment written into generated SLURM scripts.
    explicit_pixi_env : str or None
        User-provided ``--pixi-env`` override, if any.
    """
    engine_key = engine_name.lower()
    if engine_key == "openmm":
        warn_if_wrong_pixi_env(
            command,
            resolved_pixi_env,
            accepted=("build", resolved_pixi_env),
            detail="OpenMM SLURM scripts target the resolved simulation runtime.",
        )
        return

    accepted_envs = ("build", resolved_pixi_env)
    recommended_env = explicit_pixi_env or "build"
    warn_if_wrong_pixi_env(
        command,
        recommended_env,
        accepted=accepted_envs,
        detail="GROMACS submission defaults to build; explicit CUDA pixi env overrides are allowed.",
    )


def _emit_reference_warnings(sim_config: object, *, phase: str = "cli") -> bool:
    """Print missing referenced-file warnings for a loaded config.

    Parameters
    ----------
    sim_config : object
        Loaded simulation configuration.
    phase : str, optional
        Color phase for CLI output, by default ``"cli"``.

    Returns
    -------
    bool
        ``True`` when any warnings were emitted.
    """

    from polyzymd.config.validation import collect_reference_warnings

    warnings = collect_reference_warnings(sim_config)
    if not warnings:
        return False

    colored_echo("Referenced file warnings:", phase=phase, level=logging.WARNING)
    for warning in warnings:
        colored_echo(f"  Warning: {warning}", phase=phase, level=logging.WARNING)
    colored_echo(phase=phase)
    return True


def _emit_protocol_warnings(sim_config: object, *, phase: str = "cli") -> bool:
    """Print equilibration temperatures that differ from the production temperature.

    Parameters
    ----------
    sim_config : object
        Loaded simulation configuration.
    phase : str, optional
        Color phase for CLI output, by default ``"cli"``.

    Returns
    -------
    bool
        ``True`` when any warnings were emitted.
    """

    from polyzymd.config.validation import collect_protocol_warnings

    warnings = collect_protocol_warnings(sim_config)
    if not warnings:
        return False

    colored_echo("Protocol warnings:", phase=phase, level=logging.WARNING)
    for warning in warnings:
        colored_echo(f"  Warning: {warning}", phase=phase, level=logging.WARNING)
    colored_echo(phase=phase)
    return True


def _pdb_masses(records: list[str]) -> tuple:
    """Masses (Da) and atomic numbers of PDB ATOM/HETATM records, from the element column
    (or the atom name when it is blank)."""
    import numpy as np
    from openmm.app.element import Element

    masses, numbers = [], []
    for line in records:
        symbol = line[76:78].strip() or line[12:16].strip().lstrip("0123456789")[:1]
        try:
            element = Element.getBySymbol(symbol.capitalize())
        except KeyError:
            element = Element.getBySymbol("C")
        masses.append(element.mass._value)
        numbers.append(element.atomic_number)
    return np.array(masses), np.array(numbers)


def _echo_box_plan(sim_config: "SimulationConfig", *, phase: str) -> None:
    """Print the periodic box the build will make, sized from the enzyme PDB."""
    import numpy as np

    from polyzymd.builders.solvent import SolventBuilder
    from polyzymd.utils.boxvectors import describe_box_plan, plan_box

    box = sim_config.solvent.box
    extra = 0.0
    if sim_config.polymers and sim_config.polymers.enabled:
        extra = sim_config.polymers.packing.padding
    try:
        with open(sim_config.enzyme.pdb_path) as stream:
            records = [line for line in stream if line.startswith(("ATOM", "HETATM"))]
        positions_nm = (
            np.array([[float(line[c : c + 8]) for c in (30, 38, 46)] for line in records]) / 10.0
        )
        if box.shape.value == "rectangular":
            from polyzymd.utils.boxvectors import fixed_solute_alignment, plan_rectangular_box

            if box.alignment == "principal_axes":
                # The build's alignment: mass-weighted heavy atoms (no attachments yet).
                masses, numbers = _pdb_masses(records)
                rotation, center = fixed_solute_alignment(positions_nm, masses, numbers)
                positions_nm = (positions_nm - center) @ rotation.T + center
            plan = plan_rectangular_box(
                positions_nm,
                tuple(p + extra for p in box.padding_xyz),
                margin_nm=box.tolerance / 10.0,
            )
        else:
            plan = plan_box(
                positions_nm,
                SolventBuilder._get_box_shape_matrix(box.shape.value),
                padding_nm=box.padding + extra,
                margin_nm=box.tolerance / 10.0,
            )
    except Exception as exc:  # a diagnostic never stops the dry run
        reason = (
            "needs OpenFF, which only the build environment has"
            if isinstance(exc, ImportError)
            else exc
        )
        colored_echo(f"    Box: not estimated ({reason})", phase=phase, level=logging.WARNING)
        return
    source = " (from the enzyme PDB only; the substrate is not included)"
    colored_echo(
        f"    Box ({box.shape.value}): {describe_box_plan(plan)}"
        f"{source if sim_config.substrate else ''}",
        phase=phase,
    )


def _check_time_limit(value: str | None) -> str | None:
    """Refuse a ``--time-limit`` SLURM does not read (minutes, M:SS, H:MM:SS, D-H[:MM[:SS]])."""
    import re

    if value is not None and not re.fullmatch(r"\d+(:\d{2}){0,2}|\d+-\d+(:\d{2}){0,2}", value):
        raise click.BadParameter(
            f"{value!r} is not a SLURM time; give minutes, M:SS, H:MM:SS or D-H:MM:SS "
            "(for example 23:59:00)."
        )
    return value


def _remove_empty_run_dir(run_dir: Path) -> None:
    """Remove a run folder that holds nothing but its replicate lock file."""
    try:
        if {path.name for path in run_dir.iterdir()} <= {".polyzymd.lock"}:
            (run_dir / ".polyzymd.lock").unlink(missing_ok=True)
            run_dir.rmdir()
    except OSError:
        pass


@click.group()
@click.version_option(prog_name="polyzymd")
@click.option("-v", "--verbose", is_flag=True, help="Enable verbose output")
@click.option(
    "--openff-logs",
    is_flag=True,
    help="Enable verbose OpenFF Interchange/Toolkit logs (suppressed by default)",
)
@click.option(
    "--no-color",
    is_flag=True,
    help="Disable colored output (also respects NO_COLOR env var)",
)
def cli(verbose: bool, openff_logs: bool, no_color: bool) -> None:
    """PolyzyMD: MD simulations of proteins with polymers, ligands and co-solvents.

    A toolkit for building, running, and analyzing molecular dynamics
    simulations of proteins alone or with polymers, ligands and co-solvents.
    """
    # Replace the bootstrap handler with the colored formatter
    setup_colored_logging(verbose=verbose, no_color=no_color)
    warn_if_user_site_install()

    if openff_logs:
        enable_openff_logs()
        LOGGER.info("OpenFF verbose logging enabled")


# =============================================================================
# Build Command
# =============================================================================


@cli.command(
    help=(
        "Build simulation input files without running. Use --format gromacs for "
        "a build-only GROMACS handoff. Use run --engine <gromacs|openmm> to "
        "build and execute locally, or submit for SLURM jobs."
    )
)
@click.option(
    "-c",
    "--config",
    required=True,
    type=click.Path(exists=True),
    help="Path to YAML configuration file",
)
@click.option(
    "-r",
    "--replicates",
    default=None,
    type=str,
    help="Replicate range (e.g., '1', '1-3', '1,3,5'). Default: 1",
)
@click.option(
    "--scratch-dir",
    default=None,
    type=click.Path(),
    help="Scratch directory for simulation output (trajectories, checkpoints)",
)
@click.option(
    "--projects-dir",
    default=None,
    type=click.Path(),
    help="Projects directory for scripts and logs (long-term storage)",
)
@click.option(
    "--dry-run",
    is_flag=True,
    help="Validate config without building",
)
@click.option(
    "--format",
    "export_format",
    default=None,
    type=click.Choice(["gromacs"], case_sensitive=False),
    help=(
        "Build-only export format: gromacs. Default: the config's engine (GROMACS "
        "inputs for engine: gromacs, OpenMM build artifacts otherwise)."
    ),
)
def build(
    config: str,
    replicates: str | None,
    scratch_dir: str | None,
    projects_dir: str | None,
    dry_run: bool,
    export_format: str | None,
) -> None:
    """Build simulation input files from configuration.

    Loads the YAML configuration, constructs the molecular system
    (enzyme, substrate, polymers, solvent), and writes engine-ready input
    artifacts for one or more replicates. No simulation is executed.

    By default, this prepares OpenMM inputs in the working directory. Use
    ``--format gromacs`` to export core GROMACS handoff files (``.gro``,
    ``.top``, ``.itp``). MDP files and a run script may also be generated as
    convenience defaults, but they are not required to continue outside
    PolyzyMD.

    Use ``run --engine gromacs`` if you want PolyzyMD to build and then
    execute the full local GROMACS workflow. Use ``run --engine openmm`` for
    local OpenMM execution, or ``submit`` for OpenMM self-resubmitting SLURM
    workflows.

    The ``--replicates`` option accepts range syntax (for example ``1-3`` or
    ``1,3,5``). The replicate number seeds the build (Packmol and polymer
    draws) and the dynamics of each replicate.

    \b
    Export Notes:
        - Output files are placed in replicate_<n>/<format>/
        - Filenames are derived from config: {enzyme_name}_{polymer_prefix}.*
        - Core GROMACS handoff files are .gro, .top, and component .itp files
        - MDP files and run scripts are convenience defaults when generated
        - Topology is split into .itp files for cleaner multi-component systems
    """
    warn_if_wrong_pixi_env("build", "build")

    from pydantic import ValidationError as PydanticValidationError

    from polyzymd.builders.system_builder import SystemBuilder
    from polyzymd.config.schema import SimulationConfig

    replicate_list = _resolve_replicates_option(replicates)

    colored_echo(f"Loading configuration from: {config}", phase="build")

    # A run folder made by a build that then fails is removed if it is still
    # empty, so a failed build leaves no empty folder behind.
    new_run_dir: Path | None = None
    try:
        sim_config = load_config_or_exit(config)
        colored_echo(f"Configuration validated: {sim_config.name}", phase="build")

        # Override directories if provided via CLI
        if scratch_dir:
            sim_config.output.scratch_directory = Path(scratch_dir)
        if projects_dir:
            sim_config.output.projects_directory = Path(projects_dir)

        # A config for GROMACS builds GROMACS inputs unless --format says otherwise.
        if export_format is None and sim_config.engine == "gromacs":
            export_format = "gromacs"
        sim_config.require_buildable(export_format or "openmm")

        if dry_run:
            colored_echo("=" * 60, phase="build")
            colored_echo("DRY RUN — Validation Report", phase="build")
            colored_echo("=" * 60, phase="build")
            colored_echo(phase="build")

            colored_echo("Configuration Summary:", phase="build")
            colored_echo(f"  Name: {sim_config.name}", phase="build")
            if sim_config.description:
                colored_echo(f"  Description: {sim_config.description}", phase="build")
            colored_echo(f"  Config file: {config}", phase="build")
            colored_echo(phase="build")

            colored_echo("Replicates:", phase="build")
            colored_echo(f"  Count: {len(replicate_list)}", phase="build")
            colored_echo(f"  IDs: {replicate_list}", phase="build")
            polymer = bool(sim_config.polymers and sim_config.polymers.enabled)
            what = "Packmol and polymer draws" if polymer else "Packmol"
            colored_echo(
                f"  Seeds: the replicate number seeds {what}, the velocities"
                " and the thermostat noise",
                phase="build",
            )
            colored_echo(phase="build")

            colored_echo("System Components:", phase="build")
            colored_echo(f"  Chain A (Protein): {sim_config.enzyme.name}", phase="build")
            colored_echo(f"    PDB: {sim_config.enzyme.pdb_path}", phase="build")
            if sim_config.substrate:
                colored_echo(f"  Chain B (Substrate): {sim_config.substrate.name}", phase="build")
                colored_echo(f"    SDF: {sim_config.substrate.sdf_path}", phase="build")
            else:
                colored_echo("  Chain B (Substrate): none (apo system)", phase="build")
            if sim_config.polymers and sim_config.polymers.enabled:
                colored_echo(
                    f"  Chain C (Polymer): {sim_config.polymers.type_prefix}", phase="build"
                )
                colored_echo(f"    Count: {sim_config.polymers.count}", phase="build")
                colored_echo(f"    Length: {sim_config.polymers.length} monomers", phase="build")
                for monomer in sim_config.polymers.monomers:
                    colored_echo(
                        f"    Monomer: {monomer.label} ({monomer.probability * 100:.0f}%)",
                        phase="build",
                    )
            colored_echo(
                f"  Chain D+ (Solvent): {sim_config.solvent.water.model.name}", phase="build"
            )
            colored_echo(
                f"    Box padding: {sim_config.solvent.box.padding_label} nm", phase="build"
            )
            _echo_box_plan(sim_config, phase="build")
            ions = sim_config.solvent.ions
            if ions.ionic_strength is not None:
                colored_echo(
                    f"    Ionic strength: {ions.ionic_strength} M, counter-ions included "
                    "(Na+ and Cl- split the solute charge)",
                    phase="build",
                )
            else:
                colored_echo(
                    f"    NaCl concentration: {ions.nacl_concentration} M, "
                    f"neutralize: {ions.neutralize}",
                    phase="build",
                )
            for cs in sim_config.solvent.co_solvents:
                if cs.count is not None:
                    amount = f"{cs.count} molecules"
                elif cs.concentration is not None:
                    amount = f"{cs.concentration} M"
                else:
                    amount = f"{cs.mole_fraction * 100:g} mol%"
                colored_echo(
                    f"    Co-solvent {cs.name} ({cs.residue_name}): {amount}, "
                    f"SMILES {cs.smiles}, charges {cs.charges.method}",
                    phase="build",
                )
            colored_echo(phase="build")

            colored_echo("Parameterization Plan:", phase="build")
            colored_echo(f"  Protein FF: {sim_config.force_field.protein}", phase="build")
            colored_echo(
                f"  Small molecule FF: {sim_config.force_field.small_molecule}", phase="build"
            )
            colored_echo(f"  Water model: {sim_config.solvent.water.model.name}", phase="build")
            colored_echo(phase="build")

            colored_echo("Thermodynamics:", phase="build")
            colored_echo(f"  Temperature: {sim_config.thermodynamics.temperature} K", phase="build")
            pressure = sim_config.thermodynamics.pressure
            if pressure is not None:
                colored_echo(f"  Pressure: {pressure} atm", phase="build")
            colored_echo(phase="build")

            colored_echo("Simulation Phases:", phase="build")
            eq_stages = sim_config.simulation_phases.equilibration_stages
            if eq_stages:
                colored_echo(f"  Equilibration: {len(eq_stages)} stage(s)", phase="build")
                for i, stage in enumerate(eq_stages, 1):
                    if stage.is_temperature_ramping:
                        ramp_info = (
                            f", {stage.temperature_start:g}->{stage.temperature_end:g} K, "
                            f"+{stage.temperature_increment:g} K every "
                            f"{stage.temperature_interval_steps} steps (derived)"
                        )
                    else:
                        ramp_info = ""
                    colored_echo(
                        f"    Stage {i}: {stage.resolved_duration:.6f} ns, "
                        f"{stage.ensemble.value}{ramp_info}",
                        phase="build",
                    )
            colored_echo(
                f"  Production: {sim_config.simulation_phases.production.duration} ns",
                phase="build",
            )
            colored_echo(
                f"  Samples: {sim_config.simulation_phases.production.samples}",
                phase="build",
            )
            colored_echo(phase="build")

            colored_echo("Directories:", phase="build")
            colored_echo(
                f"  Projects: {_shown(sim_config.output.projects_directory)}", phase="build"
            )
            colored_echo(
                f"  Scratch: {_shown(sim_config.output.effective_scratch_directory)}", phase="build"
            )
            colored_echo(phase="build")

            colored_echo("Per-Replicate Output:", phase="build")
            for rep in replicate_list:
                working_dir = sim_config.get_working_directory(rep)
                colored_echo(f"  Replicate {rep}:", phase="build")
                colored_echo(f"    Working dir: {_shown(working_dir)}", phase="build")
                if export_format:
                    export_dir = sim_config.get_working_directory(rep) / export_format
                    colored_echo(f"    Export dir:  {_shown(export_dir)}", phase="build")
            colored_echo(phase="build")

            if export_format:
                colored_echo(f"Files to Generate ({export_format.upper()}):", phase="build")
                colored_echo("  Per replicate:", phase="build")
                if export_format == "gromacs":
                    colored_echo("    - *.gro (coordinates)", phase="build")
                    colored_echo("    - *.top (topology)", phase="build")
                    colored_echo("    - *.itp (molecule parameters)", phase="build")
                    colored_echo("    - Run parameters from the config (audited):", phase="build")
                    colored_echo("      - em.mdp (energy minimization)", phase="build")
                    if eq_stages:
                        for i, stage in enumerate(eq_stages, 1):
                            colored_echo(
                                f"      - eq_{i:02d}_{stage.name}.mdp (equilibration)",
                                phase="build",
                            )
                    colored_echo("      - prod.mdp (production)", phase="build")
                    colored_echo(
                        "    - Position restraints appended to molecule *.itp files",
                        phase="build",
                    )
                    colored_echo("    - run_*_gromacs.sh (local run script)", phase="build")
            else:
                colored_echo("Files to Generate (OpenMM):", phase="build")
                colored_echo("  Per replicate:", phase="build")
                colored_echo("    - solvated_system.pdb (topology + positions)", phase="build")
                colored_echo("    - system.xml (OpenMM system with restraints)", phase="build")
            colored_echo(phase="build")

            if sim_config.restraints:
                colored_echo("Restraints:", phase="build")
                for r in sim_config.restraints:
                    status = "ENABLED" if r.enabled else "DISABLED"
                    colored_echo(
                        f"  - {r.name}: {r.type.value}, d={r.distance} Å, "
                        f"k={r.force_constant} kJ/mol/nm², {status}",
                        phase="build",
                    )
                colored_echo(phase="build")

            has_reference_warnings = _emit_reference_warnings(sim_config, phase="build")

            colored_echo("=" * 60, phase="build")
            if has_reference_warnings:
                colored_echo(
                    "Validation passed with referenced-file warnings. Ready to build after fixing references.",
                    phase="build",
                    level=logging.WARNING,
                )
            else:
                colored_echo("Validation passed. Ready to build.", phase="build")
            colored_echo("=" * 60, phase="build")
            return

        for rep in replicate_list:
            colored_echo(f"Building system for replicate {rep}...", phase="build")
            working_dir = sim_config.get_working_directory(rep)
            made_run_dir = not working_dir.exists()
            from polyzymd.simulation.artifact_integrity import (
                assert_rebuild_allowed,
                replicate_lock,
            )

            build_lock = replicate_lock(working_dir)
            build_lock.__enter__()
            new_run_dir = working_dir if made_run_dir else None
            assert_rebuild_allowed(working_dir)
            builder = SystemBuilder.from_config(sim_config)
            interchange = builder.build_from_config(
                config=sim_config,
                working_dir=working_dir,
                polymer_seed=rep,
                publish_topology=bool(export_format),
            )

            # Branch based on export format
            if export_format:
                # Export to requested engine format
                from polyzymd.exporters.interchange import export_system

                colored_echo(f"Exporting to {export_format.upper()} format...", phase="export")
                export_dir = sim_config.get_working_directory(rep) / export_format
                export_result = export_system(
                    interchange=interchange,
                    config=sim_config,
                    output_dir=export_dir,
                    fmt=export_format,
                    component_info=builder.get_component_info(),
                    replicate=rep,
                    glycam_sites=builder.glycam_sites,
                    protein_molecules=builder.protein_molecule_ranges,
                )
                from polyzymd.core.components import write_index

                write_index(export_dir / "components.ndx", builder.components())
                from polyzymd.simulation.artifact_integrity import write_gromacs_build_manifest

                write_gromacs_build_manifest(
                    working_dir,
                    export_dir,
                    sim_config,
                    interchange.topology.n_atoms,
                    builder.build_provenance,
                    components=builder.components(),
                )

                colored_echo(f"{export_format.upper()} export successful!", phase="export")
                _echo_audit(working_dir, phase="export")
                colored_echo(f"Output directory: {_shown(export_dir)}", phase="export")
                colored_echo("Files generated:", phase="export")
                colored_echo(f"  - {export_result['gro'].name} (coordinates)", phase="export")
                colored_echo(f"  - {export_result['top'].name} (topology)", phase="export")
                colored_echo("  - *.itp (molecule parameters)", phase="export")
                colored_echo(
                    "Run parameters from the config (audited; change the config, not these):",
                    phase="export",
                )
                colored_echo(
                    f"  - {export_result['em_mdp'].name} (energy minimization)", phase="export"
                )
                for eq_mdp in export_result.get("eq_mdps", []):
                    colored_echo(f"  - {eq_mdp.name} (equilibration)", phase="export")
                colored_echo(f"  - {export_result['prod_mdp'].name} (production)", phase="export")
                colored_echo(
                    f"  - {export_result['run_script'].name} (local run script)", phase="export"
                )
                if export_result.get("posres_defines"):
                    colored_echo("Position restraints added to molecule ITP files:", phase="export")
                    for component, define in export_result["posres_defines"].items():
                        colored_echo(f"  - {component}: #ifdef {define}", phase="export")
                colored_echo(phase="export")
                colored_echo(
                    f"To run: polyzymd run -c {config} -r {rep} --engine gromacs",
                    phase="export",
                )

            else:
                # Default: prepare for OpenMM simulation
                colored_echo("Extracting OpenMM components...", phase="build")
                omm_topology, omm_system, omm_positions = builder.get_openmm_components()

                # Apply restraints if configured
                if sim_config.restraints:
                    from polyzymd.core.restraints import RestraintFactory, apply_restraints

                    colored_echo(
                        f"Applying {len(sim_config.restraints)} restraint(s)...", phase="build"
                    )
                    restraint_defs = []
                    components = {c.name: c.atom_indices() for c in builder.components()}
                    for r in sim_config.restraints:
                        if not r.enabled:
                            colored_echo(f"  - {r.name}: DISABLED (skipping)", phase="build")
                            continue

                        # Create restraint definition from config
                        restraint_def = RestraintFactory.from_config(r.model_dump())

                        # Validate the selection resolves to exactly one atom each
                        try:
                            indices1 = restraint_def.atom1.resolve(omm_topology, components)
                            indices2 = restraint_def.atom2.resolve(omm_topology, components)

                            if len(indices1) != 1:
                                colored_echo(
                                    f"Error: Restraint '{r.name}' atom1 selection matched "
                                    f"{len(indices1)} atoms (need exactly 1)",
                                    err=True,
                                    level=logging.ERROR,
                                )
                                sys.exit(1)
                            if len(indices2) != 1:
                                colored_echo(
                                    f"Error: Restraint '{r.name}' atom2 selection matched "
                                    f"{len(indices2)} atoms (need exactly 1)",
                                    err=True,
                                    level=logging.ERROR,
                                )
                                sys.exit(1)

                            colored_echo(
                                f"  - {r.name}: atom {indices1[0]} <-> atom {indices2[0]} "
                                f"(type={r.type.value}, d={r.distance} A, "
                                f"k={r.force_constant} kJ/mol/nm^2)",
                                phase="build",
                            )
                            restraint_defs.append(restraint_def)

                        except ValueError as e:
                            colored_echo(
                                f"Error: Restraint '{r.name}' invalid: {e}",
                                err=True,
                                level=logging.ERROR,
                            )
                            sys.exit(1)

                    # Apply all validated restraints to the system
                    if restraint_defs:
                        apply_restraints(restraint_defs, omm_topology, omm_system, components)
                        colored_echo(
                            f"Successfully applied {len(restraint_defs)} restraint(s)",
                            phase="build",
                        )

                from polyzymd.core.components import atom_segids
                from polyzymd.simulation.artifact_integrity import publish_build_bundle

                publish_build_bundle(
                    working_dir,
                    omm_topology,
                    omm_system,
                    omm_positions,
                    sim_config,
                    provenance=builder.build_provenance,
                    segids=atom_segids(builder.components(), omm_system.getNumParticles()),
                    components=builder.components(),
                )

                colored_echo("System built successfully!", phase="build")
                _echo_audit(working_dir, phase="build")
                colored_echo(f"Output directory: {_shown(working_dir)}", phase="build")
                colored_echo("Files saved:", phase="build")
                colored_echo("  - solvated_system.pdb (topology + positions)", phase="build")
                colored_echo("  - system.xml (OpenMM system with restraints)", phase="build")
                colored_echo(
                    "  - build_provenance.json, build_provenance.md (build record and audit)",
                    phase="build",
                )
                colored_echo(
                    "Use 'polyzymd submit' to submit for HPC execution,",
                    phase="build",
                )
                colored_echo(
                    "or 'polyzymd run' to run it on this machine.",
                    phase="build",
                )
            build_lock.__exit__(None, None, None)
            new_run_dir = None

    except PydanticValidationError as e:
        report_config_error(e, config)
        sys.exit(1)

    except ArtifactIntegrityError as e:
        # A failed physics audit, or a build that no audit vouches for.
        colored_echo(str(e), err=True, level=logging.ERROR)
        sys.exit(1)

    except FileNotFoundError as e:
        colored_echo(f"File not found: {e}", err=True, level=logging.ERROR)
        sys.exit(1)

    except ValueError as e:
        colored_echo(f"Validation error: {e}", err=True, level=logging.ERROR)
        sys.exit(1)

    except NotImplementedError as e:
        colored_echo(f"Not yet supported: {e}", err=True, level=logging.ERROR)
        sys.exit(1)

    except Exception as e:
        colored_echo(f"Unexpected error: {e}", err=True, level=logging.ERROR)
        colored_echo(
            "This may be a bug. Re-run with --verbose for details.",
            err=True,
            level=logging.ERROR,
        )
        if LOGGER.level == logging.DEBUG:
            import traceback

            traceback.print_exc()
        sys.exit(1)

    finally:
        if new_run_dir is not None:
            _remove_empty_run_dir(new_run_dir)


# =============================================================================
# Run Command
# =============================================================================


def _print_run_dry_run_report(
    sim_config: "SimulationConfig",
    config_path: str,
    replicate_list: list[int],
    engine: str,
    gmx_path: str | None,
) -> None:
    """Print a preview report for ``run --dry-run``.

    Parameters
    ----------
    sim_config : SimulationConfig
        Validated simulation configuration.
    config_path : str
        Path to the YAML configuration file.
    replicate_list : list[int]
        Replicates that would be run.
    engine : str
        Execution engine (``"gromacs"`` or ``"openmm"``).
    gmx_path : str or None
        Optional GROMACS executable path.
    """
    phase = "simulation"
    colored_echo("=" * 60, phase=phase)
    colored_echo("DRY RUN — Run Command Preview", phase=phase)
    colored_echo("=" * 60, phase=phase)
    colored_echo(phase=phase)

    colored_echo("Configuration Summary:", phase=phase)
    colored_echo(f"  Name: {sim_config.name}", phase=phase)
    if sim_config.description:
        colored_echo(f"  Description: {sim_config.description}", phase=phase)
    colored_echo(f"  Config file: {config_path}", phase=phase)
    colored_echo(f"  Engine: {engine}", phase=phase)
    if engine == "gromacs":
        colored_echo(f"  GROMACS executable: {gmx_path or 'gmx'}", phase=phase)
    _echo_box_plan(sim_config, phase=phase)
    colored_echo(phase=phase)

    colored_echo("Replicates:", phase=phase)
    colored_echo(f"  Count: {len(replicate_list)}", phase=phase)
    colored_echo(f"  IDs: {replicate_list}", phase=phase)
    colored_echo(phase=phase)

    colored_echo("Planned output:", phase=phase)
    unbuildable: list[int] = []
    for rep in replicate_list:
        working_dir = sim_config.get_working_directory(rep)
        colored_echo(f"  Replicate {rep}:", phase=phase)
        colored_echo(f"    Working dir: {_shown(working_dir)}", phase=phase)
        if engine == "gromacs":
            gromacs_dir = sim_config.get_working_directory(rep) / "gromacs"
            colored_echo(f"    GROMACS dir: {_shown(gromacs_dir)}", phase=phase)
        else:
            plan, can_run = _openmm_run_plan(sim_config, rep, config_path)
            colored_echo(f"    Workflow: {plan}", phase=phase)
            if not can_run:
                unbuildable.append(rep)

    colored_echo(phase=phase)
    if unbuildable:
        colored_echo(
            f"Dry run complete. No files were written. The run would stop at replicates "
            f"{unbuildable} (see above).",
            phase=phase,
            level=logging.ERROR,
        )
        colored_echo("=" * 60, phase=phase)
        sys.exit(1)
    colored_echo("Dry run complete. No files were written.", phase=phase)
    colored_echo("=" * 60, phase=phase)


def _openmm_run_plan(sim_config: "SimulationConfig", replicate: int, config_path: str) -> tuple:
    """Return what ``polyzymd run`` would do for one replicate, and whether it can.

    Reads ``progress.json`` with the config's production length, and checks
    the build and the frame spacing as the run does, without writing anything.
    """
    from polyzymd.simulation.artifact_integrity import (
        ArtifactIntegrityError,
        run_started,
        validate_build_bundle,
    )
    from polyzymd.simulation.progress import load_or_scan_progress

    working_dir = sim_config.get_working_directory(replicate)
    production = sim_config.simulation_phases.production
    total_steps = int(production.duration * 1e6 / production.time_step)
    progress = None
    if working_dir.is_dir() and (working_dir / "progress.json").is_file():
        progress = load_or_scan_progress(
            working_dir=working_dir,
            total_steps=total_steps,
            total_samples=production.samples,
            timestep_fs=production.time_step,
            replicate=replicate,
        )
    try:
        validate_build_bundle(working_dir, sim_config, config_path=config_path, replicate=replicate)
        build_ok = True
    except ArtifactIntegrityError:
        build_ok = False
    if progress is not None and progress.segments:
        if progress.is_complete:
            return "already complete; nothing to run", True
        if not build_ok and not _build_matches_recorded_length(
            working_dir, sim_config, config_path, replicate
        ):
            return "refused: the build no longer matches the config", False
        try:
            _refuse_frame_spacing_change(progress, working_dir, replicate, total_steps, production)
        except ArtifactIntegrityError as exc:
            return f"refused: {' '.join(str(exc).split())}", False
        return (
            "continue production from its saved state, from step "
            f"{progress.total_steps_completed} to {progress.total_steps_requested}",
            True,
        )
    if build_ok:
        return "reuse the audited build -> minimize -> equilibrate -> production", True
    if run_started(working_dir):
        return "refused: the run has started but its build no longer matches the config", False
    missing = _missing_build_modules()
    if missing:
        return (
            "needs a build, which this environment cannot make (it has no "
            f"{', '.join(missing)}): run polyzymd build in the build environment first",
            False,
        )
    return "build -> minimize -> equilibrate -> production", True


@cli.command(
    help=(
        "Build and run simulations locally with a selected engine. "
        "Use --engine gromacs for full local GROMACS workflow, or "
        "--engine openmm for local OpenMM execution. Use --dry-run for "
        "preview-only validation without writing files."
    ),
)
@click.option(
    "-c",
    "--config",
    required=True,
    type=click.Path(exists=True),
    help="Path to YAML configuration file",
)
@click.option(
    "-r",
    "--replicates",
    default=None,
    type=str,
    help="Replicate range (e.g., '1', '1-3', '1,3,5'). Default: 1",
)
@click.option(
    "--scratch-dir",
    default=None,
    type=click.Path(),
    help="Scratch directory for simulation output (trajectories, checkpoints)",
)
@click.option(
    "--projects-dir",
    default=None,
    type=click.Path(),
    help="Projects directory for scripts and logs (long-term storage)",
)
@click.option(
    "--gmx-path",
    default=None,
    help="Path to GROMACS executable (only valid with --engine gromacs)",
)
@click.option(
    "--engine",
    default=None,
    type=click.Choice(["gromacs", "openmm"], case_sensitive=False),
    help="Simulation engine to run locally. Default: the config's engine.",
)
@click.option(
    "--dry-run",
    is_flag=True,
    help="Validate config and preview planned execution without writing files",
)
def run(
    config: str,
    replicates: str | None,
    scratch_dir: str | None,
    projects_dir: str | None,
    gmx_path: str | None,
    engine: str | None,
    dry_run: bool,
) -> None:
    """Build and run a simulation locally.

    For each replicate, this command builds the system and executes the full
    local simulation workflow using the selected engine. It reuses the build
    of an earlier ``polyzymd build`` when one exists for the config, and logs
    which build it uses.

    Use ``--dry-run`` to validate the configuration and preview planned output
    without building or running.

    \b
    Notes:
        - ``--engine gromacs`` requires GROMACS to be installed and accessible
        - ``--gmx-path`` is valid only with ``--engine gromacs``
        - ``--dry-run`` validates and previews without writing files
    """
    if engine is None:
        from polyzymd.config.schema import SimulationConfig

        try:
            engine = SimulationConfig.from_yaml(config).engine
        except Exception:  # noqa: BLE001 - the full load below reports the problem
            engine = "openmm"
    engine = engine.lower()
    if engine == "openmm":
        warn_if_wrong_pixi_env(
            "run --engine openmm",
            SIM_PIXI_ENVS,
            detail="OpenMM execution uses the split CUDA simulation environments.",
        )
    else:
        warn_if_wrong_pixi_env(
            "run --engine gromacs",
            "build",
            detail="Local GROMACS orchestration should start from the build environment.",
        )

    from pydantic import ValidationError as PydanticValidationError

    from polyzymd.config.schema import SimulationConfig
    from polyzymd.simulation.signals import EXIT_CODE_INTERRUPTED, GracefulExit

    if engine == "openmm" and gmx_path is not None:
        raise click.UsageError("--gmx-path can only be used with --engine gromacs")

    replicate_list = _resolve_replicates_option(replicates)

    colored_echo(f"Loading configuration from: {config}", phase="simulation")

    try:
        sim_config = load_config_or_exit(config)
        colored_echo(f"Running local simulation: {sim_config.name}", phase="simulation")
        colored_echo(f"Engine: {engine}", phase="simulation")
        # The input files are checked when a replicate is built (the builder
        # checks them); a run that reuses a build, as in a sim-cuda-*
        # environment without RDKit or OpenFF, does not read them.
        sim_config.require_buildable(engine, inputs=False)

        # Override directories if provided via CLI
        if scratch_dir:
            sim_config.output.scratch_directory = Path(scratch_dir)
        if projects_dir:
            sim_config.output.projects_directory = Path(projects_dir)

        if dry_run:
            _print_run_dry_run_report(
                sim_config=sim_config,
                config_path=config,
                replicate_list=replicate_list,
                engine=engine,
                gmx_path=gmx_path,
            )
            return

        resolved_gmx_path = gmx_path or "gmx"

        # Refuse before any replicate runs, so a range never stops half done.
        for rep in replicate_list:
            _refuse_own_protocol(sim_config.get_working_directory(rep), "run")
        succeeded = 0
        for rep in replicate_list:
            current_rep = rep
            colored_echo(
                f"\n--- Replicate {rep} ({succeeded + 1}/{len(replicate_list)}) ---",
                phase="simulation",
            )

            if engine == "gromacs":
                _run_gromacs_impl(
                    sim_config=sim_config,
                    replicate=rep,
                    gmx_path=resolved_gmx_path,
                    config_path=str(Path(config).resolve()),
                )
            else:
                _run_openmm_impl(
                    sim_config=sim_config,
                    replicate=rep,
                    config_path=str(Path(config).resolve()),
                )

            succeeded += 1

        if len(replicate_list) > 1:
            colored_echo(
                f"\nAll {succeeded} replicate(s) completed successfully.", phase="simulation"
            )

    except GracefulExit:
        # A signal stopped the run after it saved its state; `run` continues it.
        _echo_resume_hint(str(Path(config).resolve()), current_rep)
        sys.exit(EXIT_CODE_INTERRUPTED)

    except PydanticValidationError as e:
        report_config_error(e, config)
        sys.exit(1)

    except ArtifactIntegrityError as e:
        # A failed physics audit, or a build that no audit vouches for.
        colored_echo(str(e), err=True, level=logging.ERROR)
        _record_run_error(locals().get("sim_config"), locals().get("current_rep"), str(e))
        sys.exit(1)

    except FileNotFoundError as e:
        colored_echo(f"File not found: {e}", err=True, level=logging.ERROR)
        _record_run_error(locals().get("sim_config"), locals().get("current_rep"), str(e))
        sys.exit(1)

    except ValueError as e:
        colored_echo(f"Validation error: {e}", err=True, level=logging.ERROR)
        _record_run_error(locals().get("sim_config"), locals().get("current_rep"), str(e))
        sys.exit(1)

    except (RuntimeError, OSError) as e:
        _record_run_error(locals().get("sim_config"), locals().get("current_rep"), str(e))
        colored_echo(f"Unexpected error: {e}", err=True, level=logging.ERROR)
        colored_echo(
            "This may be a bug. Re-run with --verbose for details.",
            err=True,
            level=logging.ERROR,
        )
        if LOGGER.level == logging.DEBUG:
            import traceback

            traceback.print_exc()
        sys.exit(1)

    except Exception as e:  # noqa: BLE001 - only OpenMM's own exception is handled here
        if type(e).__name__ != "OpenMMException":
            raise
        message = " ".join(str(e).split())
        colored_echo(f"OpenMM error: {message}", err=True, level=logging.ERROR)
        hint = _openmm_error_hint(message)
        if hint:
            colored_echo(hint, err=True, level=logging.ERROR)
        _record_run_error(locals().get("sim_config"), locals().get("current_rep"), message)
        sys.exit(1)


def _openmm_error_hint(message: str) -> str | None:
    """Return what to do about an OpenMM platform error, or None."""
    from polyzymd.cli.env_warnings import get_active_pixi_environment

    env = get_active_pixi_environment()
    if "CUDA_ERROR_UNSUPPORTED_PTX_VERSION" in message or ("CUDA" in message and env == "build"):
        return (
            "fix: the OpenMM of this environment needs a newer NVIDIA driver than this "
            "machine has. Run in a sim-cuda-* environment whose CUDA version the driver "
            "supports (nvidia-smi prints it), for example: pixi run -e sim-cuda-12-6 "
            "polyzymd run ... See Hardware platforms, Run on a local NVIDIA GPU."
        )
    if "CUDA" in message:
        return (
            "fix: check the CUDA platform and driver; see Hardware platforms, Run on a "
            "local NVIDIA GPU."
        )
    return None


def _record_run_error(sim_config: object, replicate: object, message: str) -> None:
    """Write the error that stopped a local run beside it, for ``polyzymd status``."""
    from polyzymd.cli.status_report import LOCAL_RUN_ERROR

    if sim_config is None or replicate is None:
        return
    try:
        working_dir = Path(sim_config.get_working_directory(replicate))
        if working_dir.is_dir():
            (working_dir / LOCAL_RUN_ERROR).write_text(" ".join(message.split()) + "\n")
    except Exception:  # noqa: BLE001 - recording the error must not hide it
        return


def _run_gromacs_impl(
    sim_config: "SimulationConfig",
    replicate: int,
    gmx_path: str,
    config_path: str = "",
) -> None:
    """Run simulation using GROMACS.

    Parameters
    ----------
    sim_config : SimulationConfig
        Validated simulation configuration.
    replicate : int
        Replicate number.
    gmx_path : str
        Path to GROMACS executable.
    config_path : str
        The config file, recorded in ``gromacs/progress.json``.
    """
    from datetime import datetime, timezone

    from polyzymd.analyses.shared.gromacs import system_prefix
    from polyzymd.builders.system_builder import SystemBuilder
    from polyzymd.exporters.gromacs import (
        GromacsError,
        GromacsExporter,
        GromacsInterrupted,
        GromacsRunner,
    )

    working_dir = sim_config.get_working_directory(replicate)
    _refuse_own_protocol(working_dir, "run")
    # Determine output directory for GROMACS files
    gromacs_dir = working_dir / "gromacs"
    production_state = "run"

    # Reuse the files of an earlier `polyzymd build --format gromacs`.
    prefix = system_prefix(sim_config)
    exported = (f"{prefix}.top", f"{prefix}.gro", "em.mdp", "prod.mdp")
    if all((gromacs_dir / name).is_file() for name in exported):
        from polyzymd.simulation.artifact_integrity import require_audited_build

        production_state = _gromacs_production_state(
            sim_config, working_dir, replicate, config_path
        )
        if production_state == "complete":
            from polyzymd.exporters.gromacs import postprocessing_needed

            if not postprocessing_needed(gromacs_dir):
                return
            colored_echo(
                "Its post-processed trajectories (prod_nojump.xtc, prod_centered.xtc) are "
                "missing or older than prod.xtc; writing them again.",
                phase="export",
            )
            production_state = "postprocess"
        if production_state != "postprocess":
            # Only files a passing audit vouches for, unchanged since, may run.
            require_audited_build(
                working_dir,
                sim_config,
                "gromacs",
                config_path=config_path or None,
                replicate=replicate,
            )
        colored_echo(f"Reusing the GROMACS files in {_shown(gromacs_dir)}", phase="export")
        eq_mdp_names = sorted(path.name for path in gromacs_dir.glob("eq_*.mdp"))
    else:
        from polyzymd.simulation.artifact_integrity import assert_rebuild_allowed

        assert_rebuild_allowed(working_dir)
        click.echo(f"Building system for replicate {replicate}...")
        builder = SystemBuilder.from_config(sim_config)
        new_run_dir = not working_dir.exists()
        try:
            interchange = builder.build_from_config(
                config=sim_config,
                working_dir=working_dir,
                polymer_seed=replicate,
            )
        except BaseException:
            if new_run_dir:
                _remove_empty_run_dir(working_dir)
            raise

        # Get component info for position restraints
        component_info = builder.get_component_info()

        # Export to GROMACS format
        colored_echo("Exporting to GROMACS format...", phase="export")
        exporter = GromacsExporter(
            interchange=interchange,
            config=sim_config,
            component_info=component_info,
            replicate=replicate,
            glycam_sites=builder.glycam_sites,
            protein_molecules=builder.protein_molecule_ranges,
        )
        export_result = exporter.export(
            output_dir=gromacs_dir,
            gmx_command=gmx_path,
        )
        from polyzymd.core.components import write_index

        write_index(gromacs_dir / "components.ndx", builder.components())
        from polyzymd.simulation.artifact_integrity import write_gromacs_build_manifest

        write_gromacs_build_manifest(
            working_dir,
            gromacs_dir,
            sim_config,
            interchange.topology.n_atoms,
            builder.build_provenance,
            components=builder.components(),
        )

        colored_echo(f"\nGROMACS files exported to: {_shown(gromacs_dir)}", phase="export")
        _echo_audit(working_dir, phase="export")
        colored_echo("Files generated:", phase="export")
        colored_echo(f"  - {export_result['gro'].name} (coordinates)", phase="export")
        colored_echo(f"  - {export_result['top'].name} (topology)", phase="export")
        colored_echo("  - *.itp (molecule parameters)", phase="export")
        colored_echo(f"  - {export_result['em_mdp'].name} (energy minimization)", phase="export")
        for eq_mdp in export_result["eq_mdps"]:
            colored_echo(f"  - {eq_mdp.name} (equilibration)", phase="export")
        colored_echo(f"  - {export_result['prod_mdp'].name} (production)", phase="export")
        if export_result.get("posres_defines"):
            colored_echo("Position restraints added to molecule ITP files:", phase="export")
            for component, define in export_result["posres_defines"].items():
                colored_echo(f"  - {component}: #ifdef {define}", phase="export")
        colored_echo(f"  - {export_result['run_script'].name} (run script)", phase="export")
        eq_mdp_names = [p.name for p in export_result["eq_mdps"]]
        prefix = export_result["gro"].stem

    # Run GROMACS workflow
    colored_echo("\nStarting GROMACS simulation...", phase="export")
    colored_echo(f"Using GROMACS executable: {gmx_path}", phase="export")

    run_start = datetime.now(timezone.utc).replace(microsecond=0)
    try:
        from polyzymd.engines import create_engine

        # The same mdrun flags a SLURM job gets: threads, ranks, GPU offload.
        mdrun_flags = (
            create_engine(sim_config, override="gromacs", defer_binary=True).local_mdrun_flags(
                gmx_path
            )
            if getattr(sim_config, "gromacs", None) is not None
            else {}
        )
        if mdrun_flags:
            colored_echo(f"mdrun flags: {mdrun_flags['prod']}", phase="export")
        runner = GromacsRunner(
            working_dir=gromacs_dir,
            prefix=prefix,
            equilibration_mdps=eq_mdp_names,
            gmx_command=gmx_path,
            mdrun_flags=mdrun_flags,
        )
        try:
            if production_state == "continue":
                runner.continue_production()
            elif production_state == "postprocess":
                runner.run_postprocessing()
            else:
                runner.run_full_workflow()
        except GromacsInterrupted as stop:
            _save_gromacs_progress(sim_config, gromacs_dir, replicate, config_path, run_start)
            command = (
                f"polyzymd run -c {_shown(Path(config_path)) if config_path else '<config.yaml>'}"
                f" -r {replicate}"
            )
            colored_echo(
                f"\n{stop.description} was stopped by signal {stop.signal_number}. "
                f"{_gromacs_stop_outcome(stop.description, gromacs_dir)} Run again with: "
                f"{command}",
                err=True,
                level=logging.WARNING,
            )
            from polyzymd.simulation.signals import EXIT_CODE_INTERRUPTED

            sys.exit(EXIT_CODE_INTERRUPTED)

        _save_gromacs_progress(sim_config, gromacs_dir, replicate, config_path, run_start)

        colored_echo("\nGROMACS simulation completed successfully!", phase="export")
        colored_echo(f"Output directory: {_shown(gromacs_dir)}", phase="export")

    except GromacsError as e:
        colored_echo(f"\nGROMACS simulation failed: {e}", err=True, level=logging.ERROR)
        colored_echo(f"Check log files in: {_shown(gromacs_dir)}", err=True, level=logging.ERROR)
        sys.exit(1)

    except FileNotFoundError as e:
        colored_echo(f"\nError: {e}", err=True, level=logging.ERROR)
        colored_echo(
            "Ensure GROMACS is installed and in your PATH, or use --gmx-path.",
            err=True,
            level=logging.ERROR,
        )
        sys.exit(1)


def _gromacs_production_state(
    sim_config: "SimulationConfig",
    working_dir: Path,
    replicate: int,
    config_path: str,
) -> str:
    """Return what a local GROMACS run does with this replicate's production.

    ``"complete"`` (after saying so), ``"continue"`` when production started
    and ``prod.cpt`` lets it continue, or ``"run"`` for a run from
    minimization (production has not started).

    Raises
    ------
    ArtifactIntegrityError
        When production started but left no checkpoint to continue from; the
        message says how many steps ran and how to start production again.
    """
    from polyzymd.engines.gromacs.progress import (
        _parse_gromacs_log,
        load_or_scan_gromacs_progress,
    )
    from polyzymd.simulation.artifact_integrity import ArtifactIntegrityError, run_started

    gromacs_dir = working_dir / "gromacs"
    if not run_started(working_dir):
        return "run"
    production = sim_config.simulation_phases.production
    progress = load_or_scan_gromacs_progress(
        working_dir=gromacs_dir,
        config_path=config_path,
        replicate=replicate,
        total_steps=int(production.duration * 1e6 / production.time_step),
        total_samples=production.samples,
        timestep_fs=production.time_step,
    )
    if progress.is_complete:
        colored_echo(
            f"Replicate {replicate} is already complete "
            f"({progress.total_steps_completed}/{progress.total_steps_requested} "
            "production steps); nothing to do.",
            phase="export",
        )
        return "complete"
    started = sorted(
        path.name
        for path in [*gromacs_dir.glob("prod*"), gromacs_dir / "state.cpt"]
        if path.exists() and path.suffix != ".mdp"
    )
    if not started:
        return "run"
    if (gromacs_dir / "prod.cpt").is_file() and (gromacs_dir / "prod.tpr").is_file():
        colored_echo(
            f"Production of replicate {replicate} stopped at "
            f"{progress.total_steps_completed}/{progress.total_steps_requested} steps; "
            "continuing it from prod.cpt.",
            phase="export",
        )
        return "continue"
    ran = int(_parse_gromacs_log(gromacs_dir / "prod.log")["steps_completed"])
    raise ArtifactIntegrityError(
        f"Production of replicate {replicate} started in {_shown(gromacs_dir)} "
        f"({', '.join(started[:4])}) and ran about {ran} of "
        f"{progress.total_steps_requested} steps, but mdrun wrote no checkpoint "
        "(prod.cpt), so it cannot continue. To run production again from the end of "
        f"equilibration, move the prod.* files of {_shown(gromacs_dir)} into another "
        "folder (keep prod.mdp), then run the same command again."
    )


def _gromacs_stop_outcome(description: str, gromacs_dir: Path) -> str:
    """Say what a signal stop of one GROMACS step left, and what the next run does."""
    if "production" in description.lower():
        if (gromacs_dir / "prod.cpt").is_file():
            return "prod.cpt holds its latest checkpoint; the next run continues from it."
        return (
            "No checkpoint (prod.cpt) was found, so production cannot continue; the next "
            "run says how to start it again."
        )
    if "trjconv" in description:
        return "The next run writes the post-processed trajectories again."
    return "Minimization and equilibration have no checkpoint; the next run starts them again."


def _save_gromacs_progress(
    sim_config: "SimulationConfig",
    gromacs_dir: Path,
    replicate: int,
    config_path: str,
    run_start: object,
) -> None:
    """Record the GROMACS stages and production this run reached in ``progress.json``."""
    from polyzymd.engines import create_engine
    from polyzymd.engines.gromacs.progress import record_run_provenance, started_since
    from polyzymd.simulation.progress import save_progress

    engine = create_engine(sim_config, override="gromacs", defer_binary=True)
    progress = engine.load_or_scan_progress(gromacs_dir, replicate)
    progress.config_path = config_path
    record_run_provenance(
        started_since([*progress.equilibration_stages, *progress.segments], run_start)
    )
    save_progress(gromacs_dir, progress)


def _run_openmm_impl(
    sim_config: "SimulationConfig",
    replicate: int,
    config_path: str = "",
) -> None:
    """Build and run a full local OpenMM simulation.

    Parameters
    ----------
    sim_config : SimulationConfig
        Validated simulation configuration.
    replicate : int
        Replicate number.
    config_path : str
        The config file, recorded in ``progress.json``.
    """
    from polyzymd.simulation.artifact_integrity import (
        ArtifactIntegrityError,
        replicate_lock,
        run_started,
        validate_build_bundle,
    )
    from polyzymd.simulation.progress import (
        calculate_report_interval,
        load_or_scan_progress,
        save_progress,
    )

    sim_config.require_engine_barostats("openmm")

    production = sim_config.simulation_phases.production
    working_dir = sim_config.get_working_directory(replicate)
    _refuse_own_protocol(working_dir, "run")
    total_steps = int(production.duration * 1e6 / production.time_step)
    report_interval = calculate_report_interval(total_steps, production.samples)

    # Reuse the build of an earlier `polyzymd build` when it matches this config.
    try:
        validate_build_bundle(working_dir, sim_config, config_path=config_path, replicate=replicate)
        not_reused: ArtifactIntegrityError | None = None
    except ArtifactIntegrityError as reason:
        not_reused = reason
    if not_reused is not None and not run_started(working_dir):
        _require_build_environment(working_dir, replicate, config_path, not_reused, sim_config)
    # A started production may continue with a new production length, as a
    # SLURM chain does; any other change to the build or config is refused.
    length_changed_only = not_reused is not None and _build_matches_recorded_length(
        working_dir, sim_config, config_path, replicate
    )

    # progress.json records each stage and segment, and the trajectory hash of
    # each finished segment, as a run under SLURM does.
    working_dir.mkdir(parents=True, exist_ok=True)
    # The lock tells `status` and later jobs that this run is alive.
    with replicate_lock(working_dir):
        from polyzymd.cli.status_report import LOCAL_RUN_ERROR

        # The error of an earlier attempt no longer describes this replicate.
        (working_dir / LOCAL_RUN_ERROR).unlink(missing_ok=True)
        progress = load_or_scan_progress(
            working_dir=working_dir,
            config_path=config_path,
            total_steps=total_steps,
            total_samples=production.samples,
            timestep_fs=production.time_step,
            replicate=replicate,
        )
        # Nothing is written until the run is sure to go ahead: a refusal
        # leaves progress.json as it was.

        # A replicate whose production has started continues from its own
        # saved state, as the SLURM chain does; it is never started again.
        if progress.segments:
            if progress.is_complete:
                colored_echo(
                    f"Replicate {replicate} is already complete "
                    f"({progress.total_steps_completed}/{progress.total_steps_requested} "
                    "production steps); nothing to do.",
                    phase="simulation",
                )
                return
            if not_reused is not None and not length_changed_only:
                raise ArtifactIntegrityError(
                    f"Cannot continue replicate {replicate}: its build in {_shown(working_dir)} "
                    f"does not match this config: {not_reused}\n"
                    "Production has started, so it continues only with the config it started "
                    "with, apart from production.duration and samples. The build record keeps "
                    "only a hash of the config, so PolyzyMD cannot say which setting changed. "
                    "Restore the config (and any changed build file). To simulate the changed "
                    "settings, make them a new condition (polyzymd study add-condition NAME "
                    "--from <this condition>) and build it."
                )
            _refuse_frame_spacing_change(progress, working_dir, replicate, total_steps, production)
            if length_changed_only:
                colored_echo(
                    "The config changes only the production length; continuing to "
                    f"{progress.total_steps_requested} steps.",
                    phase="simulation",
                )
            _resume_production_locked(config_path, sim_config, working_dir, replicate, progress)
            colored_echo("OpenMM simulation completed successfully.", phase="simulation")
            colored_echo(f"Output directory: {_shown(working_dir)}", phase="simulation")
            return

        save_progress(working_dir, progress)
        reuse_build = not_reused is None
        if not reuse_build and (working_dir / "system.xml").exists():
            # Say why the existing build is not used; never rebuild a started run.
            colored_echo(
                f"Not reusing the build in {_shown(working_dir)}: {not_reused}", phase="simulation"
            )
            from polyzymd.simulation.artifact_integrity import assert_rebuild_allowed

            assert_rebuild_allowed(working_dir)
        if reuse_build:
            colored_echo(f"Reusing the build in {_shown(working_dir)}", phase="simulation")
        else:
            colored_echo(f"Building the system in {_shown(working_dir)}", phase="simulation")
        _run_initial_segment(
            sim_config=sim_config,
            working_dir=working_dir,
            replicate=replicate,
            skip_build=reuse_build,
            duration_ns=production.duration,
            num_samples=production.samples,
            timestep_fs=production.time_step,
            report_interval=report_interval,
            checkpoint_interval_s=production.checkpoint_interval,
        )
    colored_echo("OpenMM simulation completed successfully.", phase="simulation")
    colored_echo(f"Output directory: {_shown(working_dir)}", phase="simulation")


#: Modules ``polyzymd build`` needs; the sim-cuda-* environments leave them out.
BUILD_MODULES = ("rdkit", "openff.toolkit", "openff.interchange")


def _build_matches_recorded_length(
    working_dir: Path, sim_config: "SimulationConfig", config_path: str, replicate: int
) -> bool:
    """Whether the build matches the config once production length is set back.

    Each production duration and samples the chain recorded is put back into a
    copy of the config (:func:`~polyzymd.simulation.artifact_integrity.length_variants`);
    True when the build record then validates. Those are the only settings a
    started chain may change. When ``output.naming_template`` names the
    replicate folder with ``{duration}``, the old length written into the
    template in its place (so the replicate keeps its folder) is accepted too.
    """
    from polyzymd.simulation.artifact_integrity import (
        ArtifactIntegrityError,
        length_variants,
        validate_build_bundle,
    )

    for config in length_variants(working_dir, sim_config, replicate):
        try:
            validate_build_bundle(working_dir, config, config_path=config_path, replicate=replicate)
        except ArtifactIntegrityError:
            continue
        return True
    return False


def _missing_build_modules() -> list[str]:
    """Return the modules of :data:`BUILD_MODULES` this environment cannot import."""
    import importlib.util

    missing = []
    for name in BUILD_MODULES:
        try:
            found = importlib.util.find_spec(name) is not None
        except (ImportError, ValueError):
            found = False
        if not found:
            missing.append(name)
    return missing


def _require_build_environment(
    working_dir: Path,
    replicate: int,
    config_path: str,
    reason: Exception,
    sim_config: "SimulationConfig | None" = None,
) -> None:
    """Stop before writing anything when the replicate needs a build this environment cannot make.

    Raises
    ------
    ArtifactIntegrityError
        Naming why the build cannot be used and the command that builds it.
    """
    from polyzymd.simulation.artifact_integrity import ArtifactIntegrityError

    missing = _missing_build_modules()
    if not missing:
        return
    config_shown = _shown(Path(config_path)) if config_path else "<config.yaml>"
    project = os.environ.get("PIXI_PROJECT_MANIFEST")
    manifest = f" --manifest-path {project}" if project else ""
    built = (working_dir / "system.xml").exists()
    if built:
        state = f"has a build that cannot be used ({_shown(working_dir)}): {reason}"
    else:
        state = f"has not been built ({_shown(working_dir)})."
        template = getattr(getattr(sim_config, "output", None), "naming_template", "")
        if isinstance(template, str) and "{" in template.replace("{replicate}", ""):
            state += (
                f" The folder name comes from output.naming_template ({template}); if you "
                "changed a setting it uses, such as production.duration or the temperature, "
                "an existing replicate is in a folder with the old name."
            )
    raise ArtifactIntegrityError(
        f"Replicate {replicate} {state}\n"
        f"This environment cannot build systems (it has no {', '.join(missing)}). "
        + ("Restore the build's files if you changed them, or build" if built else "Build")
        + " the replicate in the build environment, then run it here:\n"
        f"  pixi run{manifest} -e build polyzymd build -c {config_shown} -r {replicate}\n"
        f"  polyzymd run -c {config_shown} -r {replicate}"
    )


def _refuse_frame_spacing_change(
    progress: "SimulationProgress",
    working_dir: Path,
    replicate: int,
    total_steps: int,
    production: object,
) -> None:
    """Refuse, before anything is written, a continuation that would change the frame spacing."""
    from polyzymd.simulation.artifact_integrity import ArtifactIntegrityError
    from polyzymd.simulation.progress import (
        ReportIntervalChangeError,
        check_report_interval_unchanged,
        get_next_segment_info,
    )

    following = get_next_segment_info(progress, total_steps, production.samples)
    if following is None:
        return
    try:
        check_report_interval_unchanged(
            progress,
            working_dir,
            following["segment_index"],
            following["report_interval"],
            command="run",
        )
    except ReportIntervalChangeError as exc:
        raise ArtifactIntegrityError(f"Cannot continue replicate {replicate}: {exc}") from exc


def _resume_production_locked(
    config_path: str,
    sim_config: "SimulationConfig",
    working_dir: Path,
    replicate: int,
    progress: "SimulationProgress",
) -> None:
    """Continue a started production from its saved state until it is complete.

    Runs the next segment as ``polyzymd run-segment`` does (the command each
    SLURM job of a chain runs), until ``progress.json`` records every
    production step. The caller holds the replicate lock.

    Raises
    ------
    SystemExit
        With the code ``run-segment`` exits with when a segment fails (1) or
        is interrupted again (99).
    """
    from polyzymd.simulation.progress import load_progress
    from polyzymd.simulation.signals import EXIT_CODE_INTERRUPTED

    colored_echo(
        f"Production of replicate {replicate} stopped at "
        f"{progress.total_steps_completed}/{progress.total_steps_requested} steps; "
        "continuing it from its saved state.",
        phase="simulation",
    )
    done = progress.total_steps_completed
    while True:
        try:
            _run_segment_locked(
                config=config_path,
                sim_config=sim_config,
                working_dir=working_dir,
                replicate=replicate,
                skip_build=True,
            )
        except SystemExit as exc:
            if exc.code in (0, None):
                return
            if exc.code == EXIT_CODE_INTERRUPTED:
                _echo_resume_hint(config_path, replicate)
            raise
        current = load_progress(working_dir)
        if current is None or current.is_complete:
            return
        if current.total_steps_completed <= done:
            raise RuntimeError(
                f"Replicate {replicate} made no progress in its last segment "
                f"({current.total_steps_completed}/{current.total_steps_requested} steps); "
                f"inspect {_shown(working_dir / 'progress.json')}."
            )
        done = current.total_steps_completed


def _echo_resume_hint(config_path: str, replicate: int) -> None:
    """Say that an interrupted run keeps its work and how to continue it."""
    colored_echo(
        f"Replicate {replicate} was interrupted; its state is saved. Continue it with: "
        f"polyzymd run -c {_shown(Path(config_path))} -r {replicate}",
        err=True,
        level=logging.WARNING,
    )


# =============================================================================
# Submit Command (SLURM)
# =============================================================================


def _slurm_summary(slurm: "SlurmConfig") -> str:
    """One line of what a job asks SLURM for, as the dry runs print it."""
    return (
        f"partition {slurm.partition}, qos {slurm.qos or '(none)'}, "
        f"time {slurm.time_limit}, account {slurm.account or '(none)'}, "
        f"memory {slurm.memory or '(site default)'}, GPUs {slurm.gpus}, "
        f"GPU type {slurm.gpu_type or '(any)'}, exclude {slurm.exclude or '(none)'}, "
        f"reservation {slurm.reservation or '(none)'}"
    )


def _shown_pixi_env(pixi_env: str) -> str:
    """The job's pixi environment; ``auto`` is chosen on each node when the job starts."""
    if pixi_env == "auto":
        return "auto (resolved per node at run time from the NVIDIA driver)"
    return pixi_env


def _warn_job_hardware(
    sim_config: "SimulationConfig",
    engine_name: str,
    preset: str,
    partition: str | None,
    job_gpus: int,
) -> None:
    """Print dry-run warnings when the job's hardware does not fit its config.

    Warns when an OpenMM config uses the CPU platform (generated OpenMM job
    scripts need CUDA), when a job asks for no GPU on the preset's GPU
    partition, and when a GROMACS config sets neither ``module_load`` nor
    ``command_prefix`` (a container), so ``gmx`` may be missing on the node.
    """
    from polyzymd.workflow.slurm import SlurmConfig

    preset_slurm = SlurmConfig.from_preset(preset)
    platform = str(getattr(getattr(sim_config, "openmm", None), "platform", "") or "")
    if engine_name == "openmm" and platform.upper().endswith("CPU"):
        colored_echo(
            "  warning: generated OpenMM job scripts need CUDA, but the config sets "
            "openmm.platform: CPU. Set openmm.platform: CUDA, or run on a CPU with "
            "`polyzymd run`.",
            phase="workflow",
        )
    elif not job_gpus and not partition and preset_slurm.gpus:
        colored_echo(
            f"  warning: the job asks for no GPU, but preset {preset} is set up for GPU "
            f"jobs on partition {preset_slurm.partition}; pass --partition with a "
            "partition that has CPU nodes",
            phase="workflow",
        )
    gromacs_cfg = getattr(sim_config, "gromacs", None)
    if engine_name == "gromacs" and not (gromacs_cfg.module_load or gromacs_cfg.command_prefix):
        colored_echo(
            "  warning: neither gromacs.module_load nor gromacs.command_prefix is set; the "
            "job runs the gmx on the node's PATH and fails if there is none. Set "
            "gromacs.module_load, or command_prefix for a container.",
            phase="workflow",
        )


def _print_gromacs_dry_run_details(
    sim_config: "SimulationConfig",
    preset: str,
    replicate_list: list[int],
    base_slurm: "SlurmConfig",
    partition: str | None = None,
) -> None:
    """Print GROMACS-specific dry-run details with effective SLURM configuration.

    Parameters
    ----------
    sim_config : SimulationConfig
        Validated simulation configuration.
    preset : str
        SLURM partition preset name.
    replicate_list : list[int]
        Replicates that would be submitted.
    base_slurm : SlurmConfig
        The preset with the command-line overrides applied.
    partition : str or None, optional
        CLI partition override.
    """
    from polyzymd.engines import create_engine

    phase = "workflow"
    engine_impl = create_engine(sim_config, override="gromacs", defer_binary=True)
    gromacs_cfg = sim_config.gromacs

    effective = engine_impl._resolve_slurm_config(base_slurm)
    effective_flags = engine_impl._resolve_mdrun_flags(effective)

    colored_echo("  SLURM configuration (effective):", phase=phase)
    colored_echo(f"    Partition:      {effective.partition}", phase=phase)
    colored_echo(f"    Time limit:     {effective.time_limit}", phase=phase)
    colored_echo(f"    Memory:         {effective.memory or '(site default)'}", phase=phase)
    colored_echo(f"    Account:        {effective.account or '(none)'}", phase=phase)
    colored_echo(f"    Email:          {effective.email or '(none)'}", phase=phase)
    colored_echo(f"    Nodes:          {effective.nodes}", phase=phase)
    colored_echo(f"    Tasks:          {effective.ntasks}", phase=phase)
    colored_echo(f"    CPUs/task:      {effective.cpus_per_task}", phase=phase)
    colored_echo(f"    GPUs:           {effective.gpus}", phase=phase)
    if effective.gpus:
        gpu_type = getattr(effective, "gpu_type", None) or "(any)"
        colored_echo(f"    GPU type:       {gpu_type}", phase=phase)
    if effective.constraint:
        colored_echo(f"    Constraint:     {effective.constraint}", phase=phase)
    if effective.nodelist:
        colored_echo(f"    Nodelist:       {effective.nodelist}", phase=phase)
    if effective.exclude:
        colored_echo(f"    Exclude:        {effective.exclude}", phase=phase)
    if getattr(effective, "reservation", None):
        colored_echo(f"    Reservation:    {effective.reservation}", phase=phase)
    if effective.qos:
        colored_echo(f"    QoS:            {effective.qos}", phase=phase)
    colored_echo(phase=phase)

    colored_echo("  GROMACS configuration:", phase=phase)
    colored_echo(f"    Binary:         {gromacs_cfg.gmx_binary or '(auto-detect)'}", phase=phase)
    colored_echo(f"    GPU mode:       {'yes' if gromacs_cfg.gpu else 'no'}", phase=phase)
    colored_echo(f"    ntmpi:          {gromacs_cfg.ntmpi}", phase=phase)
    colored_echo(f"    ntomp:          {gromacs_cfg.ntomp}", phase=phase)
    colored_echo(f"    mdrun flags:    {effective_flags or '(none)'}", phase=phase)
    if gromacs_cfg.module_load:
        colored_echo(f"    Module load:    {gromacs_cfg.module_load}", phase=phase)
    colored_echo(phase=phase)

    _warn_job_hardware(sim_config, "gromacs", preset, partition, effective.gpus)
    colored_echo("  Per-replicate output:", phase=phase)
    for rep in replicate_list:
        working_dir = sim_config.get_working_directory(rep) / "gromacs"
        script_dir = working_dir / "daisy_chain_scripts"
        script_name = f"run_rep{rep}.sh"
        colored_echo(f"    Rep {rep}:", phase=phase)
        colored_echo(f"      Working dir: {_shown(working_dir)}", phase=phase)
        colored_echo(f"      Script:      {script_dir / script_name}", phase=phase)


@cli.command(
    help=(
        "Submit self-resubmitting SLURM jobs for OpenMM or GROMACS. "
        "Use --engine to override the engine configured in YAML."
    )
)
@click.option(
    "-c",
    "--config",
    required=True,
    type=click.Path(exists=True),
    help="Path to YAML configuration file",
)
@click.option(
    "-r",
    "--replicates",
    default="1",
    help="Replicate range (e.g., '1-5', '1,3,5')",
)
@click.option(
    "--scratch-dir",
    default=None,
    type=click.Path(),
    help="Scratch directory for simulation output (high-performance storage)",
)
@click.option(
    "--projects-dir",
    default=None,
    type=click.Path(),
    help="Projects directory for scripts/logs (long-term storage)",
)
@click.option(
    "--preset",
    type=click.Choice(PRESET_NAMES),
    default="aa100",
    help=(
        "SLURM partition preset (default: aa100, CU Boulder Alpine). On another "
        "cluster use generic-gpu, which sets no account or QoS, with --partition."
    ),
)
@click.option(
    "--email",
    default="",
    help="Email for job notifications",
)
@click.option(
    "--dry-run",
    is_flag=True,
    help="Preview submission plan only (no files written, no submission)",
)
@click.option(
    "--generate-only",
    is_flag=True,
    help="Generate job scripts without submitting to SLURM",
)
@click.option(
    "--output-dir",
    default=None,
    help="Directory for job scripts (default: {projects_dir}/job_scripts)",
)
@click.option(
    "--time-limit",
    default=None,
    callback=lambda ctx, param, value: _check_time_limit(value),
    help="Override SLURM time limit (format: HH:MM:SS or M:SS)",
)
@click.option(
    "--memory",
    default=None,
    help="Override SLURM memory allocation (e.g. '4G', '8G'). Not needed for bridges2 (allocated per GPU).",
)
@click.option(
    "--account",
    default=None,
    help=(
        "Override SLURM account / allocation ID; '' removes the preset's. On bridges2, "
        "omit it to charge the login's default allocation."
    ),
)
@click.option(
    "--partition",
    default=None,
    help="Override SLURM partition",
)
@click.option(
    "--qos",
    default=None,
    help="Override SLURM QoS; '' writes no QoS line (a site without QoS).",
)
@click.option(
    "--gpu-type",
    default=None,
    help="GPU type for GRES (e.g., 'a100', 'a40', 'v100-32', 'mi100').",
)
@click.option(
    "--constraint",
    default=None,
    help=(
        "SLURM --constraint expression for node feature selection. "
        "Supports boolean expressions: 'A40' (single), 'A40|A100' (OR), 'avx2&rh8' (AND)."
    ),
)
@click.option(
    "--nodelist",
    default=None,
    help="SLURM --nodelist override (e.g., 'node01' or 'node[01-04]').",
)
@click.option(
    "--exclude",
    "exclude_nodes",
    default=None,
    help=(
        "SLURM --exclude override (e.g., 'bgpu-g4-u20,bgpu-g4-u24'). "
        "Replaces the preset's excluded-node list; pass an empty string to "
        "exclude nothing. Omit to keep the preset default."
    ),
)
@click.option(
    "--reservation",
    default=None,
    help="SLURM reservation to run in (e.g. a100_test on Alpine); '' removes the preset's.",
)
@click.option(
    "--openff-logs",
    "submit_openff_logs",
    is_flag=True,
    help="Enable verbose OpenFF logs in generated job scripts (suppressed by default)",
)
@click.option(
    "--skip-build",
    is_flag=True,
    hidden=True,
    help="No effect: jobs always load the build from 'polyzymd build'.",
)
@click.option(
    "--pixi-env",
    default=None,
    type=click.Choice(["auto", "build", *SIM_PIXI_ENVS]),
    help=(
        "Pixi environment for SLURM jobs. OpenMM uses capability-based auto routing. "
        "GROMACS maps auto to build and uses the configured site module or container."
    ),
)
@click.option(
    "--engine",
    default=None,
    type=click.Choice(["gromacs", "openmm"], case_sensitive=False),
    help="Engine override for submission backend (default: from config or openmm)",
)
@click.option(
    "--force",
    is_flag=True,
    help="Skip duplicate-job check and submit even if a SLURM job is already running for the replicate",
)
def submit(
    config: str,
    replicates: str,
    scratch_dir: str | None,
    projects_dir: str | None,
    preset: str,
    email: str,
    dry_run: bool,
    generate_only: bool,
    output_dir: str | None,
    time_limit: str | None,
    memory: str | None,
    account: str | None,
    partition: str | None,
    qos: str | None,
    gpu_type: str | None,
    constraint: str | None,
    nodelist: str | None,
    exclude_nodes: str | None,
    reservation: str | None,
    submit_openff_logs: bool,
    skip_build: bool,
    pixi_env: str | None,
    engine: str | None,
    force: bool,
) -> None:
    """Submit OpenMM or GROMACS simulation jobs to SLURM.

    Creates and optionally submits one self-resubmitting job per replicate.
    OpenMM submission uses the existing daisy-chain flow, while GROMACS
    submission uses the engine submission interface. Submit never builds:
    each replicate needs a build from ``polyzymd build`` first.

    \b
    Directory structure:
        - projects_dir: Where job scripts and SLURM logs are stored (long-term storage)
        - scratch_dir: Where simulation data is written (high-performance storage)
    """
    from polyzymd.config.schema import SimulationConfig
    from polyzymd.workflow.daisy_chain import submit_daisy_chain

    if dry_run and generate_only:
        raise click.UsageError("Cannot use both --dry-run and --generate-only")

    sim_config = load_config_or_exit(config)
    engine_name = _resolve_engine_name(sim_config, override=engine)
    if time_limit and engine_name == "openmm":
        from polyzymd.simulation.signals import WALLTIME_WARNING_SECONDS, slurm_time_limit_seconds

        limit_s = slurm_time_limit_seconds(time_limit)
        if limit_s is not None and limit_s <= WALLTIME_WARNING_SECONDS:
            raise click.BadParameter(
                f"{time_limit} is not longer than the {WALLTIME_WARNING_SECONDS // 60} minutes "
                "before the limit at which SLURM tells the job to stop, so every job would "
                "stop before it runs a step. Use a longer time limit.",
                param_hint="--time-limit",
            )
    try:
        sim_config.require_buildable(engine_name, inputs=False)
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    resolved_pixi_env = _resolve_submission_pixi_env(preset, engine_name, pixi_env)
    _warn_for_site_pixi_override(preset, engine_name, resolved_pixi_env, pixi_env)
    _warn_for_submission_pixi_env(
        f"submit --engine {engine_name}", engine_name, resolved_pixi_env, pixi_env
    )
    from polyzymd.workflow.submit_settings import SubmitSettings, write_submit_settings

    try:
        settings = SubmitSettings.from_options(
            preset,
            pixi_env=resolved_pixi_env,
            time_limit=time_limit,
            memory=memory,
            account=account,
            partition=partition,
            qos=qos,
            gpu_type=gpu_type,
            constraint=constraint,
            nodelist=nodelist,
            exclude=exclude_nodes,
            reservation=reservation,
            email=email or None,
        )
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc

    _echo_branding()
    colored_echo(f"Loading configuration from: {config}", phase="workflow")
    colored_echo(f"Submitting jobs with preset: {preset}", phase="workflow")
    colored_echo(f"Pixi environment: {resolved_pixi_env}", phase="workflow")
    colored_echo(f"Replicates: {replicates}", phase="workflow")
    if scratch_dir:
        colored_echo(f"Scratch directory: {scratch_dir}", phase="workflow")
    if projects_dir:
        colored_echo(f"Projects directory: {projects_dir}", phase="workflow")
    if account is not None:
        colored_echo(f"Account: {account or '(none)'}", phase="workflow")
    if partition:
        colored_echo(f"Partition override: {partition}", phase="workflow")
    if qos is not None:
        colored_echo(f"QoS override: {qos or '(none)'}", phase="workflow")
    if memory is not None:
        colored_echo(f"Memory allocation: {memory or '(none)'}", phase="workflow")
    if gpu_type:
        colored_echo(f"GPU type override: {gpu_type}", phase="workflow")
    if constraint:
        colored_echo(f"Constraint: {constraint}", phase="workflow")
    if exclude_nodes is not None:
        colored_echo(
            f"Excluded nodes override: {exclude_nodes or '(none)'}",
            phase="workflow",
        )
    if reservation is not None:
        colored_echo(f"Reservation: {reservation or '(none)'}", phase="workflow")
    _ = skip_build

    if dry_run:
        replicate_list = _resolve_replicates_option(replicates)
        if scratch_dir:
            sim_config.output.scratch_directory = Path(scratch_dir)
        if projects_dir:
            sim_config.output.projects_directory = Path(projects_dir)

        if engine_name == "gromacs" and submit_openff_logs:
            colored_echo(
                "Warning: --openff-logs has no effect with --engine gromacs",
                phase="workflow",
                level=logging.WARNING,
            )

        colored_echo("=" * 60, phase="workflow")
        colored_echo("DRY RUN — Submission Preview", phase="workflow")
        colored_echo("=" * 60, phase="workflow")
        colored_echo(phase="workflow")
        colored_echo(f"  Simulation:  {sim_config.name}", phase="workflow")
        colored_echo(f"  Engine:      {engine_name}", phase="workflow")
        colored_echo(f"  Preset:      {preset}", phase="workflow")
        colored_echo(f"  Pixi env:    {_shown_pixi_env(resolved_pixi_env)}", phase="workflow")
        colored_echo(f"  Replicates:  {replicate_list}", phase="workflow")
        colored_echo(phase="workflow")
        from polyzymd.cli.status_report import _stop_file_present

        # A replicate that polyzymd cancel stopped: a job would exit at its
        # first STOP check, and a real submit refuses it.
        stopped = {
            rep
            for rep in replicate_list
            if _stop_file_present(Path(sim_config.get_working_directory(rep)))
        }
        for rep in sorted(stopped):
            colored_echo(
                f"  Rep {rep}:       STOP present: the job would exit at its first check; run "
                f"polyzymd cancel -c {config} -r {rep} --resume first",
                phase="workflow",
            )

        if engine_name == "gromacs":
            _print_gromacs_dry_run_details(
                sim_config=sim_config,
                preset=preset,
                replicate_list=replicate_list,
                base_slurm=settings.slurm_config(),
                partition=partition,
            )
        else:
            script_dir = (
                Path(output_dir) if output_dir else sim_config.output.get_job_scripts_directory()
            )
            colored_echo(f"  Script dir:  {_shown(script_dir)}", phase="workflow")
            from polyzymd.workflow.daisy_chain import replicate_chain_state

            for rep in replicate_list:
                if rep in stopped:
                    continue
                try:
                    _, text = replicate_chain_state(sim_config, rep)
                except Exception as exc:  # noqa: BLE001 - a preview line, never fatal
                    text = f"state unknown ({exc})"
                colored_echo(f"  Rep {rep}:       {' '.join(text.split())}", phase="workflow")
            slurm = settings.slurm_config()
            colored_echo(f"  SLURM:       {_slurm_summary(slurm)}", phase="workflow")
            _warn_job_hardware(sim_config, engine_name, preset, partition, slurm.gpus)

        colored_echo(phase="workflow")
        colored_echo("Dry run complete. No files were written.", phase="workflow")
        colored_echo("=" * 60, phase="workflow")
        return

    if scratch_dir:
        sim_config.output.scratch_directory = Path(scratch_dir)
    if projects_dir:
        sim_config.output.projects_directory = Path(projects_dir)

    run_dirs = {
        rep: Path(sim_config.get_working_directory(rep))
        for rep in _resolve_replicates_option(replicates)
    }
    if not generate_only:
        _refuse_if_stopped(run_dirs, config, "submit")
    else:
        from polyzymd.cli.status_report import _stop_file_present

        for rep, run_dir in run_dirs.items():
            if _stop_file_present(run_dir):
                colored_echo(
                    f"Warning: replicate {rep} has the STOP file of polyzymd cancel; its script "
                    f"would exit at its first check. Run polyzymd cancel -c {config} -r {rep} "
                    "--resume before you submit it.",
                    phase="workflow",
                    level=logging.WARNING,
                )

    if engine_name == "gromacs":
        from polyzymd.engines import create_engine
        from polyzymd.engines.base import EngineSubmitRequest
        from polyzymd.workflow.daisy_chain import check_existing_slurm_jobs, create_job_name

        if submit_openff_logs:
            colored_echo(
                "Warning: --openff-logs has no effect with --engine gromacs",
                phase="workflow",
                level=logging.WARNING,
            )

        engine_impl = create_engine(sim_config, override="gromacs", defer_binary=True)
        replicate_list = _resolve_replicates_option(replicates)
        config_path_abs = Path(config).resolve()

        colored_echo("Using GROMACS submission backend", phase="workflow")

        requests = []
        for rep in replicate_list:
            slurm_config = settings.slurm_config()

            working_dir = sim_config.get_working_directory(rep) / "gromacs"
            job_name = create_job_name(sim_config, rep)

            if not force:
                existing = check_existing_slurm_jobs(
                    sim_config.get_working_directory(rep), job_name
                )
                if existing:
                    ids = ", ".join(existing)
                    colored_echo(
                        f"Replicate {rep} already has RUNNING/PENDING SLURM "
                        f"job(s): {ids}. Use --force to submit anyway.",
                        err=True,
                        phase="workflow",
                        level=logging.ERROR,
                    )
                    continue

            requests.append(
                EngineSubmitRequest(
                    replicate=rep,
                    config_path=config_path_abs,
                    working_dir=working_dir,
                    slurm_config=slurm_config,
                    job_name=job_name,
                    extra={"pixi_env": resolved_pixi_env},
                )
            )

        # Check every build before any script is written or submitted.
        try:
            for request in requests:
                engine_impl.check_build(request)
            for request in requests:
                if generate_only:
                    script_path = engine_impl.prepare_submission(request)
                    colored_echo(
                        f"  Rep {request.replicate}: script at {_shown(script_path)}",
                        phase="workflow",
                    )
                else:
                    result = engine_impl.submit(request)
                    colored_echo(f"  Rep {request.replicate}: {result['stdout']}", phase="workflow")
                write_submit_settings(request.working_dir.parent, settings)
        except (FileNotFoundError, ValueError, RuntimeError) as e:
            colored_echo(f"Submission failed: {e}", err=True, level=logging.ERROR)
            sys.exit(1)

        if not generate_only:
            colored_echo("\nGROMACS job submission complete!", phase="workflow")
            colored_echo("Monitor with: squeue -u $USER", phase="workflow")
        return

    if generate_only:
        colored_echo(
            "GENERATE-ONLY MODE - scripts will be created but not submitted", phase="workflow"
        )

    try:
        submit_daisy_chain(
            config_path=config,
            slurm_preset=preset,
            replicates=replicates,
            email=email,
            dry_run=dry_run,
            generate_only=generate_only,
            force=force,
            pixi_env=resolved_pixi_env,
            output_dir=output_dir,
            scratch_dir=scratch_dir,
            projects_dir=projects_dir,
            time_limit=time_limit,
            memory=memory,
            account=account,
            partition=partition,
            qos=qos,
            gpu_type=gpu_type,
            constraint=constraint,
            nodelist=nodelist,
            exclude=exclude_nodes,
            reservation=reservation,
            openff_logs=submit_openff_logs,
        )

        if not generate_only:
            colored_echo("\nJob submission complete!", phase="workflow")
            colored_echo("Monitor with: squeue -u $USER", phase="workflow")

    except (FileNotFoundError, ValueError, RuntimeError, OSError) as e:
        colored_echo(f"Submission failed: {e}", err=True, level=logging.ERROR)
        if LOGGER.level == logging.DEBUG:
            import traceback

            traceback.print_exc()
        sys.exit(1)


# =============================================================================
# Run-segment Command — unified entry point for self-resubmitting jobs
# =============================================================================


@cli.command("run-segment", hidden=True)
@click.option(
    "-c",
    "--config",
    required=True,
    type=click.Path(exists=True),
    help="Path to YAML configuration file",
)
@click.option(
    "-r",
    "--replicate",
    default=1,
    type=int,
    help="Replicate number (default: 1)",
)
@click.option(
    "--scratch-dir",
    default=None,
    type=click.Path(),
    help="Override scratch directory for simulation output",
)
@click.option(
    "--skip-build",
    is_flag=True,
    help="Skip system building (use existing) for initial segment",
)
@click.option(
    "--allow-report-interval-change",
    is_flag=True,
    help=(
        "Continue even if the configuration now gives a different number of "
        "steps between trajectory frames than earlier segments used"
    ),
)
def run_segment(
    config: str,
    replicate: int,
    scratch_dir: str | None,
    skip_build: bool,
    allow_report_interval_change: bool,
) -> None:
    """Run the next simulation segment (self-resubmitting job entry point).

    This is the unified command called by every SLURM job in the
    self-resubmitting architecture. It determines what work remains
    by loading progress state, then either:

    \b
    - Builds, equilibrates, and runs the first production segment (segment 0)
    - Continues from the last completed segment
    - Exits cleanly if the simulation is already complete

    Exit codes:
        0  - Segment completed (check progress to decide resubmission)
        1  - Error
        99 - Graceful interruption (wall-time signal, should resubmit)
    """
    # Install before config loading, filesystem scans, building, or OpenMM setup.
    # This closes the startup window in which Blanca preemption used to kill a
    # job without giving the batch wrapper a graceful Python exit.
    from polyzymd.simulation.signals import install_handlers, raise_if_interrupted

    install_handlers()
    raise_if_interrupted()

    from polyzymd.config.schema import SimulationConfig

    colored_echo(f"Loading configuration from: {config}", phase="simulation")

    sim_config = load_config_or_exit(config)
    engine_name = str(getattr(sim_config, "engine", "openmm") or "openmm").lower()
    if engine_name == "gromacs":
        warn_if_wrong_pixi_env(
            "run-segment",
            "build",
            detail="This run segment appears to use GROMACS orchestration.",
        )
    else:
        warn_if_wrong_pixi_env(
            "run-segment",
            SIM_PIXI_ENVS,
            detail="OpenMM segment execution uses the split CUDA simulation environments.",
        )

    # Determine working directory
    if scratch_dir:
        working_dir = Path(scratch_dir)
    else:
        working_dir = sim_config.get_working_directory(replicate)

    working_dir.mkdir(parents=True, exist_ok=True)
    raise_if_interrupted()

    # `status` and `recover` probe the lock for a moment; retry briefly so a
    # probe is not mistaken for a concurrent run.
    import time

    from polyzymd.simulation.artifact_integrity import ArtifactIntegrityError, replicate_lock
    from polyzymd.simulation.signals import EXIT_CODE_CONCURRENT

    for attempt in range(10):
        run_lock = replicate_lock(working_dir)
        try:
            run_lock.__enter__()
            break
        except ArtifactIntegrityError as exc:
            if attempt == 9:
                colored_echo(str(exc), phase="simulation", level=logging.WARNING)
                sys.exit(EXIT_CODE_CONCURRENT)
            time.sleep(1)

    # The lock must be released on every exit path, including sys.exit() and
    # unhandled exceptions: a leaked lock makes every later job in the chain
    # exit with EXIT_CODE_CONCURRENT and silently stops the run.
    try:
        _run_segment_locked(
            config=config,
            sim_config=sim_config,
            working_dir=working_dir,
            replicate=replicate,
            skip_build=skip_build,
            allow_report_interval_change=allow_report_interval_change,
        )
    finally:
        run_lock.__exit__(None, None, None)


def _run_segment_locked(
    config: str,
    sim_config: "SimulationConfig",
    working_dir: Path,
    replicate: int,
    skip_build: bool,
    allow_report_interval_change: bool = False,
) -> None:
    """Run the next production segment while the replicate lock is held.

    Split out of :func:`run_segment` so the lock is acquired and released by
    exactly one ``try``/``finally`` around this call.

    Parameters
    ----------
    config : str
        Path to the YAML configuration file (recorded in ``progress.json``).
    sim_config : SimulationConfig
        Validated configuration.
    working_dir : Path
        Replicate working directory.
    replicate : int
        Replicate number (1-based).
    skip_build : bool
        Whether to reuse a pre-built system for the initial segment.
    allow_report_interval_change : bool, optional
        Run the segment even if its frame interval differs from the interval
        earlier segments used.
    """
    from polyzymd.simulation.progress import (
        ReportIntervalChangeError,
        SegmentStatus,
        SimulationProgress,
        SimulationStatus,
        _derive_overall_status,
        check_report_interval_unchanged,
        get_next_segment_info,
        load_or_scan_progress,
        save_progress,
    )
    from polyzymd.simulation.signals import raise_if_interrupted

    # Never scan, clean up or continue a replicate the user ran themselves.
    _refuse_own_protocol(working_dir, "run")
    sim_config.require_engine_barostats("openmm")

    # Calculate total steps and samples from config
    prod = sim_config.simulation_phases.production
    timestep_fs = prod.time_step
    total_steps = int(prod.duration * 1e6 / timestep_fs)
    total_samples = prod.samples

    colored_echo(f"Working directory: {_shown(working_dir)}", phase="simulation")
    colored_echo(f"Total production: {prod.duration} ns = {total_steps} steps", phase="simulation")

    # Load or create progress
    progress = load_or_scan_progress(
        working_dir=working_dir,
        config_path=str(Path(config).resolve()),
        total_steps=total_steps,
        total_samples=total_samples,
        timestep_fs=timestep_fs,
        replicate=replicate,
    )
    save_progress(working_dir, progress)

    # Check if simulation is already complete
    if progress.is_complete:
        colored_echo("Simulation already complete — nothing to do.", phase="simulation")
        sys.exit(0)

    # ---- Handle FAILED segments before determining next work ----
    # A FAILED segment (no state.xml, no INTERRUPTED, no checkpoint) means
    # no recoverable state exists.  Clean up the directory and remove the
    # record so the segment can be retried from the appropriate starting
    # point (initial build if segment 0, or continuation from the last good
    # segment otherwise).
    import shutil

    failed_segments = [s for s in progress.segments if s.status == SegmentStatus.FAILED]
    for failed in failed_segments:
        failed_dir = working_dir / f"production_{failed.index}"
        if failed_dir.exists():
            colored_echo(
                f"Cleaning up failed segment {failed.index} (no recoverable state) — will retry",
                phase="simulation",
                level=logging.WARNING,
            )
            shutil.rmtree(failed_dir)
        progress.segments = [s for s in progress.segments if s.index != failed.index]
    if failed_segments:
        progress.status = _derive_overall_status(
            progress.segments, is_complete=progress.is_complete
        )
        save_progress(working_dir, progress)

    # ---- Segments recorded as RUNNING ----
    # This process holds the replicate lock, and every run holds it for as
    # long as its process lives, so no other process is running a segment
    # here: a RUNNING record was left by a job that was hard-killed.
    for seg in progress.segments:
        if seg.status == SegmentStatus.RUNNING:
            colored_echo(
                f"Segment {seg.index} is recorded as running but no process holds the "
                f"replicate lock — it was hard-killed; treating it as interrupted.",
                phase="simulation",
                level=logging.WARNING,
            )
            seg.status = SegmentStatus.INTERRUPTED

    # ---- Handle hard-killed segments (no INTERRUPTED marker) ----
    # When SLURM preempts a job with SIGKILL (no grace period) the
    # graceful shutdown handler never runs: no ``INTERRUPTED`` marker,
    # no ``interrupted_state.xml``.  The filesystem scanner classifies
    # these segments as INTERRUPTED via the stale-checkpoint heuristic,
    # but the only recovery file is ``restart_state.xml`` which may be
    # at an arbitrarily early position within the segment's run.
    #
    # Advancing to a new segment index in this situation causes massive
    # data loss: the new segment loads from ``restart_state.xml`` (an
    # early wall-time checkpoint) and re-simulates work that the killed
    # segment had already completed beyond that point.  The step
    # accounting also becomes corrupted because the filesystem scanner
    # estimates steps from the CSV file rather than an authoritative
    # INTERRUPTED marker.
    #
    # Fix: retire the hard-killed segment's directory and remove it from
    # progress so that ``get_next_segment_info()`` assigns the *same*
    # segment index.  The segment will be retried from the previous good
    # state (the last segment with a proper completion or graceful
    # interruption).
    #
    # Two safeguards, both added after data was lost on Blanca:
    #   * a segment that left a ``restart_state.xml`` behind IS
    #     recoverable — the continuation manager resumes from that
    #     portable state — so the guard does not apply at all;
    #   * the directory is renamed, never deleted.  Everything under
    #     ``production_N`` (the DCD frames, the state-data CSV, the
    #     checkpoint) is GPU-hours that cannot be recreated, and a
    #     heuristic ("stale checkpoint, no marker") is not a good enough
    #     reason to call ``shutil.rmtree`` on it.
    if progress.segments:
        last_seg = max(progress.segments, key=lambda s: s.index)
        if last_seg.status == SegmentStatus.INTERRUPTED:
            last_seg_dir = working_dir / f"production_{last_seg.index}"
            interrupted_marker = last_seg_dir / "INTERRUPTED"
            restart_state = last_seg_dir / "restart_state.xml"
            if last_seg_dir.exists() and not interrupted_marker.exists():
                from polyzymd.simulation.continuation import xml_looks_complete

                # A restart_state.xml only proves recoverability if it was
                # fully written.  A power loss mid-write leaves a 0-byte or
                # truncated file; treating that as recoverable sends the
                # restart down the binary-checkpoint path, which may itself
                # be damaged (observed 2026-09-13: segfault on reload).
                if restart_state.exists() and xml_looks_complete(restart_state, "State"):
                    colored_echo(
                        f"Segment {last_seg.index} has no INTERRUPTED marker but "
                        f"left {restart_state.name} — it is recoverable, keeping "
                        f"the directory and continuing from that state.",
                        phase="simulation",
                        level=logging.WARNING,
                    )
                else:
                    reason = (
                        f"{restart_state.name} is empty or truncated"
                        if restart_state.exists()
                        else "no restart_state.xml"
                    )
                    retired = _retire_hardkilled_segment(last_seg_dir)
                    colored_echo(
                        f"Segment {last_seg.index} was hard-killed (no INTERRUPTED "
                        f"marker, {reason} — only a stale checkpoint). "
                        f"Moved to {retired.name} and retrying from the previous "
                        f"good state; delete it once you no longer need the data.",
                        phase="simulation",
                        level=logging.WARNING,
                    )
                    progress.segments = [s for s in progress.segments if s.index != last_seg.index]
                    progress.status = _derive_overall_status(
                        progress.segments, is_complete=progress.is_complete
                    )
                    save_progress(working_dir, progress)

    # Determine what to run next
    seg_info = get_next_segment_info(progress, total_steps, total_samples)
    if seg_info is None:
        colored_echo("No remaining work — simulation complete.", phase="simulation")
        sys.exit(0)

    seg_idx = seg_info["segment_index"]
    steps_to_run = seg_info["steps_to_run"]
    samples_to_write = seg_info["samples_to_write"]
    report_interval = seg_info["report_interval"]
    duration_ns = (steps_to_run * timestep_fs) / 1e6

    colored_echo(
        f"Next segment: {seg_idx} "
        f"({duration_ns:.3f} ns, {steps_to_run} steps, {samples_to_write} frames)",
        phase="simulation",
    )

    # Every segment of a chain must write frames at the same interval, or
    # the segments cannot be joined into one evenly spaced trajectory.
    try:
        check_report_interval_unchanged(
            progress,
            working_dir,
            seg_idx,
            report_interval,
            allow_change=allow_report_interval_change,
        )
    except ReportIntervalChangeError as exc:
        colored_echo(str(exc), err=True, level=logging.ERROR)
        sys.exit(1)

    try:
        raise_if_interrupted()
        if seg_idx == 0 and not progress.segments:
            # ---- FIRST RUN: build, equilibrate, run segment 0 ----
            _run_initial_segment(
                sim_config=sim_config,
                working_dir=working_dir,
                replicate=replicate,
                skip_build=skip_build,
                duration_ns=duration_ns,
                num_samples=samples_to_write,
                timestep_fs=timestep_fs,
                report_interval=report_interval,
                checkpoint_interval_s=prod.checkpoint_interval,
            )
        else:
            # ---- CONTINUATION: load previous state, run next segment ----
            _run_continuation_segment(
                sim_config=sim_config,
                working_dir=working_dir,
                segment_index=seg_idx,
                replicate=replicate,
                duration_ns=duration_ns,
                num_samples=samples_to_write,
                timestep_fs=timestep_fs,
                report_interval=report_interval,
                checkpoint_interval_s=prod.checkpoint_interval,
            )

        colored_echo(f"Segment {seg_idx} completed successfully.", phase="simulation")

    except Exception as e:
        # Check if this is a GracefulExit (signal-based interruption)
        from polyzymd.simulation.signals import EXIT_CODE_INTERRUPTED, GracefulExit

        if isinstance(e, GracefulExit):
            colored_echo(
                f"Segment {seg_idx} interrupted (graceful shutdown): {e}",
                phase="simulation",
                level=logging.WARNING,
            )
            sys.exit(EXIT_CODE_INTERRUPTED)

        colored_echo(f"Segment {seg_idx} failed: {e}", err=True, level=logging.ERROR)
        if LOGGER.level == logging.DEBUG:
            import traceback

            traceback.print_exc()
        sys.exit(1)


def _retire_hardkilled_segment(segment_dir: Path) -> Path:
    """Rename a hard-killed segment directory out of the way.

    The scanner only recognizes ``production_N``, so the renamed directory
    no longer participates in progress reconciliation while its trajectory
    data stays on disk for inspection or salvage.

    Parameters
    ----------
    segment_dir : Path
        The ``production_N`` directory to retire.

    Returns
    -------
    Path
        The new path, ``production_N.hardkilled-<ISO timestamp>``.
    """
    from datetime import datetime, timezone

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    target = segment_dir.with_name(f"{segment_dir.name}.hardkilled-{stamp}")
    suffix = 1
    while target.exists():
        target = segment_dir.with_name(f"{segment_dir.name}.hardkilled-{stamp}-{suffix}")
        suffix += 1
    segment_dir.rename(target)
    return target


def _run_initial_segment(
    sim_config: "SimulationConfig",
    working_dir: Path,
    replicate: int,
    skip_build: bool,
    duration_ns: float,
    num_samples: int,
    timestep_fs: float,
    report_interval: int,
    checkpoint_interval_s: float,
) -> None:
    """Build system, equilibrate, and run the first production segment.

    Parameters
    ----------
    sim_config : SimulationConfig
        Validated simulation configuration.
    working_dir : Path
        Working directory for output.
    replicate : int
        Replicate number.
    skip_build : bool
        If True, load pre-built system from disk.
    duration_ns : float
        Production segment duration in nanoseconds.
    num_samples : int
        Number of trajectory frames to save.
    timestep_fs : float
        Integration timestep in femtoseconds.
    report_interval : int
        Explicit reporter interval in steps.
    checkpoint_interval_s : float
        Wall-time interval in seconds between restart checkpoints.
    """
    from polyzymd.simulation.runner import SimulationRunner, production_dynamics

    if report_interval <= 0:
        raise ValueError("report_interval must be a positive integer")
    if checkpoint_interval_s <= 0:
        raise ValueError("checkpoint_interval_s must be positive")

    temperature = sim_config.thermodynamics.temperature
    pressure = sim_config.thermodynamics.pressure

    if not skip_build:
        from polyzymd.builders.system_builder import SystemBuilder

        colored_echo(f"Building system for replicate {replicate}...", phase="build")
        builder = SystemBuilder.from_config(sim_config)
        builder.build_from_config(
            config=sim_config,
            working_dir=working_dir,
            polymer_seed=replicate,
            publish_topology=False,
        )

        colored_echo("Extracting OpenMM components...", phase="build")
        omm_topology, omm_system, omm_positions = builder.get_openmm_components()

        # Apply restraints if configured
        if sim_config.restraints:
            from polyzymd.core.restraints import RestraintFactory, apply_restraints

            colored_echo(f"Applying {len(sim_config.restraints)} restraint(s)...", phase="build")
            restraint_defs = []
            for r in sim_config.restraints:
                if not r.enabled:
                    continue
                restraint_def = RestraintFactory.from_config(r.model_dump())
                restraint_defs.append(restraint_def)
            if restraint_defs:
                components = {c.name: c.atom_indices() for c in builder.components()}
                apply_restraints(restraint_defs, omm_topology, omm_system, components)
                colored_echo(f"Applied {len(restraint_defs)} restraint(s)", phase="build")

        from polyzymd.core.components import atom_segids
        from polyzymd.simulation.artifact_integrity import publish_build_bundle

        publish_build_bundle(
            working_dir,
            omm_topology,
            omm_system,
            omm_positions,
            sim_config,
            provenance=builder.build_provenance,
            segids=atom_segids(builder.components(), omm_system.getNumParticles()),
            components=builder.components(),
        )
    else:
        from openmm import XmlSerializer
        from openmm.app import PDBFile

        colored_echo("Loading pre-built system...", phase="simulation")
        pdb_path = working_dir / "solvated_system.pdb"
        system_path = working_dir / "system.xml"
        if not pdb_path.exists() or not system_path.exists():
            raise FileNotFoundError(
                f"Pre-built system not found in {working_dir}. "
                "Run 'polyzymd build' first or remove --skip-build."
            )
        from polyzymd.simulation.artifact_integrity import (
            validate_build_bundle,
            validate_openmm_identity,
        )

        validate_build_bundle(working_dir, sim_config)
        pdb = PDBFile(str(pdb_path))
        omm_topology = pdb.topology
        omm_positions = pdb.positions
        with open(system_path, "r") as f:
            omm_system = XmlSerializer.deserialize(f.read())
        validate_openmm_identity(
            omm_topology,
            omm_system,
            topology_path=pdb_path,
            system_path=system_path,
        )

    # Create runner
    runner = SimulationRunner(
        topology=omm_topology,
        system=omm_system,
        positions=omm_positions,
        working_dir=working_dir,
        platform=sim_config.openmm.platform,
        precision=sim_config.openmm.precision,
        device_index=sim_config.openmm.device_index,
        replicate=replicate,
    )

    # ------------------------------------------------------------------
    # Fast-path: skip minimize + equilibration when recovering a job that
    # already completed equilibration but was interrupted before starting
    # production.  Without this, the runner would re-run all equilibration
    # stages (or worse, rebuild the system with a different atom count).
    # ------------------------------------------------------------------
    if skip_build:
        from polyzymd.simulation.progress import load_progress

        progress = load_progress(working_dir)
        if progress is not None and progress.equilibration_complete:
            phases = sim_config.simulation_phases
            eq_stages_cfg = phases.equilibration_stages
            last_idx = len(eq_stages_cfg) - 1
            last_name = eq_stages_cfg[last_idx].name

            colored_echo(
                f"Equilibration already complete "
                f"({progress.num_eq_stages_completed} stage(s)) "
                "— skipping minimize + equilibrate, jumping to production",
                phase="simulation",
            )
            runner._load_eq_stage_state(last_idx, last_name)

            colored_echo(
                f"Running production segment 0: {duration_ns:.3f} ns, {num_samples} frames...",
                phase="simulation",
            )
            runner.run_production(
                temperature=temperature,
                duration_ns=duration_ns,
                num_samples=num_samples,
                timestep_fs=timestep_fs,
                pressure=pressure,
                segment_index=0,
                report_interval=report_interval,
                checkpoint_interval_s=checkpoint_interval_s,
                **production_dynamics(sim_config.simulation_phases.production),
            )
            return

    # Minimize
    minimization = sim_config.simulation_phases.minimization
    colored_echo(
        "Running energy minimization"
        + (" (protein and substrate frozen)..." if minimization.freeze_solute else "..."),
        phase="simulation",
    )
    runner.minimize(
        max_iterations=minimization.max_iterations,
        tolerance=minimization.tolerance,
        freeze_solute=minimization.freeze_solute,
    )

    # Equilibrate
    phases = sim_config.simulation_phases
    eq_duration = phases.total_equilibration_duration
    colored_echo(f"Running staged equilibration: {eq_duration:.3f} ns...", phase="simulation")
    eq_result = runner.run_equilibration(temperature=temperature, config=phases, pressure=pressure)

    # Save equilibration progress so a resubmitted job knows eq is done
    from polyzymd.simulation.progress import load_progress as _load_progress
    from polyzymd.simulation.progress import record_equilibration_stages

    if _load_progress(working_dir) is not None:
        count = record_equilibration_stages(working_dir, eq_result.get("stages", []))
        colored_echo(f"Saved equilibration progress ({count} stages)", phase="simulation")

    # Run first production segment
    colored_echo(
        f"Running production segment 0: {duration_ns:.3f} ns, {num_samples} frames...",
        phase="simulation",
    )
    runner.run_production(
        temperature=temperature,
        duration_ns=duration_ns,
        num_samples=num_samples,
        timestep_fs=timestep_fs,
        pressure=pressure,
        segment_index=0,
        report_interval=report_interval,
        checkpoint_interval_s=checkpoint_interval_s,
        **production_dynamics(sim_config.simulation_phases.production),
    )


def _run_continuation_segment(
    sim_config: "SimulationConfig",
    working_dir: Path,
    segment_index: int,
    duration_ns: float,
    num_samples: int,
    timestep_fs: float,
    report_interval: int,
    checkpoint_interval_s: float,
    replicate: int | None = None,
) -> None:
    """Continue from the last completed segment.

    Parameters
    ----------
    working_dir : Path
        Working directory containing simulation outputs.
    segment_index : int
        Segment index to run.
    duration_ns : float
        Duration of this segment in nanoseconds.
    num_samples : int
        Number of trajectory frames to save.
    timestep_fs : float
        Integration timestep in femtoseconds.
    report_interval : int
        Explicit reporter interval in steps.
    checkpoint_interval_s : float
        Wall-time interval in seconds between restart checkpoints.
    """
    from polyzymd.simulation.continuation import ContinuationManager
    from polyzymd.simulation.runner import production_dynamics

    if report_interval <= 0:
        raise ValueError("report_interval must be a positive integer")
    if checkpoint_interval_s <= 0:
        raise ValueError("checkpoint_interval_s must be positive")

    colored_echo(f"Loading state from segment {segment_index - 1}...", phase="simulation")
    manager = ContinuationManager(
        working_dir=working_dir,
        segment_index=segment_index,
        platform=sim_config.openmm.platform,
        precision=sim_config.openmm.precision,
        device_index=sim_config.openmm.device_index,
        replicate=replicate,
    )
    manager.load_previous_state()
    saved = manager.saved_dynamics()
    configured = production_dynamics(sim_config.simulation_phases.production)
    if (saved["ensemble"], saved["thermostat"]) != (
        configured["ensemble"],
        configured["thermostat"],
    ) or abs(saved["friction"] - configured["friction"]) > 1e-9 * configured["friction"]:
        colored_echo(
            f"warning: segment {segment_index} continues the dynamics the chain started with "
            f"({saved['ensemble']}, {saved['thermostat']}, friction {saved['friction']:g}/ps), "
            f"not the config's production ({configured['ensemble']}, "
            f"{configured['thermostat']}, friction {configured['friction']:g}/ps). Start the "
            "replicate again to run the config's dynamics.",
            phase="simulation",
            err=True,
            level=logging.WARNING,
        )

    colored_echo(
        f"Running segment {segment_index}: {duration_ns:.3f} ns, {num_samples} frames...",
        phase="simulation",
    )
    manager.run_segment(
        duration_ns=duration_ns,
        num_samples=num_samples,
        timestep_fs=timestep_fs,
        report_interval=report_interval,
        checkpoint_interval_s=checkpoint_interval_s,
    )


# =============================================================================
# Check-progress Command
# =============================================================================


@cli.command("check-progress", hidden=True)
@click.option(
    "-c",
    "--config",
    required=True,
    type=click.Path(exists=True),
    help="Path to YAML configuration file",
)
@click.option(
    "-r",
    "--replicate",
    default=1,
    type=int,
    help="Replicate number (default: 1)",
)
@click.option(
    "--scratch-dir",
    default=None,
    type=click.Path(),
    help="Override scratch directory",
)
@click.option(
    "--engine",
    default=None,
    type=click.Choice(["gromacs", "openmm"], case_sensitive=False),
    hidden=True,
)
def check_progress(
    config: str,
    replicate: int,
    scratch_dir: str | None,
    engine: str | None,
) -> None:
    """Check whether a simulation is complete.

    Loads progress state and exits with code 0 if the simulation is
    complete, or code 1 if work remains. Used by SLURM resubmission
    logic to decide whether to resubmit.

    \b
    Exit codes:
        0 - Simulation complete (do NOT resubmit)
        1 - Work remains (resubmit)
        3 - Error (do NOT resubmit)
    """
    from polyzymd.config.schema import SimulationConfig
    from polyzymd.engines import create_engine
    from polyzymd.simulation.progress import (
        PROGRESS_FILENAME,
        save_progress,
        unreadable_progress_reason,
    )
    from polyzymd.simulation.signals import EXIT_CODE_CHECK_ERROR

    sim_config = load_config_or_exit(config, exit_code=EXIT_CODE_CHECK_ERROR)

    engine_name = _resolve_engine_name(sim_config, override=engine)
    engine_inst = create_engine(sim_config, override=engine_name, defer_binary=True)

    if scratch_dir:
        working_dir = Path(scratch_dir)
    else:
        working_dir = engine_inst.get_engine_working_directory(sim_config, replicate)

    prod = sim_config.simulation_phases.production
    timestep_fs = prod.time_step
    try:
        corrupt = unreadable_progress_reason(working_dir)
        if corrupt is not None:
            raise ValueError(f"{corrupt}; fix or remove it by hand")
        # Only the runner creates progress.json; a scan of a run without one
        # (a legacy or downloaded run) is never written back.
        has_record = (working_dir / PROGRESS_FILENAME).exists()
        progress = engine_inst.load_or_scan_progress(working_dir, replicate)
        if has_record:
            save_progress(working_dir, progress)
    except (FileNotFoundError, ValueError, OSError) as e:
        colored_echo(f"Failed to load progress: {e}", err=True, level=logging.ERROR)
        sys.exit(EXIT_CODE_CHECK_ERROR)

    pct = progress.fraction_complete() * 100
    colored_echo(
        f"Progress: {progress.total_steps_completed}/{progress.total_steps_requested} steps "
        f"({pct:.1f}%), {len(progress.segments)} segment(s)",
        phase="progress",
    )

    if progress.is_complete:
        colored_echo("Status: COMPLETE", phase="progress")
        sys.exit(0)
    else:
        remaining_ns = (progress.steps_remaining * timestep_fs) / 1e6
        # A chain that finished its old length reads "completed" until it runs
        # again; the config now asks for more, so work remains.
        state = "work remains" if progress.status.value == "completed" else progress.status.value
        colored_echo(f"Status: {state} — {remaining_ns:.3f} ns remaining", phase="progress")
        sys.exit(1)


# =============================================================================
# Cancel Command
# =============================================================================

STOP_FILENAME = "STOP"


def stop_file_path(working_dir: Path) -> Path:
    """Return the STOP-file path for a replicate working directory.

    While this file exists the self-resubmitting job wrapper refuses to
    submit a successor and a queued successor exits without starting a
    segment, which is what makes a chain stoppable at all: a plain
    ``scancel`` only sends SIGTERM, and the wrapper reads the resulting
    exit code 99 as "interrupted, work remains" and resubmits.

    Parameters
    ----------
    working_dir : Path
        Replicate working (scratch) directory.

    Returns
    -------
    Path
        ``<working_dir>/STOP``.
    """
    return Path(working_dir) / STOP_FILENAME


def _refuse_if_stopped(replicate_dirs: dict[int, Path], config: str, command: str) -> None:
    """Exit when a replicate still has the STOP file of ``polyzymd cancel``.

    A job submitted while the file exists exits at once without running.
    """
    from polyzymd.cli.status_report import _stop_file_present

    stopped = [rep for rep, run_dir in replicate_dirs.items() if _stop_file_present(run_dir)]
    if not stopped:
        return
    reps = ",".join(map(str, stopped))
    colored_echo(
        f"Replicate(s) {reps} were stopped with `polyzymd cancel` (STOP file in the run "
        f"directory); a job submitted now would exit at once. Remove the STOP file with "
        f"`polyzymd cancel -c {config} -r {reps} --resume`, then run `polyzymd {command}` again.",
        err=True,
        phase="workflow",
        level=logging.ERROR,
    )
    sys.exit(1)


def write_stop_file(working_dir: Path, config_path: str, replicate: int) -> Path:
    """Write a human-readable STOP file into a replicate working directory.

    Parameters
    ----------
    working_dir : Path
        Replicate working (scratch) directory.
    config_path : str
        Configuration file the chain was submitted with.
    replicate : int
        Replicate number.

    Returns
    -------
    Path
        The STOP file that was written.
    """
    import getpass
    import socket
    from datetime import datetime, timezone

    try:
        user = getpass.getuser()
    except (OSError, KeyError):  # pragma: no cover - unusual environments
        user = "unknown"
    try:
        host = socket.gethostname()
    except OSError:  # pragma: no cover - unusual environments
        host = "unknown"

    working_dir = Path(working_dir)
    working_dir.mkdir(parents=True, exist_ok=True)
    target = stop_file_path(working_dir)
    target.write_text(
        "PolyzyMD STOP marker — this simulation chain will not resubmit itself.\n"
        f"written_by:   {user}@{host}\n"
        f"written_at:   {datetime.now(timezone.utc).isoformat()}\n"
        f"command:      polyzymd cancel\n"
        f"config:       {config_path}\n"
        f"replicate:    {replicate}\n"
        "\n"
        "The job wrapper checks for this file before submitting any successor\n"
        "and at the start of every job.  To restart the chain, remove this file\n"
        "(or run `polyzymd cancel --resume` with the same options) and submit\n"
        "again with `polyzymd submit`.\n"
    )
    return target


@cli.command()
@click.option(
    "-c",
    "--config",
    required=True,
    type=click.Path(exists=True),
    help="Path to YAML configuration file",
)
@click.option(
    "-r",
    "--replicates",
    default="1",
    help="Replicate range (e.g., '1-5', '1,3,5')",
)
@click.option(
    "--scratch-dir",
    default=None,
    type=click.Path(),
    help="Scratch directory override (must match the one used at submission)",
)
@click.option(
    "--resume",
    is_flag=True,
    help="Remove the STOP marker instead of writing it, so the chain can be resubmitted",
)
@click.option(
    "--stop-only",
    is_flag=True,
    help="Write the STOP marker but do not cancel queued or running jobs",
)
@click.option(
    "--dry-run",
    is_flag=True,
    help="Report what would be stopped without writing files or canceling jobs",
)
def cancel(
    config: str,
    replicates: str,
    scratch_dir: str | None,
    resume: bool,
    stop_only: bool,
    dry_run: bool,
) -> None:
    """Stop self-resubmitting simulation chains (and let them be restarted).

    \b
    ``scancel`` alone cannot stop a chain: it sends SIGTERM, ``run-segment``
    exits 99, and the wrapper reads that as "interrupted, work remains" and
    queues a successor within seconds.  This command writes a STOP marker
    into each replicate's working directory first — the wrapper refuses to
    submit a successor while it exists — and then cancels the queued and
    running jobs that work in that directory.

    \b
    Examples:
      polyzymd cancel -c config.yaml -r 1-3
      polyzymd cancel -c config.yaml -r 1-3 --resume
    """
    from polyzymd.config.schema import SimulationConfig
    from polyzymd.workflow.daisy_chain import (
        cancel_slurm_jobs,
        check_existing_slurm_jobs,
        create_job_name,
    )

    sim_config = load_config_or_exit(config)

    replicate_numbers = _resolve_replicates_option(replicates)
    config_path = str(Path(config).resolve())

    for replicate in replicate_numbers:
        if scratch_dir:
            working_dir = Path(scratch_dir)
        else:
            working_dir = Path(sim_config.get_working_directory(replicate))
        # The same folder, named without the ``..`` of a study's runs/ path.
        working_dir = Path(_shown(working_dir))
        marker = stop_file_path(working_dir)
        # A GROMACS job works in <replicate>/gromacs. Job scripts written
        # before they also checked the replicate folder look only there.
        gromacs_marker = (
            stop_file_path(working_dir / "gromacs") if sim_config.engine == "gromacs" else None
        )

        if resume:
            if dry_run:
                colored_echo(
                    f"[dry-run] replicate {replicate}: would remove {marker}",
                    phase="simulation",
                )
                continue
            removed = [path for path in (marker, gromacs_marker) if path and path.exists()]
            for path in removed:
                path.unlink()
            if removed:
                from polyzymd.workflow.submit_settings import read_submit_settings

                # The settings submit recorded, as status prints them.
                recorded = read_submit_settings(working_dir)
                flags = recorded.command_flags() if recorded else "--preset <preset>"
                colored_echo(
                    f"Replicate {replicate}: removed {', '.join(map(str, removed))} — "
                    f"resubmit with `polyzymd submit -c {config} -r {replicate} {flags}`"
                    + ("" if recorded else " and the overrides you first submitted with"),
                    phase="simulation",
                )
            else:
                colored_echo(
                    f"Replicate {replicate}: no STOP marker at {marker} — nothing to resume",
                    phase="simulation",
                    level=logging.WARNING,
                )
            continue

        job_ids = (
            []
            if stop_only and working_dir.exists()
            else check_existing_slurm_jobs(working_dir, create_job_name(sim_config, replicate))
        )
        if not working_dir.exists() and not job_ids:
            colored_echo(
                f"Replicate {replicate}: {working_dir} does not exist and no job is queued "
                f"for it — nothing to cancel",
                phase="simulation",
            )
            continue

        if dry_run:
            queued = ", ".join(job_ids) if job_ids else "none"
            colored_echo(
                f"[dry-run] replicate {replicate}: would write {marker} and cancel job(s) {queued}",
                phase="simulation",
            )
            continue

        # The marker is written *before* canceling, so a successor that is
        # queued while scancel runs still sees it and exits without work.
        write_stop_file(working_dir, config_path, replicate)
        colored_echo(f"Replicate {replicate}: wrote {marker}", phase="simulation")
        if gromacs_marker and gromacs_marker.parent.is_dir():
            write_stop_file(gromacs_marker.parent, config_path, replicate)
            colored_echo(f"Replicate {replicate}: wrote {gromacs_marker}", phase="simulation")

        if stop_only:
            colored_echo(
                f"Replicate {replicate}: leaving job(s) in {working_dir} running; "
                f"the chain will stop after the current segment",
                phase="simulation",
            )
            continue

        canceled = cancel_slurm_jobs(job_ids)
        if canceled:
            colored_echo(
                f"Replicate {replicate}: canceled job(s) {', '.join(canceled)}",
                phase="simulation",
            )
        elif job_ids:
            colored_echo(
                f"Replicate {replicate}: could not cancel job(s) {', '.join(job_ids)} — "
                f"cancel them manually; the STOP marker already prevents resubmission",
                phase="simulation",
                level=logging.WARNING,
            )
        else:
            colored_echo(
                f"Replicate {replicate}: no queued or running job in {working_dir}",
                phase="simulation",
            )

    if not resume and not dry_run:
        colored_echo(
            "Chains stopped. Restart them with `polyzymd cancel --resume` "
            "followed by `polyzymd submit`.",
            phase="simulation",
        )


# =============================================================================
# Status Command
# =============================================================================


@cli.command()
@click.option(
    "-c",
    "--config",
    "configs",
    multiple=True,
    type=click.Path(exists=True),
    help="Path to a YAML configuration file (repeatable)",
)
@click.option(
    "--all",
    "all_roots",
    multiple=True,
    type=click.Path(exists=True),
    help="Directory to search (3 levels deep) for config.yaml files (repeatable)",
)
@click.option(
    "--study",
    "studies",
    multiple=True,
    type=click.Path(exists=True),
    help="study.yaml, or the folder holding it: the replicates of its conditions, found where "
    "study check finds them (repeatable)",
)
@click.option(
    "--project",
    "projects",
    multiple=True,
    type=click.Path(exists=True),
    help="project.yaml, or the folder holding it: the replicates of every condition of its "
    "studies (repeatable)",
)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["table", "agent", "json"]),
    default="table",
    show_default=True,
    help="table: progress bars (one config). agent: one compact line per replicate with "
    "SLURM state, throughput, ETA and the last error of dead chains. json: same data.",
)
@click.option(
    "--no-slurm",
    is_flag=True,
    help="Skip the squeue query (verdicts then rely on progress.json only)",
)
@click.option(
    "--preset",
    "preset_hint",
    default=None,
    help=(
        "Preset name for the resubmit commands (agent format) of replicates whose "
        "polyzymd submit recorded no settings; the others reuse their recorded settings"
    ),
)
@click.option(
    "--unfinished",
    is_flag=True,
    help="agent/json: omit completed replicates; fully completed systems collapse to one line",
)
def status(
    configs: tuple[str, ...],
    all_roots: tuple[str, ...],
    studies: tuple[str, ...],
    projects: tuple[str, ...],
    output_format: str,
    no_slurm: bool,
    preset_hint: str | None,
    unfinished: bool,
) -> None:
    """Show progress and job state for all replicates.

    The default ``table`` format prints a colored progress bar per replicate
    for a single config. The ``agent`` format is built for scripted or LLM
    consumers: it accepts many configs, makes one ``squeue`` call, and prints
    one line per replicate with a fixed verdict vocabulary (COMPLETED,
    RUNNING, QUEUED, DEAD, STOPPED, NOT_STARTED, NOT_FOUND, CORRUPT), the live SLURM job,
    throughput in ns/day, an ETA, and for DEAD chains the last FATAL line of
    the newest SLURM log plus a ready-to-run ``polyzymd submit`` command.

    ``--study`` and ``--project`` cover the conditions their study.yaml files
    list, with the run folders data.local.yaml gives, as study check does.

    \b
    Examples:
        polyzymd status -c config.yaml
        polyzymd status --format agent -c a/config.yaml -c b/config.yaml
        polyzymd status --format agent --study Paper_1/lipa363
        polyzymd status --format agent --project Paper_1 --unfinished
        polyzymd status --format agent --all /projects/me/sims --preset blanca-shirts
    """
    config_paths = list(configs)
    if all_roots:
        from polyzymd.cli.status_report import discover_config_files

        config_paths.extend(str(p) for p in discover_config_files(all_roots))
    data_dirs = _study_condition_configs(studies, projects)
    config_paths.extend(data_dirs)
    # de-duplicate, preserving order
    seen: set[str] = set()
    config_paths = [p for p in config_paths if not (p in seen or seen.add(p))]
    if not config_paths:
        raise click.UsageError(
            "Provide at least one -c/--config, --all directory, --study or --project."
        )

    if output_format != "table":
        _status_report(
            config_paths,
            output_format,
            no_slurm=no_slurm,
            preset_hint=preset_hint,
            unfinished=unfinished,
            data_dirs=data_dirs,
        )
        return
    if len(config_paths) > 1:
        raise click.UsageError(
            "--format table shows one config at a time; use --format agent or json for several."
        )
    _status_table(config_paths[0], data_dirs.get(config_paths[0]))


def _study_condition_configs(
    studies: tuple[str, ...], projects: tuple[str, ...]
) -> dict[str, Path | None]:
    """Return a map from each condition's config path to its optional data directory.

    Each value is the override folder from ``data.local.yaml``, or ``None`` when
    the config's ``scratch_directory`` holds its runs. Exits 2 with the error
    and fix hint if a study or project file cannot be read.
    """
    if not (studies or projects):
        return {}
    from polyzymd.analyses.exceptions import ProtocolError
    from polyzymd.analyses.project_file import load_project_file
    from polyzymd.analyses.study_file import load_study_file

    found: dict[str, Path | None] = {}
    try:
        folders = [Path(study) for study in studies]
        for project in projects:
            folders.extend(load_project_file(project).studies.values())
        for folder in folders:
            study = load_study_file(folder)
            for label, config in study.conditions.items():
                found[str(config)] = study.data.get(label)
    except ProtocolError as exc:
        click.echo(f"error: {' '.join(str(exc).split())}", err=True)
        if exc.hint:
            click.echo(f"fix: {' '.join(exc.hint.split())}", err=True)
        sys.exit(2)
    return found


def _status_report(
    config_paths: list[str],
    output_format: str,
    *,
    no_slurm: bool,
    preset_hint: str | None,
    unfinished: bool = False,
    data_dirs: dict[str, Path | None] | None = None,
) -> None:
    """Multi-config, SLURM-aware status (``--format agent|json``).

    ``data_dirs`` maps a config to the folder holding its runs, when a
    study's data.local.yaml moves them from the config's scratch directory.
    """
    from datetime import datetime, timezone

    from polyzymd.cli.status_report import (
        SystemReport,
        assign_actions,
        build_system_report,
        fill_end_states,
        query_user_jobs,
        render_agent,
        render_json,
    )
    from polyzymd.config.schema import SimulationConfig
    from polyzymd.engines import create_engine

    warn_if_wrong_pixi_env("status", "build", accepted=KNOWN_SPLIT_PIXI_ENVS)
    logging.getLogger("polyzymd.simulation.progress").setLevel(logging.ERROR)

    now = datetime.now(timezone.utc)
    jobs = None if no_slurm else query_user_jobs()
    slurm_available = jobs is not None

    reports: list[SystemReport] = []
    for config_path in config_paths:
        try:
            sim_config = SimulationConfig.from_yaml(config_path)
        except CONFIG_LOAD_ERRORS as e:
            first = config_load_lines(e, config_path)[0][1]
            reports.append(
                SystemReport(
                    name=Path(config_path).parent.name,
                    config_path=config_path,
                    scratch_directory="",
                    replicates=[],
                    error="failed to load config: " + first[:200],
                )
            )
            continue
        if (data_dirs or {}).get(config_path) is not None:
            from polyzymd.analyses.study import with_data_dir

            sim_config = with_data_dir(sim_config, data_dirs[config_path])
        engine_name = _resolve_engine_name(sim_config, override=None)
        engine_inst = create_engine(sim_config, override=engine_name, defer_binary=True)
        reports.append(
            build_system_report(
                sim_config,
                config_path,
                engine_inst=engine_inst,
                jobs=jobs,
                now=now,
            )
        )

    if slurm_available:
        fill_end_states(reports)
    assign_actions(reports)

    if output_format == "json":
        click.echo(
            render_json(reports, now=now, slurm_available=slurm_available, unfinished=unfinished),
            nl=False,
        )
    else:
        click.echo(
            render_agent(
                reports,
                now=now,
                slurm_available=slurm_available,
                preset_hint=preset_hint,
                slurm_queried=not no_slurm,
                unfinished=unfinished,
            ),
            nl=False,
        )


def _status_table(config: str, data_dir: Path | None = None) -> None:
    """Single-config progress-bar view (``--format table``, the default).

    ``data_dir``, from a study's data.local.yaml, is where the runs are.
    """
    from polyzymd.cli.colors import render_progress_bar
    from polyzymd.cli.status_report import _run_started, _stop_file_present, _stopped_gracefully
    from polyzymd.config.schema import SimulationConfig
    from polyzymd.engines import create_engine
    from polyzymd.simulation.progress import SimulationStatus, unreadable_progress_reason

    warn_if_wrong_pixi_env("status", "build", accepted=KNOWN_SPLIT_PIXI_ENVS)

    logging.getLogger("polyzymd.simulation.progress").setLevel(logging.ERROR)

    sim_config = load_config_or_exit(config)
    if data_dir is not None:
        from polyzymd.analyses.study import with_data_dir

        sim_config = with_data_dir(sim_config, data_dir)

    engine_name = _resolve_engine_name(sim_config, override=None)
    engine_inst = create_engine(sim_config, override=engine_name, defer_binary=True)

    # Total production metadata from config
    prod = sim_config.simulation_phases.production
    total_ns = prod.duration

    # Build a human-readable system name from the directory template
    # (format with replicate=1, then strip the trailing "_run1")
    dir_name = sim_config._format_run_directory_name(1)
    system_name = dir_name.rsplit("_run", 1)[0] if "_run" in dir_name else dir_name
    # Conditions copied from one config share that name; the config tells them apart.
    condition = getattr(sim_config, "name", None)
    if isinstance(condition, str) and condition and condition != system_name:
        system_name = f"{system_name} [{condition}]"
    system_name = f"{system_name}  ({config})"

    # Discover replicate directories (scratch-based, works for both engines)
    replicates = sim_config.discover_replicate_dirs()

    rep_map: dict[int, Path | None] = dict(replicates)

    # If no replicates found on disk, show a message
    if not replicates:
        click.echo(click.style(f"  polyzymd status — {system_name}", bold=True))
        click.echo(f"  {'─' * 50}")
        click.echo()
        click.echo("  No replicate directories found.")
        click.echo(
            f"  Expected pattern: {sim_config._format_run_directory_name(1).rsplit('1', 1)[0]}*"
        )
        click.echo(f"  In: {sim_config.output.effective_scratch_directory}")
        sys.exit(0)

    # Header
    click.echo()
    click.echo(click.style(f"  polyzymd status — {system_name}", bold=True))
    click.echo(f"  {'─' * 50}")
    click.echo()

    # Determine the widest replicate label for alignment
    max_rep = max(rep_map)
    label_width = len(f"run{max_rep}")

    need_attention = 0
    completed_count = 0
    running_count = 0
    stopped_reps: list[int] = []
    saved_reps: list[int] = []
    corrupt_count = 0
    own_count = 0
    from polyzymd.simulation.own_protocol import protocol_dir

    for rep_num, rep_path in sorted(rep_map.items()):
        label = f"run{rep_num}"
        if rep_path is not None and protocol_dir(rep_path) is not None:
            # Run outside PolyzyMD: no progress to show, nothing to recover.
            own_count += 1
            click.echo(
                f"  {label:<{label_width}}  run with its own protocol (protocol/): "
                "analyze it; PolyzyMD does not run it"
            )
            continue
        corrupt = None
        if rep_path is not None:
            engine_dir = engine_inst.resolve_engine_working_directory(rep_path)
            corrupt = unreadable_progress_reason(engine_dir)

        if corrupt is not None:
            frac = 0.0
            completed_ns = 0.0
            status_str = "failed"
            status_display = f"corrupt: {corrupt}"
        elif rep_path is None:
            # Directory not found on disk
            frac = 0.0
            completed_ns = 0.0
            status_str = "not_found"
            status_display = "not found"
        else:
            progress = engine_inst.load_or_scan_progress(engine_dir, rep_num)

            status_val = progress.status
            status_str = status_val.value
            status_display = status_val.value
            steps_for_display = progress.total_steps_completed
            if status_val == SimulationStatus.FAILED:
                steps_for_display = max(
                    (seg.steps_completed for seg in progress.segments), default=0
                )

            frac = (
                min(1.0, steps_for_display / progress.total_steps_requested)
                if progress.total_steps_requested
                else 0.0
            )
            # Compute ns from displayed steps so interrupted/running/failed
            # rows show the latest known progress, not just completed segments.
            completed_ns = (steps_for_display * progress.timestep_fs) / 1e6
            if status_str != "completed" and _stop_file_present(rep_path):
                status_str = "stopped"
                status_display = "stopped (STOP file)"
                stopped_reps.append(rep_num)
            elif status_str == "not_started" and _run_started(rep_path):
                status_str = "interrupted"
                status_display = "interrupted before production"
            elif status_str == "interrupted" and _stopped_gracefully(engine_dir, progress):
                status_display = "interrupted (state saved)"
                saved_reps.append(rep_num)
            elif status_str == "completed" and frac < 1.0:
                # The config was raised after production finished.
                status_str = "interrupted"
                status_display = "finished its old length; the config asks for more"
                saved_reps.append(rep_num)

        bar = render_progress_bar(frac, status_str)
        pct = frac * 100

        # Count replicates by category
        if corrupt is not None:
            corrupt_count += 1
        elif status_str == "completed":
            completed_count += 1
        elif status_str == "running":
            running_count += 1
        elif status_str != "stopped":
            need_attention += 1

        # Format: "  run1  ████░░░░  100.0%  100.0/100.0 ns  completed"
        # Runs shorter than 1 ns are shown in ps.
        scale, unit = (1000, "ps") if total_ns < 1.0 else (1, "ns")
        click.echo(
            f"  {label:<{label_width}}  {bar}  {pct:5.1f}%  "
            f"{completed_ns * scale:6.1f}/{total_ns * scale:.1f} {unit}  {status_display}"
        )

    click.echo()
    total_reps = len(rep_map)
    if own_count:
        click.echo(f"  {own_count}/{total_reps} run with their own protocol")
    if completed_count + own_count == total_reps:
        if not own_count:
            click.echo(click.style(f"  All {total_reps} replicates completed!", fg="green"))
        elif completed_count:
            click.echo(click.style(f"  All {completed_count} PolyzyMD runs completed!", fg="green"))
    else:
        if need_attention > 0:
            click.echo(
                f"  {need_attention}/{total_reps} need attention "
                f"(recover with: polyzymd recover -c {config} -r <N> --submit on a cluster)"
            )
        if saved_reps:
            click.echo(
                "  Interrupted with their state saved: continue each where it ran, with "
                + "; ".join(f"polyzymd run -c {config} -r {n}" for n in saved_reps)
                + " on a workstation"
            )
        if stopped_reps:
            reps = ",".join(map(str, stopped_reps))
            click.echo(
                f"  Stopped by polyzymd cancel: restart with "
                f"`polyzymd cancel -c {config} -r {reps} --resume`, then `polyzymd submit`"
            )
        if corrupt_count > 0:
            click.echo(
                f"  {corrupt_count}/{total_reps} have an unreadable progress.json: inspect it, "
                f"then fix it or move it aside. recover refuses to run until it can read "
                f"the file or the file is gone."
            )
        if running_count > 0:
            click.echo(f"  {completed_count}/{total_reps} completed, {running_count} still running")
        if need_attention == 0 and running_count == 0 and corrupt_count == 0 and not stopped_reps:
            click.echo(f"  {completed_count}/{total_reps} completed")
    click.echo()


def _print_modification_plans(
    sim_config: "SimulationConfig", base_dir: Path, output_format: str
) -> None:
    """Apply each modified protein's blocks to its PDB and print one row per modification."""
    import json

    from polyzymd.builders.modified_protein import plan_rows, plan_table

    proteins = [
        solute
        for solute in sim_config.solutes
        if solute.type == "protein" and getattr(solute, "is_modified", False)
    ]
    report = {solute.name: plan_rows(solute, base_dir) for solute in proteins}
    if output_format == "agent":
        click.echo(json.dumps({"modifications": report}, indent=1))
        return
    if not report:
        colored_echo("Modifications: none")
        return
    for name, rows in report.items():
        colored_echo(f"Modifications of {name} ({len(rows)}, checked against its PDB):")
        colored_echo(plan_table(rows))
    colored_echo()


# =============================================================================
# Validate Command
# =============================================================================


@cli.command()
@click.option(
    "-c",
    "--config",
    required=True,
    type=click.Path(exists=True),
    help="Path to YAML configuration file",
)
@click.option(
    "--plans",
    is_flag=True,
    help="Also apply each protein's mutations and modifications to its PDB (no "
    "relaxation) and list them, one row per site",
)
@click.option(
    "--format",
    "output_format",
    type=click.Choice(["text", "agent"]),
    default="text",
    show_default=True,
    help="agent: print the plans as JSON (with --plans)",
)
def validate(config: str, plans: bool, output_format: str) -> None:
    """Validate a configuration file.

    Checks that the configuration is valid and all referenced
    files exist. With --plans, also checks every mutation and modification
    against the protein structure and lists them.
    """
    from polyzymd.config.schema import SimulationConfig
    from polyzymd.config.validation import stage_temperature_warning

    warn_if_wrong_pixi_env("validate", "build")

    if output_format == "agent" and not plans:
        raise click.UsageError("--format agent prints the modification plans; use it with --plans.")
    agent = plans and output_format == "agent"
    if not agent:
        colored_echo(f"Validating configuration: {config}")

    try:
        sim_config = SimulationConfig.from_yaml(config)
        sim_config.require_buildable()
        if plans:
            _print_modification_plans(sim_config, Path(config).resolve().parent, output_format)
            if output_format == "agent":
                return

        click.echo(click.style("Configuration is valid!", fg="green"))
        colored_echo()
        _emit_reference_warnings(sim_config)
        _emit_protocol_warnings(sim_config)
        colored_echo()
        colored_echo("Summary:")
        colored_echo(f"  Name: {sim_config.name}")
        colored_echo(f"  Engine: {sim_config.engine}")
        colored_echo(f"  Enzyme: {sim_config.enzyme.name}")

        if sim_config.substrate:
            colored_echo(f"  Substrate: {sim_config.substrate.name}")
        else:
            colored_echo("  Substrate: None (apo simulation)")

        grafted_polymers = sum(
            1
            for mod in getattr(sim_config.enzyme, "modifications", None) or ()
            if getattr(mod, "attach", None) is not None
            and getattr(mod.attach, "type", None) == "polymer"
        )
        if sim_config.polymers and sim_config.polymers.enabled:
            colored_echo(f"  Polymers: {sim_config.polymers.type_prefix}")
            colored_echo(f"    Count: {sim_config.polymers.count}")
            colored_echo(f"    Length: {sim_config.polymers.length}")
            for m in sim_config.polymers.monomers:
                colored_echo(f"    Monomer {m.label}: {m.probability * 100:.1f}%")
            if grafted_polymers:
                colored_echo(f"    Grafted: {grafted_polymers} covalently attached chain(s)")
        elif grafted_polymers:
            colored_echo(
                f"  Polymers: {grafted_polymers} covalently grafted chain(s) (no soluble chains)"
            )
        else:
            colored_echo("  Polymers: Disabled")
        cosolvents = [cosolvent.name for cosolvent in sim_config.solvent.co_solvents]
        colored_echo(f"  Co-solvents: {', '.join(cosolvents) or 'none'}")

        colored_echo(f"  Temperature: {sim_config.thermodynamics.temperature} K")
        colored_echo(f"  Pressure: {sim_config.thermodynamics.pressure} atm")
        colored_echo()
        colored_echo("Simulation phases:")
        eq_stages = sim_config.simulation_phases.equilibration_stages
        colored_echo(
            f"  Equilibration: "
            f"{sim_config.simulation_phases.total_equilibration_duration:.6f} ns "
            f"across {len(eq_stages)} stage(s)"
        )
        production_kelvin = sim_config.thermodynamics.temperature
        for index, stage in enumerate(eq_stages):
            differs = stage_temperature_warning(eq_stages, index, production_kelvin)
            ends_before_production = stage.is_temperature_ramping and index < len(eq_stages) - 1
            flag = ""
            if differs:
                flag = (
                    "; WARNING: the next stage starts at another temperature"
                    if ends_before_production
                    else f"; WARNING: production runs at {production_kelvin:g} K"
                )
            if stage.is_temperature_ramping:
                colored_echo(
                    f"    - {stage.name}: {stage.temperature_start:g} -> "
                    f"{stage.temperature_end:g} K, +{stage.temperature_increment:g} K "
                    f"every {stage.temperature_interval_steps} steps; "
                    f"derived duration {stage.resolved_duration:.6f} ns "
                    f"({stage.ensemble.value}){flag}",
                    level=logging.WARNING if differs else logging.INFO,
                )
            else:
                colored_echo(
                    f"    - {stage.name}: {stage.temperature:g} K, "
                    f"{stage.resolved_duration:g} ns ({stage.ensemble.value}){flag}",
                    level=logging.WARNING if differs else logging.INFO,
                )
        prod = sim_config.simulation_phases.production
        colored_echo(f"  Production: {prod.duration} ns ({prod.ensemble.value})")

        if sim_config.restraints:
            colored_echo()
            colored_echo(f"Restraints: {len(sim_config.restraints)}")
            for r in sim_config.restraints:
                status = "enabled" if r.enabled else "disabled"
                colored_echo(f"  - {r.name} ({r.type.value}): {status}")

    except CONFIG_LOAD_ERRORS as e:
        report_config_error(e, config)
        sys.exit(1)


# =============================================================================
# Clean-PDB Command
# =============================================================================


@cli.command("clean-pdb")
@click.option(
    "-i",
    "--input",
    "input_path",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="Path to the input PDB file.",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    default=None,
    type=click.Path(dir_okay=False),
    help="Path for the cleaned PDB file. Defaults to <name>_clean.pdb.",
)
@click.option(
    "--ph",
    default=7.4,
    type=float,
    show_default=True,
    help="pH for hydrogen addition.",
)
def clean_pdb(input_path: str, output_path: str | None, ph: float) -> None:
    """Clean a PDB file for use with PolyzyMD.

    Replaces nonstandard residues with their standard equivalents and adds
    missing hydrogens at the specified pH.  Chain IDs and residue numbers
    are preserved in the output.

    Requires the ``pdbfixer`` package (available via conda-forge).

    \b
    Examples:
        polyzymd clean-pdb -i structures/my_protein.pdb
        polyzymd clean-pdb -i raw.pdb -o cleaned.pdb --ph 7.0
    """
    warn_if_wrong_pixi_env("clean-pdb", "build")

    # PDBFixer places hydrogens with an OpenMM context on the fastest platform.
    # A GPU whose driver is older than the CUDA toolkit then fails
    # (CUDA_ERROR_UNSUPPORTED_PTX_VERSION); the CPU is fast enough for this.
    os.environ.setdefault("OPENMM_DEFAULT_PLATFORM", "CPU")

    from openmm.app import PDBFile
    from pdbfixer import PDBFixer

    input_file = Path(input_path)
    if output_path is None:
        output_file = input_file.with_name(f"{input_file.stem}_clean.pdb")
    else:
        output_file = Path(output_path)

    colored_echo(f"Cleaning PDB: {input_file}")
    colored_echo(f"  pH: {ph}")

    try:
        fixer = PDBFixer(filename=str(input_file))
    except IndexError:  # OpenMM's PDB reader finds no model in a file without atoms
        click.echo(click.style(f"error: {input_file} has no atoms", fg="red"), err=True)
        click.echo("fix: give a PDB file with ATOM or HETATM records", err=True)
        sys.exit(1)

    fixer.findNonstandardResidues()
    n_nonstandard = len(fixer.nonstandardResidues)
    if n_nonstandard > 0:
        colored_echo(f"  Replacing {n_nonstandard} nonstandard residue(s)...")
    fixer.replaceNonstandardResidues()

    colored_echo("  Adding missing hydrogens...")
    fixer.addMissingHydrogens(ph)

    with open(output_file, "w") as f:
        PDBFile.writeFile(fixer.topology, fixer.positions, f, keepIds=True)

    colored_echo()
    click.echo(click.style(f"Cleaned PDB written to: {output_file}", fg="green"))


# =============================================================================
# Recover Command — resume a stalled simulation
# =============================================================================


def _print_recover_dry_run(script_path: Path, slurm_config, pixi_env: str) -> None:
    """Print what ``recover --submit`` would write and submit, writing nothing."""
    colored_echo("\n[DRY RUN] Would write and submit:", phase="workflow")
    colored_echo(f"  sbatch --export=NONE {_shown(script_path)}", phase="workflow")
    colored_echo(f"  SLURM: {_slurm_summary(slurm_config)}", phase="workflow")
    colored_echo(f"  Pixi env: {_shown_pixi_env(pixi_env)}", phase="workflow")


@cli.command()
@click.option(
    "-c",
    "--config",
    required=True,
    type=click.Path(exists=True),
    help="Path to YAML configuration file",
)
@click.option(
    "-r",
    "--replicate",
    default=1,
    type=int,
    help="Replicate number (default: 1)",
)
@click.option(
    "--scratch-dir",
    default=None,
    type=click.Path(),
    help="Override scratch directory",
)
@click.option(
    "--preset",
    type=click.Choice(PRESET_NAMES),
    default="aa100",
    help=(
        "SLURM partition preset (default: the one recorded by submit, else aa100). "
        "A preset other than the recorded one drops the recorded overrides."
    ),
)
@click.option(
    "--submit/--no-submit",
    default=False,
    help="Submit a self-resubmitting job to resume (default: status only)",
)
@click.option(
    "--dry-run",
    is_flag=True,
    help="Show status and what would be submitted without actually submitting",
)
@click.option(
    "--email",
    default="",
    help="Email for job notifications",
)
@click.option(
    "--memory",
    default=None,
    help="Override SLURM memory allocation (e.g. '4G', '8G'). Not needed for bridges2 (allocated per GPU).",
)
@click.option(
    "--partition",
    default=None,
    help="Override SLURM partition",
)
@click.option(
    "--qos",
    default=None,
    help="Override SLURM QoS; '' writes no QoS line (a site without QoS).",
)
@click.option(
    "--account",
    default=None,
    help="Override SLURM account / allocation ID; '' removes the preset's.",
)
@click.option(
    "--time-limit",
    default=None,
    callback=lambda ctx, param, value: _check_time_limit(value),
    help="Override SLURM time limit (format: HH:MM:SS or M:SS)",
)
@click.option(
    "--gpu-type",
    default=None,
    help="GPU type for GRES (e.g., 'a100', 'l40s', 'v100-32').",
)
@click.option(
    "--exclude",
    "exclude_nodes",
    default=None,
    help="SLURM --exclude override; replaces the preset's list, '' excludes nothing.",
)
@click.option(
    "--reservation",
    default=None,
    help="SLURM reservation to run in (e.g. a100_test on Alpine); '' removes the preset's.",
)
@click.option(
    "--constraint",
    default=None,
    help=(
        "SLURM --constraint expression for node feature selection. "
        "Supports boolean expressions: 'A40' (single), 'A40|A100' (OR)."
    ),
)
@click.option(
    "--nodelist",
    default=None,
    help="SLURM --nodelist override (e.g., 'node01' or 'node[01-04]').",
)
@click.option(
    "--pixi-env",
    default=None,
    type=click.Choice(["auto", "build", *SIM_PIXI_ENVS]),
    help=(
        "Pixi environment for the recovery job. OpenMM uses capability-based auto routing. "
        "GROMACS maps auto to build and uses the configured site module or container."
    ),
)
@click.option(
    "--force",
    is_flag=True,
    help="Skip duplicate-job check and submit even if a SLURM job is already running for the replicate",
)
@click.option(
    "--engine",
    default=None,
    type=click.Choice(["gromacs", "openmm"], case_sensitive=False),
    help="Override simulation engine",
)
def recover(
    config: str,
    replicate: int,
    scratch_dir: str | None,
    preset: str,
    submit: bool,
    dry_run: bool,
    email: str,
    memory: str | None,
    partition: str | None,
    qos: str | None,
    account: str | None,
    time_limit: str | None,
    gpu_type: str | None,
    exclude_nodes: str | None,
    reservation: str | None,
    constraint: str | None,
    nodelist: str | None,
    pixi_env: str | None,
    force: bool,
    engine: str | None,
) -> None:
    """Resume a stalled or interrupted simulation.

    Scans the working directory, loads progress state, and reports how
    much work remains. With ``--submit``, generates and submits a
    self-resubmitting SLURM job that will automatically continue from
    the last completed segment.

    The job uses the preset and overrides that ``polyzymd submit`` recorded
    for the replicate (``submit_settings.json`` in its run folder); flags
    given here replace single recorded values. Without a record, the preset
    and the flags given here are used.

    \b
    Examples:
        # Check status only
        polyzymd recover -c config.yaml -r 1

        # Submit a recovery job
        polyzymd recover -c config.yaml -r 1 --submit --preset blanca-shirts

        # Dry-run (show what would be submitted)
        polyzymd recover -c config.yaml -r 1 --submit --dry-run
    """
    from polyzymd.config.schema import SimulationConfig
    from polyzymd.engines import create_engine

    _echo_branding()

    sim_config = load_config_or_exit(config)

    engine_name = _resolve_engine_name(sim_config, override=engine)
    engine_impl = create_engine(sim_config, override=engine_name, defer_binary=True)

    if not submit:
        warn_if_wrong_pixi_env("recover", "build", accepted=KNOWN_SPLIT_PIXI_ENVS)

    if scratch_dir:
        working_dir = Path(scratch_dir)
    else:
        working_dir = engine_impl.get_engine_working_directory(sim_config, replicate)
    _refuse_own_protocol(working_dir, "recover")

    if not working_dir.exists():
        colored_echo(
            f"Working directory not found: {working_dir}",
            err=True,
            phase="workflow",
            level=logging.ERROR,
        )
        sys.exit(1)

    # Calculate progress metadata from config
    prod = sim_config.simulation_phases.production
    timestep_fs = prod.time_step

    from polyzymd.simulation.progress import unreadable_progress_reason

    corrupt = unreadable_progress_reason(working_dir)
    if corrupt is not None:
        colored_echo(
            f"{corrupt}. Fix or remove it by hand; recover does not overwrite it.",
            err=True,
            phase="workflow",
            level=logging.ERROR,
        )
        sys.exit(1)

    # Load progress
    progress = engine_impl.load_or_scan_progress(working_dir, replicate)

    # Report status
    pct = progress.fraction_complete() * 100
    remaining_ns = (progress.steps_remaining * timestep_fs) / 1e6

    colored_echo(f"Working directory: {_shown(working_dir)}", phase="workflow")
    colored_echo(
        f"Progress: {progress.total_steps_completed}/{progress.total_steps_requested} steps "
        f"({pct:.1f}%)",
        phase="workflow",
    )
    from polyzymd.cli.status_report import VERDICT_EXTENDABLE
    from polyzymd.simulation.progress import SimulationStatus

    # Production finished the length it started with, but the config now asks
    # for more: status calls this extendable, and the chain continues it.
    extendable = (
        progress.status == SimulationStatus.COMPLETED
        and progress.total_steps_requested
        and progress.total_steps_completed < progress.total_steps_requested
    )
    if extendable:
        colored_echo(
            f"Status: {VERDICT_EXTENDABLE} (production finished the length it started with; "
            "the config now asks for more)",
            phase="workflow",
        )
    else:
        colored_echo(f"Status: {progress.status.value}", phase="workflow")
    colored_echo(f"Segments: {len(progress.segments)}", phase="workflow")

    for seg in progress.segments:
        colored_echo(
            f"  segment {seg.index}: {seg.status.value} "
            f"({seg.duration_ns:.3f} ns, {seg.steps_completed} steps)",
            phase="workflow",
        )

    if progress.is_complete:
        click.echo(click.style("\nSimulation is complete — nothing to recover.", fg="green"))
        return

    colored_echo(
        f"\nRemaining: {remaining_ns:.3f} ns ({progress.steps_remaining} steps)",
        phase="workflow",
    )

    replicate_dir = working_dir.parent if engine_name == "gromacs" else working_dir
    from polyzymd.workflow.submit_settings import (
        SUBMIT_SETTINGS_FILENAME,
        SubmitSettings,
        read_submit_settings,
        write_submit_settings,
    )

    preset_given = (
        click.get_current_context().get_parameter_source("preset")
        != click.core.ParameterSource.DEFAULT
    )
    options = {
        "time_limit": time_limit,
        "memory": memory,
        "account": account,
        "partition": partition,
        "qos": qos,
        "gpu_type": gpu_type,
        "constraint": constraint,
        "nodelist": nodelist,
        "exclude": exclude_nodes,
        "reservation": reservation,
        "email": email or None,
    }
    recorded = read_submit_settings(replicate_dir)
    if recorded is not None and preset_given and preset != recorded.preset:
        colored_echo(
            f"Note: --preset {preset} differs from the recorded preset {recorded.preset}; "
            f"the settings recorded in {SUBMIT_SETTINGS_FILENAME} are not used.",
            phase="workflow",
        )
        recorded = None
    try:
        if recorded is not None:
            settings = recorded.with_options(pixi_env=pixi_env, **options)
        else:
            settings = SubmitSettings.from_options(preset, pixi_env=pixi_env, **options)
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc
    preset = settings.preset

    if not submit:
        engine_flag = f" --engine {engine_name}" if engine else ""
        if extendable and engine_name == "openmm":
            colored_echo(
                f"\nTo continue it on this machine: polyzymd run -c {config} -r {replicate}",
                phase="workflow",
            )
        if recorded is not None:
            colored_echo(
                "\nTo resume, run:\n"
                f"  polyzymd recover -c {config} -r {replicate} --submit{engine_flag}\n"
                f"(uses the settings polyzymd submit recorded in "
                f"{_shown(replicate_dir / SUBMIT_SETTINGS_FILENAME)}: {recorded.command_flags()})",
                phase="workflow",
            )
            return
        colored_echo(
            "\nTo resume, run:\n"
            f"  polyzymd recover -c {config} -r {replicate} --submit "
            f"--preset {preset if preset_given else 'PRESET'}{engine_flag}"
            + ("" if preset_given else "\n(replace PRESET with your cluster preset)"),
            phase="workflow",
        )
        return

    _refuse_if_stopped({replicate: replicate_dir}, config, "recover")

    # Generate and submit a self-resubmitting SLURM job
    from polyzymd.workflow.daisy_chain import check_existing_slurm_jobs, create_job_name
    from polyzymd.workflow.slurm import SlurmScriptGenerator

    resolved_pixi_env = _resolve_submission_pixi_env(preset, engine_name, settings.pixi_env)
    _warn_for_site_pixi_override(preset, engine_name, resolved_pixi_env, settings.pixi_env)
    _warn_for_submission_pixi_env(
        f"recover --submit --engine {engine_name}",
        engine_name,
        resolved_pixi_env,
        settings.pixi_env,
    )
    settings.pixi_env = resolved_pixi_env
    if recorded is not None:
        colored_echo(
            f"Using the settings recorded by polyzymd submit: {settings.command_flags()}",
            phase="workflow",
        )

    colored_echo(
        f"\nGenerating recovery job (preset: {preset}, engine: {engine_name}, "
        f"pixi env: {resolved_pixi_env})...",
        phase="workflow",
    )

    # Use the same descriptive job naming as `polyzymd submit`
    job_name = create_job_name(sim_config, replicate)

    # Best-effort duplicate guard
    if not force:
        existing = check_existing_slurm_jobs(working_dir, job_name)
        if existing:
            ids = ", ".join(existing)
            colored_echo(
                f"Replicate {replicate} already has RUNNING/PENDING SLURM "
                f"job(s): {ids} (run directory {working_dir}). "
                "Use --force to submit anyway.",
                err=True,
                phase="workflow",
                level=logging.ERROR,
            )
            sys.exit(1)

    if engine_name == "gromacs":
        from polyzymd.engines import create_engine
        from polyzymd.engines.base import EngineSubmitRequest

        slurm_config = settings.slurm_config()

        from polyzymd.analyses.shared.gromacs import system_prefix

        prefix = system_prefix(sim_config)
        gromacs_inputs_exist = all(
            (working_dir / f).exists()
            for f in [f"{prefix}.top", f"{prefix}.gro", "em.mdp", "prod.mdp"]
        )
        if gromacs_inputs_exist:
            colored_echo(
                "Detected existing GROMACS inputs — recovery will reuse them",
                phase="workflow",
            )
            if not list(working_dir.glob("eq_*.mdp")):
                colored_echo(
                    "Warning: core GROMACS inputs found but no equilibration MDPs "
                    "(eq_*.mdp). The recovery job will skip equilibration and go "
                    "straight to production.",
                    phase="workflow",
                    level=logging.WARNING,
                )

        recovery_path = working_dir / "recovery_scripts" / f"recover_rep{replicate}.sh"
        if dry_run:
            _print_recover_dry_run(recovery_path, slurm_config, resolved_pixi_env)
            return

        config_path_abs = str(Path(config).resolve())
        request = EngineSubmitRequest(
            replicate=replicate,
            config_path=Path(config_path_abs),
            working_dir=working_dir,
            slurm_config=slurm_config,
            job_name=job_name,
            extra={
                "pixi_env": resolved_pixi_env,
                # The live chain's daisy_chain_scripts/ script stays as submitted.
                "script_path": recovery_path,
            },
        )

        engine_impl = create_engine(sim_config, override="gromacs", defer_binary=True)
        try:
            recovery_path = engine_impl.prepare_submission(request)
        except (FileNotFoundError, ValueError) as e:
            colored_echo(f"Recovery failed: {e}", err=True, level=logging.ERROR)
            sys.exit(1)

        colored_echo(f"Script: {_shown(recovery_path)}", phase="workflow")

        from polyzymd.workflow.slurm_submit import run_sbatch

        try:
            result = run_sbatch(recovery_path)
        except RuntimeError as e:
            colored_echo(f"Submission failed: {e}", err=True, level=logging.ERROR)
            sys.exit(1)
        if result.returncode == 0:
            colored_echo(f"Submitted: {result.stdout.strip()}", phase="workflow")
            write_submit_settings(replicate_dir, settings)
            colored_echo("Monitor with: squeue -u $USER", phase="workflow")
        else:
            colored_echo(
                f"Submission failed: {result.stderr.strip()}",
                err=True,
                phase="workflow",
                level=logging.ERROR,
            )
            sys.exit(1)
    else:
        # OpenMM recovery path
        slurm_config = settings.slurm_config()

        # Detect pre-built system files so the recovery job loads the existing
        # topology instead of rebuilding (non-deterministic packing would produce
        # a different atom count and crash on checkpoint reload).
        system_already_built = (working_dir / "solvated_system.pdb").exists() and (
            working_dir / "system.xml"
        ).exists()
        if system_already_built:
            colored_echo(
                "Detected pre-built system — recovery job will use --skip-build",
                phase="workflow",
            )

        generator = SlurmScriptGenerator(
            slurm_config, pixi_env=resolved_pixi_env, skip_build=system_already_built
        )

        logs_dir = sim_config.output.get_slurm_logs_directory()
        output_file = str(logs_dir / f"{job_name}.%j.out")

        config_path_abs = str(Path(config).resolve())
        script_content = generator.generate_job_script(
            config_path=config_path_abs,
            replicate=replicate,
            working_dir=str(working_dir),
            job_name=job_name,
            output_file=output_file,
        )

        script_dir = working_dir / "recovery_scripts"
        script_path = script_dir / f"recover_rep{replicate}.sh"
        if dry_run:
            _print_recover_dry_run(script_path, slurm_config, resolved_pixi_env)
            return

        script_dir.mkdir(exist_ok=True)
        script_path.write_text(script_content)
        script_path.chmod(0o755)

        colored_echo(f"Script: {_shown(script_path)}", phase="workflow")

        # Submit as polyzymd submit does: a clean environment (--export=NONE),
        # so the job does not inherit this shell's.
        from polyzymd.workflow.slurm_submit import run_sbatch

        try:
            result = run_sbatch(script_path, exclude=slurm_config.exclude)
        except RuntimeError as e:
            colored_echo(f"Submission failed: {e}", err=True, level=logging.ERROR)
            sys.exit(1)

        if result.returncode == 0:
            colored_echo(f"Submitted: {result.stdout.strip()}", phase="workflow")
            write_submit_settings(replicate_dir, settings)
            colored_echo("Monitor with: squeue -u $USER", phase="workflow")
        else:
            colored_echo(
                f"Submission failed: {result.stderr.strip()}",
                err=True,
                phase="workflow",
                level=logging.ERROR,
            )
            sys.exit(1)


# =============================================================================
# Info Command
# =============================================================================


@cli.command()
def info() -> None:
    """Show PolyzyMD installation information."""
    from polyzymd import __version__

    _echo_branding()
    colored_echo(
        "PolyzyMD - Molecular Dynamics of Proteins with Polymers, Ligands and Co-solvents",
        phase="cli",
    )
    colored_echo(f"Version: {__version__}", phase="cli")
    colored_echo(f"Imported from: {polyzymd_import_path()}", phase="cli")
    colored_echo("", phase="cli")

    # Check dependencies
    colored_echo("Dependencies:", phase="cli")

    try:
        import openmm

        colored_echo(f"  OpenMM: {openmm.__version__}", phase="cli")
    except ImportError:
        colored_echo("  OpenMM: NOT INSTALLED", phase="cli")

    import importlib.util

    from polyzymd.utils.version import package_version

    # The conda build of Interchange reports 0.0.0; package_version reads the
    # version of its conda package record instead, as the build record does.
    for label, module in (
        ("OpenFF Toolkit", "openff.toolkit"),
        ("OpenFF Interchange", "openff.interchange"),
    ):
        try:
            installed = importlib.util.find_spec(module) is not None
        except ImportError:
            installed = False
        if installed:
            colored_echo(f"  {label}: {package_version(module) or 'unknown'}", phase="cli")
        else:
            colored_echo(f"  {label}: NOT INSTALLED", phase="cli")

    try:
        import pydantic

        colored_echo(f"  Pydantic: {pydantic.__version__}", phase="cli")
    except ImportError:
        colored_echo("  Pydantic: NOT INSTALLED", phase="cli")

    import shutil

    for program in ("packmol", "gmx"):
        found = shutil.which(program)
        colored_echo(f"  {program}: {found or 'NOT ON PATH'}", phase="cli")

    colored_echo("", phase="cli")
    colored_echo("Example configs: polyzymd/templates/examples/", phase="cli")


# =============================================================================
# Analysis Commands (from analysis module)
# =============================================================================


def _register_optional_command_groups() -> None:
    """Register optional command groups when deps are importable."""
    from polyzymd.cli.analysis_topology import analysis_topology_command
    from polyzymd.cli.analyze import analyze_command
    from polyzymd.cli.retired import init
    from polyzymd.cli.study import study_group

    cli.add_command(init)
    cli.add_command(analyze_command)
    cli.add_command(study_group)
    from polyzymd.cli.project import project_group

    cli.add_command(project_group)
    from polyzymd.cli.hashes import hash_trajectories_command

    cli.add_command(hash_trajectories_command)
    cli.add_command(analysis_topology_command)


# =============================================================================
# Hidden: GROMACS progress update (called by GROMACS SLURM scripts)
# =============================================================================


@cli.command("_update-gromacs-progress", hidden=True)
@click.option(
    "--working-dir",
    required=True,
    type=click.Path(exists=True),
    help="GROMACS working directory",
)
@click.option(
    "--config-path",
    default="",
    help="Simulation config path for metadata",
)
@click.option(
    "--replicate",
    default=1,
    type=int,
    help="Replicate index",
)
@click.option(
    "--mark-complete",
    is_flag=True,
    help="Force completion status after post-processing",
)
@click.option(
    "--since",
    default="",
    help="ISO time when the job started; records started since then ran in it",
)
def update_gromacs_progress_cmd(
    working_dir: str,
    config_path: str,
    replicate: int,
    mark_complete: bool,
    since: str,
) -> None:
    """Update GROMACS progress.json from prod.log scan.

    Called by the GROMACS self-resubmitting SLURM wrapper after each
    mdrun invocation. Merges the latest log scan into progress.json.
    """
    from polyzymd.engines.gromacs.progress import update_gromacs_progress

    progress = update_gromacs_progress(
        working_dir=Path(working_dir),
        config_path=config_path,
        replicate=replicate,
        mark_complete=mark_complete,
        since=since,
    )
    pct = progress.fraction_complete() * 100
    click.echo(
        f"Progress updated: {progress.total_steps_completed}/{progress.total_steps_requested} "
        f"steps ({pct:.1f}%) — status: {progress.status.value}"
    )


@cli.command("schema")
@click.option(
    "-o",
    "--output",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help="Write the JSON Schema to this file instead of printing to stdout.",
)
def schema_cmd(output: Path | None) -> None:
    """Print the JSON Schema for a PolyzyMD simulation config.yaml."""
    import json

    from polyzymd.config.schema import simulation_config_json_schema

    rendered = json.dumps(simulation_config_json_schema(), indent=2, sort_keys=True) + "\n"
    if output is not None:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(rendered, encoding="utf-8")
        click.echo(f"Wrote simulation config JSON Schema to {output}")
    else:
        click.echo(rendered, nl=False)


_register_optional_command_groups()


def main() -> int:
    """Main entry point."""
    try:
        cli()
        return 0
    except SystemExit as e:
        return e.code if isinstance(e.code, int) else 1
    except Exception as e:
        colored_echo(f"Error: {e}", err=True, phase="cli", level=logging.ERROR)
        return 1


if __name__ == "__main__":
    sys.exit(main())
