"""Load the replicates of a set of simulation conditions as MDAnalysis universes.

:class:`Study` maps condition labels to simulation ``config.yaml`` files.
``study[label]`` gives a :class:`Condition`, whose replicates are the run
directories found on disk. Each :class:`Replicate` loads its production
trajectory through :class:`~polyzymd.analyses.universe.UniverseProvider`
and gives the frame indices and times left after the equilibration window,
found by :func:`~polyzymd.analyses.shared.window.resolve_replicate_trajectory_window`.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator, Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

from polyzymd.analyses.exceptions import ProtocolError

LOGGER = logging.getLogger(__name__)

if TYPE_CHECKING:
    import numpy as np

    from polyzymd.analyses.shared.loader import SegmentJoin
    from polyzymd.analyses.shared.window import TrajectoryWindow


class Replicate:
    """One replicate of one condition, with its universe and production frames.

    Parameters
    ----------
    condition : Condition
        The condition this replicate belongs to.
    index : int
        Replicate number, as used in the run directory name.
    """

    def __init__(self, condition: Condition, index: int) -> None:
        self.condition = condition
        self.index = int(index)
        self._universe: Any = None
        self._window: TrajectoryWindow | None = None

    def __repr__(self) -> str:
        return f"Replicate(condition={self.condition.label!r}, index={self.index})"

    def universe(self) -> Any:
        """Load the production trajectory once and return the same universe after.

        Returns
        -------
        MDAnalysis.Universe
            Every production frame in segment order, including the
            equilibration window and any segment's last frame that the next
            segment records again. Use :attr:`frames` to skip both.
        """
        if self._universe is None:
            from polyzymd.analyses.shared.loader import TrajectoryLineageError

            try:
                self._universe = self.condition._provider.load_universe(self.index)
            except TrajectoryLineageError as exc:
                raise ProtocolError(
                    f"Cannot join the production segments of {self!r}: {exc}",
                    hint="Compare progress.json with the production_N folders, as the "
                    "TrajectoryLineageError section of the troubleshooting page describes.",
                ) from exc
            except (ValueError, IndexError, KeyError, OSError) as exc:
                # MDAnalysis and ParmEd raise these for a topology they cannot
                # read; say so, rather than leaving a bare parser error.
                raise ProtocolError(
                    f"Cannot load the topology and trajectory of {self!r}: "
                    f"{type(exc).__name__}: {exc}",
                    hint="Check the run's system.prmtop (or solvated_system.pdb). polyzymd "
                    "analysis-topology --overwrite RUN_DIR writes system.prmtop again from the "
                    "PDB and system.xml.",
                ) from exc
        return self._universe

    def _production_window(self) -> TrajectoryWindow:
        """Measure the equilibration window on the loaded trajectory once."""
        if self._window is None:
            from polyzymd.analyses.shared.window import resolve_replicate_trajectory_window

            # Loaded first, so a topology that cannot be read is reported as such.
            n_frames = len(self.universe().trajectory)
            try:
                self._window = resolve_replicate_trajectory_window(
                    loader=self.condition._provider._get_loader(),
                    replicate=self.index,
                    equilibration=self.condition.equilibration,
                    n_frames_total=n_frames,
                    require_complete=self.condition._provider.require_complete,
                )
            except ValueError as exc:
                raise ProtocolError(
                    f"Cannot remove the equilibration window {self.condition.equilibration!r} "
                    f"from {self!r}: {exc}",
                    hint="Pass a shorter equilibration (for example --eq 0ns), or exclude the "
                    "replicate (--replicates / replicates=[...]).",
                ) from exc
        return self._window

    def _segment_join(self) -> SegmentJoin | None:
        """Return the boundary repairs found when the universe was loaded, if any."""
        self.universe()
        get_join = getattr(self.condition._provider._get_loader(), "segment_join", None)
        join = get_join(self.index) if callable(get_join) else None
        return join if join is not None and join.repaired else None

    @property
    def frames(self) -> np.ndarray:
        """Indices of the production frames after the equilibration window.

        The first index is the first frame whose time is at or after the
        equilibration time and the last is the trajectory's last frame. When
        a segment's last frame is recorded again at the same time by the next
        segment (see :class:`~polyzymd.analyses.shared.loader.SegmentJoin`),
        that frame's index is left out. With the condition's ``stride`` above
        1, every ``stride``-th of these frames is kept, starting with the
        first. With the condition's ``until_ns``, frames after that time are
        left out, so conditions of unequal length can be compared over a
        common window.
        """
        frames = self._production_frames()
        if self.condition.until_ns is not None:
            frames = frames[self._times_of(frames) <= self.condition.until_ns + 1e-9]
        return frames

    @property
    def production_ns(self) -> float:
        """Time of the last production frame, in ns: how far the replicate was simulated."""
        window = self._production_window()
        last = window.n_frames_total - 1
        join = self._segment_join()
        if join is not None:
            return float(join.times_ps[last] / 1000.0)
        return float(((window.first_frame_time_ps or 0.0) + last * window.timestep_ps) / 1000.0)

    def _production_frames(self) -> np.ndarray:
        """The frames after the equilibration window, with the stride, before ``until_ns``."""
        import numpy as np

        from polyzymd.analyses.shared.window import FRAME_BOUNDARY_TOLERANCE

        window = self._production_window()
        join = self._segment_join()
        if join is None:
            frames = np.arange(window.start, window.stop, window.step, dtype=np.int64)
        else:
            cutoff_ps = window.equilibration_ps - FRAME_BOUNDARY_TOLERANCE * window.timestep_ps
            keep = join.times_ps >= cutoff_ps
            keep[list(join.dropped_frames)] = False
            frames = np.flatnonzero(keep)[:: window.step].astype(np.int64)
        return frames[:: self.condition.stride]

    @property
    def times(self) -> np.ndarray:
        """Simulation time of each entry of :attr:`frames`, in ns.

        Each time is the first frame's timestamp, or zero when the trajectory
        has none, plus the frame index times the frame interval. When a
        segment boundary was repaired, each time is instead the segment's
        first-frame time plus the frame's index within its segment times the
        frame interval, so frames after a dropped or missing frame keep their
        recorded times.
        """
        return self._times_of(self.frames)

    def _times_of(self, frames: np.ndarray) -> np.ndarray:
        """Simulation time of each of ``frames``, in ns; see :attr:`times`."""
        join = self._segment_join()
        if join is not None:
            return join.times_ps[frames] / 1000.0
        window = self._production_window()
        origin_ps = window.first_frame_time_ps or 0.0
        return (origin_ps + frames * window.timestep_ps) / 1000.0

    @property
    def identity(self) -> dict[str, Any]:
        """The config hash, equilibration window and input files of this replicate.

        Returns
        -------
        dict
            ``config_hash``, ``equilibration``, ``stride``, and the ``topology`` and
            ``trajectories`` file records: each file's path relative to the
            folder holding the condition's runs, its format, size and SHA-256
            (:func:`~polyzymd.analyses.shared.file_hashes.file_sha256`, from
            ``progress.json`` when the run recorded it).
        """
        from polyzymd.analyses.shared.file_hashes import file_sha256

        provenance = self.condition._provider.provenance_for(self.index, refresh=True)
        data_root = Path(self.condition.config.output.effective_scratch_directory).resolve()
        recorded = self.condition._provider.recorded_trajectory_hashes(self.index) or {}

        def located(item: Any) -> dict[str, Any]:
            # A record names its files by content and by their place among the
            # condition's runs, never by where this machine keeps them or when
            # they were copied, so a moved or downloaded study keeps its results.
            path = Path(item.path).resolve()
            return {
                "path": (
                    str(path.relative_to(data_root))
                    if path.is_relative_to(data_root)
                    else path.name
                ),
                "format": item.format,
                "size_bytes": item.size_bytes,
                "sha256": file_sha256(path, recorded.get(path)),
            }

        identity = {
            "config_hash": self.condition.config_hash,
            "equilibration": self.condition.equilibration,
            "stride": self.condition.stride,
            "topology": located(provenance.topology),
            "trajectories": [located(item) for item in provenance.trajectories],
        }
        if self.condition.until_ns is not None:
            # Present only with a common window, so other stored records stay valid.
            identity["until_ns"] = self.condition.until_ns
        if self.condition.include_running:
            # Frames of segments still being written: a provisional result, kept apart
            # from the final one. The trajectory sizes above change as the run goes on.
            identity["include_running"] = True
        from polyzymd.simulation.own_protocol import protocol_dir

        if protocol_dir(provenance.working_directory) is not None:
            # Present only for a run made outside PolyzyMD, as above.
            identity["run_protocol"] = "own"
        return identity


#: ``until`` value that ends every replicate at the shortest replicate's last time.
COMMON_UNTIL = "common"


def _parse_until(label: str, until: str | None) -> float | None:
    """Return the common window end ``until`` in ns, or ``None`` (also for ``common``, set later)."""
    if until is None or until == COMMON_UNTIL:
        return None
    from polyzymd.analyses.shared.loader import convert_time, parse_time_string

    try:
        value, unit = parse_time_string(str(until))
        return float(convert_time(value, unit, "ns"))
    except ValueError as exc:
        raise ProtocolError(
            f"Condition {label!r}: cannot read until {until!r}: {exc}",
            hint="Write it as a time such as '38ns'.",
        ) from exc


def resolve_common_until(conditions: Sequence[Condition]) -> None:
    """Replace ``until: common`` with the earliest last production time of any replicate.

    Every replicate of every condition then ends at the same time, so the
    replicates share their time points. The time is written back as each
    condition's ``until`` and ``until_ns``, so records name it.
    """
    if not any(condition.until == COMMON_UNTIL for condition in conditions):
        return
    ends = [r.production_ns for condition in conditions for r in condition.replicates]
    if not ends:
        raise ProtocolError(
            "until: common found no replicate to take the common end from.",
            hint="Check that the conditions' runs are where the configs or data.local.yaml say.",
        )
    end = f"{min(ends):.6g}ns"
    for condition in conditions:
        condition.until = end
        condition.until_ns = _parse_until(condition.label, end)


#: Relative difference in production length above which conditions are flagged.
PRODUCTION_LENGTH_TOLERANCE = 0.10


def production_length_warnings(study: Any, labels: Sequence[str] | None = None) -> list[str]:
    """Warn when the conditions were analyzed over production of different lengths.

    A difference between conditions can then come from simulated time rather
    than from the conditions: a structure that drifts late appears only in the
    longer runs. Each condition's analyzed span is the range of its
    replicates' last analyzed times; conditions whose longest and shortest
    spans across the study differ by more than
    :data:`PRODUCTION_LENGTH_TOLERANCE` are named, with the remedy. This is a
    warning only; no value changes.
    """
    ends: dict[str, list[float]] = {}
    for label in list(labels) if labels is not None else list(study.labels):
        condition = study[label]
        spans = []
        for replicate in getattr(condition, "replicates", []):
            times = getattr(replicate, "times", None)
            if times is not None and len(times):
                spans.append(float(times[-1]))
        if spans:
            ends[label] = spans
    if len(ends) < 2:
        return []
    longest = max(max(v) for v in ends.values())
    shortest = min(min(v) for v in ends.values())
    if longest <= 0 or (longest - shortest) / longest <= PRODUCTION_LENGTH_TOLERANCE:
        return []

    def differ(values: list[float]) -> bool:
        return (max(values) - min(values)) / longest > PRODUCTION_LENGTH_TOLERANCE

    described = "; ".join(
        f"{label} {min(v):.4g}" + (f"-{max(v):.4g}" if max(v) != min(v) else "") + " ns"
        for label, v in ends.items()
    )
    remedy = (
        f"Compare over a common window with until {shortest:.4g}ns (--until, or until: in "
        "study.yaml)"
    )
    # Conditions differ when their shortest or their longest replicates do;
    # otherwise only replicates within each condition differ, the same way.
    if differ([min(v) for v in ends.values()]) or differ([max(v) for v in ends.values()]):
        return [
            f"the conditions were analyzed up to different times ({described}); a difference "
            f"may come from simulated time rather than the condition. {remedy}"
        ]
    return [
        f"the replicates within each condition were analyzed up to different times "
        f"({described}), the same range in every condition; a replicate's value may depend on "
        f"how long it ran. {remedy}"
    ]


def with_data_dir(config: Any, data_dir: Path | None) -> Any:
    """Return ``config`` with its run directories looked for under ``data_dir``.

    ``None`` returns ``config`` unchanged. Only the scratch directory, where
    the run directories are, changes; the config's own file is not edited.
    """
    if data_dir is None:
        return config
    output = config.output.model_copy(update={"scratch_directory": Path(data_dir)})
    return config.model_copy(update={"output": output})


class Condition:
    """One simulation condition and the replicates chosen for it.

    Parameters
    ----------
    label : str
        Condition label.
    config_path : Path
        Absolute path of the simulation ``config.yaml``.
    equilibration : str
        Window removed from the start of every replicate, for example ``"10ns"``.
    replicates : sequence of int, optional
        Replicate numbers to use. Defaults to every run directory on disk.
    stride : int, optional
        Keep every ``stride``-th production frame of every replicate, 1 by
        default.
    until : str, optional
        End of a common analysis window, such as ``"38ns"``: production frames
        after it are left out, so conditions simulated for different lengths
        are compared over the same time.
    data_dir : Path, optional
        Where this machine keeps the condition's run directories, in place of
        the config's ``scratch_directory``, as ``data.local.yaml`` or
        ``--data`` give it. The config hash is that of the config as written,
        so moving the data does not change it.
    include_running : bool, optional
        Read production segments that ``progress.json`` records as still
        running, so a simulation can be looked at while it runs. By default
        they are left out, and a replicate with no other segment is left out
        of the condition (listed in ``only_running``). Stored results made
        with it are kept apart from the others and are provisional.
    """

    def __init__(
        self,
        label: str,
        config_path: Path,
        equilibration: str,
        replicates: Sequence[int] | None = None,
        stride: int = 1,
        data_dir: Path | None = None,
        until: str | None = None,
        include_running: bool = False,
    ) -> None:
        from polyzymd.analyses.identity import compute_config_hash
        from polyzymd.analyses.universe import UniverseProvider
        from polyzymd.config.schema import SimulationConfig

        self.label = label
        self.config_path = config_path
        self.equilibration = equilibration
        if isinstance(stride, bool) or not isinstance(stride, int) or stride < 1:
            raise ProtocolError(
                f"Condition {label!r}: stride must be a whole number of at least 1, got {stride!r}.",
                hint="Pass stride=5 to keep every fifth production frame.",
            )
        self.stride = stride
        self.data_dir = None if data_dir is None else Path(data_dir).expanduser().resolve()
        self.until = until
        self.until_ns = _parse_until(label, until)
        self.include_running = bool(include_running)
        try:
            written = SimulationConfig.from_yaml(config_path)
        except (OSError, ValueError) as exc:
            raise ProtocolError(
                f"Condition {label!r}: cannot read {config_path}: {exc}",
                hint="Point the condition at a PolyzyMD simulation config.yaml.",
            ) from exc
        # The hash is of the config as written: where the data sits now is a
        # pointer, not part of what was simulated.
        self.config_hash = compute_config_hash(written)
        self.config = with_data_dir(written, self.data_dir)
        try:
            folders = dict(self.config.discover_replicate_dirs())
        except (OSError, ValueError) as exc:
            raise ProtocolError(
                f"Condition {label!r}: cannot read {config_path}: {exc}",
                hint="Point the condition at a PolyzyMD simulation config.yaml.",
            ) from exc
        found = sorted(int(index) for index in folders)
        #: Replicate folders found on disk that hold no production output yet.
        self.not_run: list[int] = []
        if replicates is None:
            self.not_run = [index for index in found if not _has_production(folders[index])]
            if self.not_run and len(self.not_run) < len(found):
                LOGGER.warning(
                    "Condition %r: replicate %s %s no production output yet (never built "
                    "or never run); left out. Name the replicates to analyze with "
                    "replicates: in study.yaml to make that explicit.",
                    label,
                    ", ".join(str(index) for index in self.not_run),
                    "has" if len(self.not_run) == 1 else "have",
                )
                found = [index for index in found if index not in self.not_run]
            else:
                self.not_run = []
        #: Replicates whose production has not reached its configured total, by
        #: index, with how far it got; their frames are read (OpenMM) or left out
        #: (GROMACS, see ``unfinished``).
        self.incomplete: dict[int, str] = {}
        #: GROMACS replicates left out because their production did not finish.
        self.unfinished: dict[int, str] = {}
        for index in found:
            share = _production_share(self.config, folders[index], index)
            if share is None:
                continue
            engine_name, text = share
            if engine_name == "gromacs" and replicates is None and len(found) > 1:
                # Its raw prod.xtc ends wherever mdrun stopped and was never
                # post-processed, as an unfinished OpenMM segment is.
                self.unfinished[index] = f"{text}; its trajectory is not read"
            else:
                self.incomplete[index] = text
        if self.unfinished and len(self.unfinished) < len(found):
            LOGGER.warning(
                "Condition %r: replicate %s left out: production did not finish (%s).",
                label,
                ", ".join(str(i) for i in self.unfinished),
                "; ".join(self.unfinished.values()),
            )
            found = [index for index in found if index not in self.unfinished]
        else:
            self.incomplete.update(self.unfinished)
            self.unfinished = {}
        chosen = found if replicates is None else sorted({int(index) for index in replicates})
        missing = sorted(set(chosen) - set(found))
        if not chosen or missing:
            where = self.config.output.effective_scratch_directory
            raise ProtocolError(
                f"Condition {label!r}: "
                + (
                    f"replicates {missing} have no run directory under {where}; found {found}."
                    if missing
                    else f"no runs found under {where}."
                ),
                hint="Pass replicates that exist on disk, run the simulations first, or say "
                "where the runs are with data.local.yaml, polyzymd study locate DIR or --data.",
            )
        self._provider = UniverseProvider.from_config(
            self.config, require_complete=not self.include_running
        )
        #: Replicates left out because every production segment they have is
        #: still being written (or failed); ``include_running`` reads them.
        self.only_running: list[int] = []
        #: Replicates left out because no production frame has been written yet,
        #: even counting segments still being written (a run that just started).
        self.no_frames_yet: list[int] = []
        # Replicates named on purpose are kept, as for never-run folders above.
        if replicates is None:
            empty = [i for i in chosen if not self._provider.has_frames(i)]
            if self.include_running:
                self.no_frames_yet = empty
            else:
                self.only_running = empty
            if empty and len(empty) == len(chosen):
                raise ProtocolError(
                    f"Condition {label!r}: replicate {', '.join(map(str, chosen))} "
                    + (
                        f"{'has' if len(chosen) == 1 else 'have'} written no production frame yet."
                        if self.include_running
                        else f"{'is' if len(chosen) == 1 else 'are'} still writing the first "
                        "production segment, so no finished frames can be read."
                    ),
                    hint=(
                        "Wait for a segment to finish, or read the frames written so far with "
                        "--include-running (include_running: true in study.yaml); the results are "
                        "then provisional."
                        if not self.include_running
                        else "Wait until production has written its first frames."
                    ),
                )
            if empty:
                LOGGER.warning(
                    "Condition %r: replicate %s left out: %s.",
                    label,
                    ", ".join(map(str, empty)),
                    (
                        "no production frame written yet"
                        if self.include_running
                        else "only production segments still being written; --include-running "
                        "reads them"
                    ),
                )
                chosen = [i for i in chosen if i not in empty]
        self.replicates = [Replicate(self, index) for index in chosen]
        #: Replicates whose build record names another config than this one.
        self.built_from_other_config: list[int] = []
        from polyzymd.simulation.artifact_integrity import build_matches_config

        for index in chosen:
            folder = folders.get(index)
            try:
                matches = build_matches_config(folder, self.config, index) if folder else None
            except Exception:  # noqa: BLE001 - a warning must never stop the analysis
                matches = None
            if matches is False:
                self.built_from_other_config.append(index)
        if self.built_from_other_config:
            LOGGER.warning(
                "Condition %r: replicate %s was built from another config than %s.",
                label,
                ", ".join(map(str, self.built_from_other_config)),
                config_path,
            )

    def __repr__(self) -> str:
        return f"Condition(label={self.label!r}, replicates={[r.index for r in self.replicates]})"


def _production_share(config: Any, folder: Path, index: int) -> tuple[str, str] | None:
    """Return the engine and how much of its production a replicate has run, if not all.

    Read from the run's own record (``progress.json``, or a scan of its files)
    without writing anything. ``None`` when production is complete, when the
    replicate was run with the user's own protocol, or when the record cannot
    be read.
    """
    from polyzymd.simulation.own_protocol import protocol_dir

    if protocol_dir(folder) is not None:
        return None
    try:
        from polyzymd.engines import create_engine

        engine = create_engine(config, defer_binary=True)
        working_dir = engine.resolve_engine_working_directory(Path(folder))
        # Judge only a run that keeps a record: progress.json, or for GROMACS
        # its production log. Files copied without one say nothing about it.
        if not (working_dir / "progress.json").is_file() and not (
            engine.name == "gromacs" and (working_dir / "prod.log").is_file()
        ):
            return None
        progress = engine.load_or_scan_progress(working_dir, index)
    except Exception:  # noqa: BLE001 - a record that cannot be read is not a verdict
        return None
    total = progress.total_steps_requested
    if not total or progress.total_steps_completed >= total:
        return None
    done_ns = progress.total_steps_completed * progress.timestep_fs / 1e6
    total_ns = total * progress.timestep_fs / 1e6
    share = 100.0 * progress.total_steps_completed / total
    return engine.name, f"{share:.0f}% of production ({done_ns:.4g} of {total_ns:.4g} ns)"


def _has_production(folder: Path) -> bool:
    """Whether a replicate folder holds production output a loader can read.

    OpenMM writes ``production_N`` folders and GROMACS ``gromacs/prod*``
    files; a run with the user's own protocol keeps its files under
    ``protocol/``. A folder with none of these was never run (for example,
    a ``polyzymd run`` that stopped before building left only
    ``progress.json``).
    """
    folder = Path(folder)
    if any(folder.glob("production_*")) or (folder / "protocol").exists():
        return True
    gromacs = folder / "gromacs"
    return (gromacs / "protocol").exists() or any(
        path.suffix != ".mdp" for path in gromacs.glob("prod*")
    )


class Study:
    """A set of simulation conditions loaded as per-replicate universes.

    ``Study("study.yaml")`` (or the folder holding it) reads a study file:
    its conditions, equilibration window, stride, replicates and analysis
    settings (:mod:`polyzymd.analyses.study_file`). :meth:`from_configs`
    builds one from config paths instead. Iterating yields the conditions in
    order, and the first one is the default control. ``factors`` holds each
    condition's factors and ``comparison`` the ``comparison:`` block of the
    study file (``within`` and ``control``), or ``None``; comparisons use
    both.
    """

    def __init__(self, conditions: Sequence[Condition] | str | Path) -> None:
        self.protocol: Any = None
        self._built: dict[str, Condition] | None = None
        self.factors: dict[str, dict[str, Any]] = {}
        self.comparison: dict[str, Any] | None = None
        if isinstance(conditions, (str, Path)):
            from polyzymd.analyses.study_file import load_study_file

            # Conditions are built on first use, so settings() and results()
            # work on a study folder whose trajectories are not on this machine.
            self.protocol = load_study_file(conditions)
            self.factors, self.comparison = self.protocol.factors, self.protocol.comparison
        else:
            self._built = {condition.label: condition for condition in conditions}

    @property
    def _conditions(self) -> dict[str, Condition]:
        if self._built is None:
            protocol = self.protocol
            self._built = {
                label: Condition(
                    label,
                    path,
                    protocol.equilibration,
                    protocol.replicates,
                    protocol.stride,
                    protocol.data.get(label),
                    protocol.until,
                    include_running=protocol.include_running,
                )
                for label, path in protocol.conditions.items()
            }
            resolve_common_until(list(self._built.values()))
        return self._built

    @property
    def root(self) -> Path | None:
        """The study folder, when the study was read from a ``study.yaml``."""
        return None if self.protocol is None else self.protocol.root

    def _folders(self) -> list[Path]:
        if self.protocol is None:
            raise ProtocolError(
                "This study was not read from a study.yaml, so it has no folder.",
                hint="Load it with pz.Study('path/to/study.yaml').",
            )
        project = self.protocol.project
        return [self.protocol.root] + ([project.root] if project is not None else [])

    def path(self, relative: str | Path) -> Path:
        """Return ``relative`` resolved against the study folder.

        For example, ``study.path(study.settings("rmsf")["reference_file"])``
        for a structure that ``study.yaml`` names as ``structures/ref.pdb``.
        In a project, a path that is not in the study folder is looked up in
        the project folder. An absolute path is returned unchanged.

        Raises
        ------
        ProtocolError
            If the study was not read from a ``study.yaml``.
        """
        relative = Path(relative).expanduser()
        if relative.is_absolute():
            return relative
        folders = self._folders()
        for folder in folders:
            if (folder / relative).exists():
                return (folder / relative).resolve()
        return (folders[0] / relative).resolve()

    def module(self, name: str | Path) -> Any:
        """Import a Python file of the study, as ``polyzymd analyze`` imports analysis functions.

        ``name`` is a file such as ``analyses/interface.py``, or a bare name
        such as ``interface`` for ``analyses/interface.py``. It is found by
        :meth:`path`: in the study folder, then in its project. Figures that
        use the module run the same definitions as the analyses.

        Raises
        ------
        ProtocolError
            If no such file exists, or importing it fails.
        """
        from polyzymd.analyses.user_functions import load_module

        name = Path(name)
        if name.suffix != ".py" and len(name.parts) == 1:
            name = Path("analyses") / f"{name}.py"
        file = self.path(name)
        if not file.is_file():
            raise ProtocolError(
                f"No Python file {name} in {' or '.join(str(f) for f in self._folders())}.",
                hint="Name a file relative to the study or project folder, such as analyses/lid.py.",
            )
        return load_module(file)

    def settings(self, run: str) -> dict[str, Any]:
        """Return the settings ``study.yaml`` gives the analysis run ``run``.

        Raises
        ------
        ProtocolError
            If the study has no study file or no such run.
        """
        return dict(self._entry(run).settings)

    def results_dir(self, run: str) -> Path:
        """Return the folder of the run's results: ``<study>/results/<run>``."""
        self._entry(run)
        return self.protocol.results_dir(run)

    def results(self, run: str, *, folder: str | Path | None = None) -> Any:
        """Return the stored per-replicate values of ``run``, without loading any trajectory.

        See :func:`polyzymd.analyses.results.read_results`. This reads
        ``<study>/results/<run>``, where ``polyzymd analyze RUN --study``
        stores them, or ``folder`` when the run was given ``--output-dir``.
        """
        from polyzymd.analyses.results import read_results

        if folder is not None:
            return self._with_factors(read_results(Path(folder).expanduser()))
        try:
            default = self.results_dir(run)
        except ProtocolError:
            ad_hoc = self.protocol.root / "results" / run if self.protocol is not None else None
            if ad_hoc is not None and (
                (ad_hoc / "report.json").is_file() or (ad_hoc / "polyzymd_results").is_dir()
            ):
                default = ad_hoc
            else:
                raise
        try:
            return self._with_factors(read_results(default))
        except ProtocolError as exc:
            raise ProtocolError(
                str(exc),
                hint=f"Run polyzymd analyze {run} --study {self.protocol.path} first. Results "
                "written with --output-dir are read with Study.results(run, folder=<that folder>).",
            ) from exc

    def replicate_table(self, run: str) -> Any:
        """Return one row per replicate of ``run``, from its stored results.

        See :func:`polyzymd.analyses.study_statistics.replicate_table`: the
        sampling unit of every test, with a column for each factor.
        """
        from polyzymd.analyses.study_statistics import replicate_table

        return replicate_table(self, run)

    def _with_factors(self, stored: Any) -> Any:
        """Add a column for each factor the study's conditions declare, empty where one has none."""
        factors = getattr(self.protocol, "factors", None) or {}
        names = list(dict.fromkeys(name for values in factors.values() for name in values))
        for name in names:
            stored.table[name] = stored.table["condition"].map(
                lambda label, name=name: factors.get(label, {}).get(name)
            )
        return stored

    def _entry(self, run: str) -> Any:
        if self.protocol is None:
            raise ProtocolError(
                "This study was built from config paths, so it has no analyses or results folder.",
                hint="Build it from a study file: pz.Study('study.yaml').",
            )
        if run not in self.protocol.analyses:
            raise ProtocolError(
                f"{self.protocol.path} lists no analysis run {run!r}.",
                hint=f"Use one of {', '.join(self.protocol.analyses) or 'none (add one under analyses:)'}.",
            )
        return self.protocol.analyses[run]

    @classmethod
    def from_configs(
        cls,
        configs: Mapping[str, str | Path] | Sequence[str | Path],
        *,
        equilibration: str,
        replicates: Sequence[int] | None = None,
        stride: int = 1,
        data: Mapping[str, str | Path] | None = None,
        until: str | None = None,
        include_running: bool = False,
    ) -> Study:
        """Build a study from simulation config paths.

        Parameters
        ----------
        configs : mapping of str to path, or sequence of paths
            Condition label to ``config.yaml``, control first. A sequence
            labels each condition by the name of the folder holding its config.
        equilibration : str
            Window removed from the start of every replicate's production
            trajectory, for example ``"100ns"``.
        replicates : sequence of int, optional
            Replicate numbers for every condition. Defaults to the run
            directories found on disk for each condition.
        stride : int, optional
            Keep every ``stride``-th production frame of every replicate,
            starting with the first after the equilibration window, 1 by
            default. Every measurement, reference and time then uses those
            frames only; a ``frame`` reference counts them from 1.
        data : mapping of str to path, optional
            Condition label to the directory holding its run directories on
            this machine, in place of its config's ``scratch_directory``. The
            key ``"*"`` applies to every condition the mapping does not name.
        until : str, optional
            End of a common analysis window for every condition, such as
            ``"38ns"``; see :class:`Condition`.
        include_running : bool, optional
            Read production segments still being written. By default they are
            left out, and a replicate with no other segment is left out of the
            study with a warning. The results are then provisional.

        Returns
        -------
        Study
            The study with every condition's replicates found.

        Raises
        ------
        ProtocolError
            If no config is given, two labels give one folder name, a config
            is missing or unreadable, or a requested replicate has no run
            directory.
        """
        from polyzymd.analyses.protocols import _labels
        from polyzymd.analyses.shared.loader import parse_time_string
        from polyzymd.analyses.study_file import check_folder_names

        if isinstance(configs, Mapping):
            labels = [str(label) for label in configs]
            paths = [Path(path).expanduser().resolve() for path in configs.values()]
        else:
            paths = [Path(path).expanduser().resolve() for path in configs]
            labels = _labels(paths, None)
        check_folder_names(labels, "Study.from_configs", study_folders=False)
        missing = [str(path) for path in paths if not path.is_file()]
        if not paths or missing:
            raise ProtocolError(
                f"Config file(s) not found: {', '.join(missing) or 'none given'}.",
                hint="Pass at least one simulation config.yaml; the first one is the control.",
            )
        try:
            parse_time_string(str(equilibration))
        except ValueError as exc:
            raise ProtocolError(
                f"Cannot read the equilibration window {equilibration!r}: {exc}",
                hint="Write it as a time such as '100ns', '500ps' or '0ns'.",
            ) from exc
        conditions = [
            Condition(
                label,
                path,
                str(equilibration),
                replicates,
                stride,
                (data or {}).get(label, (data or {}).get("*")),
                until,
                include_running=include_running,
            )
            for label, path in zip(labels, paths, strict=True)
        ]
        resolve_common_until(conditions)
        return cls(conditions)

    def __getitem__(self, label: str) -> Condition:
        if label not in self._conditions:
            raise ProtocolError(
                f"The study has no condition {label!r}.", hint=f"Use one of {self.labels}."
            )
        return self._conditions[label]

    def __iter__(self) -> Iterator[Condition]:
        return iter(self._conditions.values())

    def __len__(self) -> int:
        return len(self._conditions)

    def __repr__(self) -> str:
        return f"Study(labels={self.labels})"

    @property
    def labels(self) -> list[str]:
        """Condition labels in order, control first."""
        if self._built is None:
            return list(self.protocol.conditions)
        return list(self._conditions)

    @property
    def control(self) -> str:
        """Label of the first condition, the default control of a comparison."""
        return self.labels[0]

    @property
    def conditions(self) -> list[Condition]:
        """The conditions in order, control first, as ``for condition in study`` gives them.

        Building them reads each condition's config; reading stored results
        (:meth:`results`) does not need them.
        """
        return list(self._conditions.values())

    def timeseries(self, function: Any, *args: Any, **kwargs: Any) -> Any:
        """Measure ``function`` on every production frame of every replicate.

        See :func:`polyzymd.analyses.timeseries.run_timeseries` for the
        arguments and what is stored.
        """
        from polyzymd.analyses.timeseries import run_timeseries

        return run_timeseries(self, function, *args, **kwargs)

    def per_replicate(self, function: Any, *args: Any, **kwargs: Any) -> Any:
        """Compute one value, or one labeled array, per replicate with ``function``.

        See :func:`polyzymd.analyses.timeseries.run_per_replicate` for the
        arguments and what is stored.
        """
        from polyzymd.analyses.timeseries import run_per_replicate

        return run_per_replicate(self, function, *args, **kwargs)
