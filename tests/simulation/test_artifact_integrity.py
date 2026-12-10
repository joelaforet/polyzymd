"""Tests for build bundle identity and replicate serialization."""

from __future__ import annotations

import json
from multiprocessing import Process, Queue
from pathlib import Path

import pytest

from polyzymd.simulation.artifact_integrity import (
    MANIFEST_NAME,
    ArtifactIntegrityError,
    _absolute_path_config_hash,
    assert_rebuild_allowed,
    config_hash,
    publish_build_bundle,
    replicate_lock,
    replicate_lock_held_elsewhere,
    validate_build_bundle,
    validate_openmm_identity,
)


class _Config:
    def __init__(self, name: str = "campaign") -> None:
        self.name = name

    def model_dump(self, *, mode: str) -> dict[str, str]:
        assert mode == "json"
        return {"name": self.name}


def _tiny_openmm_bundle(particles: int = 2):
    from openmm import System, Vec3, unit
    from openmm.app import Element, Topology

    topology = Topology()
    chain = topology.addChain("A")
    residue = topology.addResidue("HOH", chain)
    system = System()
    for index in range(particles):
        topology.addAtom(f"H{index}", Element.getByAtomicNumber(1), residue)
        system.addParticle(1.0)
    positions = [Vec3(float(index), 0, 0) for index in range(particles)] * unit.nanometer
    return topology, system, positions


def _contend_for_lock(path: str, queue: Queue) -> None:
    try:
        with replicate_lock(Path(path)):
            queue.put("acquired")
    except ArtifactIntegrityError:
        queue.put("blocked")


def test_manifest_rejects_hash_and_config_drift(tmp_path, passing_audit):
    topology, system, positions = _tiny_openmm_bundle()
    publish_build_bundle(tmp_path, topology, system, positions, _Config())
    validate_build_bundle(tmp_path, _Config())

    (tmp_path / "system.xml").write_text("stale")
    with pytest.raises(ArtifactIntegrityError, match="hash mismatch"):
        validate_build_bundle(tmp_path, _Config())

    publish_build_bundle(tmp_path, topology, system, positions, _Config())
    with pytest.raises(ArtifactIntegrityError, match="Configuration does not match"):
        validate_build_bundle(tmp_path, _Config("changed"))


def test_failed_publication_restores_previous_bundle(tmp_path, monkeypatch, passing_audit):
    import polyzymd.simulation.artifact_integrity as integrity

    topology, system, positions = _tiny_openmm_bundle()
    original = publish_build_bundle(tmp_path, topology, system, positions, _Config())
    real_replace = integrity.os.replace
    calls = 0

    def fail_between_artifact_replacements(source, destination):
        nonlocal calls
        # Only the bundle's own files count, not entries of the file-hash cache.
        if Path(destination).parent == tmp_path:
            calls += 1
            if calls == 2:
                raise OSError("injected publication failure")
        return real_replace(source, destination)

    monkeypatch.setattr(integrity.os, "replace", fail_between_artifact_replacements)
    with pytest.raises(OSError, match="injected"):
        publish_build_bundle(tmp_path, topology, system, positions, _Config("replacement"))

    assert json.loads((tmp_path / "build_provenance.json").read_text()) == original
    validate_build_bundle(tmp_path, _Config())


def test_bundle_without_manifest_is_refused_with_rebuild_advice(tmp_path):
    topology, system, positions = _tiny_openmm_bundle()
    publish_build_bundle(tmp_path, topology, system, positions, _Config())
    (tmp_path / "build_provenance.json").unlink()
    with pytest.raises(ArtifactIntegrityError, match="Build record is missing") as excinfo:
        validate_build_bundle(tmp_path, _Config())
    message = str(excinfo.value)
    assert "polyzymd build -c <config> -r <replicate>" in message
    assert "run the same command again" in message


def test_state_position_velocity_mismatch_is_rejected(tmp_path):
    topology, system, _ = _tiny_openmm_bundle(2)

    class State:
        def getPositions(self):
            return [object(), object()]

        def getVelocities(self):
            return [object()]

    with pytest.raises(ArtifactIntegrityError) as error:
        validate_openmm_identity(
            topology,
            system,
            topology_path=tmp_path / "topology.pdb",
            system_path=tmp_path / "system.xml",
            state=State(),
            state_path=tmp_path / "state.xml",
        )
    assert "topology.pdb=2" in str(error.value)
    assert "system.xml=2" in str(error.value)
    assert "state.xml velocities=1" in str(error.value)


def test_replicate_lock_blocks_concurrent_process(tmp_path):
    queue: Queue = Queue()
    with replicate_lock(tmp_path):
        process = Process(target=_contend_for_lock, args=(str(tmp_path), queue))
        process.start()
        process.join(5)
    assert process.exitcode == 0
    assert queue.get(timeout=1) == "blocked"


def _posix_lock_is_free(path: str, queue: Queue) -> None:
    import fcntl

    with open(Path(path) / ".polyzymd.lock", "a+") as stream:
        try:
            fcntl.lockf(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            queue.put("free")
        except OSError:
            queue.put("held")


def test_replicate_lock_is_a_posix_record_lock(tmp_path):
    """GPFS and NFS share POSIX record locks between nodes; flock locks stay on one node."""
    queue: Queue = Queue()
    with replicate_lock(tmp_path):
        process = Process(target=_posix_lock_is_free, args=(str(tmp_path), queue))
        process.start()
        process.join(5)
    assert queue.get(timeout=1) == "held"


def test_lock_probe_reports_other_holders_only(tmp_path):
    assert replicate_lock_held_elsewhere(tmp_path) is False
    with replicate_lock(tmp_path):
        # The holder itself must not probe (closing a descriptor drops the lock).
        assert replicate_lock_held_elsewhere(tmp_path) is False
        queue: Queue = Queue()
        process = Process(target=_contend_for_lock, args=(str(tmp_path), queue))
        process.start()
        process.join(5)
        assert queue.get(timeout=1) == "blocked"


def test_probe_through_another_path_keeps_the_lock(tmp_path):
    """A probe through a symlink or ``..`` spelling must not drop this process's lock."""
    run_dir = tmp_path / "run"
    link = tmp_path / "link"
    with replicate_lock(run_dir):
        link.symlink_to(run_dir)
        assert replicate_lock_held_elsewhere(link) is False
        assert replicate_lock_held_elsewhere(tmp_path / "run" / ".." / "run") is False
        queue: Queue = Queue()
        process = Process(target=_posix_lock_is_free, args=(str(run_dir), queue))
        process.start()
        process.join(5)
        assert queue.get(timeout=1) == "held"


def test_manifest_records_provenance_and_versions(tmp_path):
    topology, system, positions = _tiny_openmm_bundle()
    manifest = publish_build_bundle(
        tmp_path,
        topology,
        system,
        positions,
        _Config(),
        provenance={"packmol_seed": 3, "polymer_seed": 3},
    )
    assert manifest["provenance"] == {"packmol_seed": 3, "polymer_seed": 3}
    assert isinstance(manifest["polyzymd_version"], str)
    assert manifest["openmm_version"]
    on_disk = json.loads((tmp_path / MANIFEST_NAME).read_text())
    assert on_disk["provenance"]["packmol_seed"] == 3


def test_manifest_provenance_defaults_to_empty(tmp_path):
    topology, system, positions = _tiny_openmm_bundle()
    manifest = publish_build_bundle(tmp_path, topology, system, positions, _Config())
    assert manifest["provenance"] == {}


QUICKSTART = Path(__file__).resolve().parents[2] / "examples" / "quickstart"


def _copied_quickstart_config(folder: Path):
    import shutil

    from polyzymd.config.loader import load_config

    folder.mkdir()
    for name in ("config.yaml", "trpcage.pdb"):
        shutil.copy(QUICKSTART / name, folder / name)
    return load_config(folder / "config.yaml")


def test_config_hash_is_the_same_for_copies_in_different_folders(tmp_path):
    first = _copied_quickstart_config(tmp_path / "a")
    second = _copied_quickstart_config(tmp_path / "b")
    assert config_hash(first) == config_hash(second)
    assert _absolute_path_config_hash(first) != _absolute_path_config_hash(second)

    (tmp_path / "b" / "trpcage.pdb").write_text("REMARK changed\n")
    assert config_hash(first) != config_hash(second)


def test_build_validates_with_a_copied_config_and_with_the_absolute_path_hash(
    tmp_path, passing_audit
):
    first = _copied_quickstart_config(tmp_path / "a")
    second = _copied_quickstart_config(tmp_path / "b")
    run = tmp_path / "run"
    topology, system, positions = _tiny_openmm_bundle()
    publish_build_bundle(run, topology, system, positions, first)
    validate_build_bundle(run, second)

    # A build written before the portable hash recorded the absolute-path hash.
    manifest = json.loads((run / MANIFEST_NAME).read_text())
    manifest["config_hash"] = _absolute_path_config_hash(first)
    (run / MANIFEST_NAME).write_text(json.dumps(manifest))
    validate_build_bundle(run, first)
    with pytest.raises(ArtifactIntegrityError, match="Configuration does not match"):
        validate_build_bundle(run, second)


def test_a_build_matches_a_config_that_changed_only_its_openmm_platform(tmp_path):
    """Switching CPU to CUDA changes where the system runs, not what was built."""
    from polyzymd.simulation.artifact_integrity import build_matches_config

    built = _copied_quickstart_config(tmp_path / "a")
    run = tmp_path / "run"
    run.mkdir()
    (run / MANIFEST_NAME).write_text(json.dumps({"config_hash": config_hash(built)}))
    assert built.openmm.platform == "CPU"

    cuda = built.model_copy(
        update={"openmm": built.openmm.model_copy(update={"platform": "CUDA", "device_index": "0"})}
    )
    salt = built.model_copy(
        update={
            "solvent": built.solvent.model_copy(
                update={"ions": built.solvent.ions.model_copy(update={"nacl_concentration": 0.5})}
            )
        }
    )

    assert config_hash(cuda) != config_hash(built)  # the stored hash is unchanged
    assert build_matches_config(run, built, 1) is True
    assert build_matches_config(run, cuda, 1) is True
    assert build_matches_config(run, salt, 1) is False


def test_a_moved_build_validates(tmp_path, passing_audit):
    """Artifacts are recorded relative to the run folder, so a moved run folder still validates."""
    import shutil

    topology, system, positions = _tiny_openmm_bundle()
    manifest = publish_build_bundle(tmp_path / "run", topology, system, positions, _Config())
    assert manifest["artifacts"]["system.xml"]["path"] == "system.xml"
    moved = Path(shutil.move(tmp_path / "run", tmp_path / "moved"))
    validate_build_bundle(moved, _Config())

    # A manifest written before records absolute paths, which a move leaves behind.
    recorded = json.loads((moved / MANIFEST_NAME).read_text())
    for name, artifact in recorded["artifacts"].items():
        artifact["path"] = str(tmp_path / "run" / name)
    (moved / MANIFEST_NAME).write_text(json.dumps(recorded))
    validate_build_bundle(moved, _Config())

    recorded["artifacts"]["system.xml"]["path"] = "other.xml"
    (moved / MANIFEST_NAME).write_text(json.dumps(recorded))
    with pytest.raises(ArtifactIntegrityError, match="path mismatch"):
        validate_build_bundle(moved, _Config())


def test_validation_reads_an_artifact_replaced_with_the_same_size_and_time(
    tmp_path, monkeypatch, passing_audit
):
    import os

    from polyzymd.analyses.shared.file_hashes import cache_dir

    monkeypatch.setenv("POLYZYMD_CACHE_DIR", str(tmp_path / "cache"))
    topology, system, positions = _tiny_openmm_bundle()
    publish_build_bundle(tmp_path, topology, system, positions, _Config())
    validate_build_bundle(tmp_path, _Config())
    system_xml = tmp_path / "system.xml"
    stat = system_xml.stat()
    text = system_xml.read_text()
    system_xml.write_text(text.replace("<", "[", 1))
    os.utime(system_xml, ns=(stat.st_atime_ns, stat.st_mtime_ns))
    with pytest.raises(ArtifactIntegrityError, match="hash mismatch"):
        validate_build_bundle(tmp_path, _Config())
    # Staging files are deleted after the build, so their hashes are not cached.
    cached = [json.loads(p.read_text())["path"] for p in cache_dir().glob("*.json")]
    assert not any(".build-bundle-" in path for path in cached)


def test_gromacs_build_manifest_records_the_exported_inputs(tmp_path):
    """A GROMACS build writes build_provenance.json beside the replicate, as an OpenMM build does."""
    from polyzymd.analyses.shared.file_hashes import file_sha256
    from polyzymd.simulation.artifact_integrity import write_gromacs_build_manifest

    gromacs = tmp_path / "gromacs"
    gromacs.mkdir()
    (tmp_path / "solvated_system.pdb").write_text("pdb")
    (gromacs / "system.gro").write_text("gro")
    (gromacs / "system.top").write_text('#include "system_MOL0.itp"\n')
    (gromacs / "system_MOL0.itp").write_text("itp")
    (gromacs / "prod.mdp").write_text("ld_seed = 7\n")
    (gromacs / "backup.top").write_text("not an input")

    write_gromacs_build_manifest(tmp_path, gromacs, _Config(), 3, {"packmol_seed": 1})

    manifest = json.loads((tmp_path / MANIFEST_NAME).read_text())
    assert manifest["config_hash"] == config_hash(_Config())
    assert manifest["particle_count"] == 3
    assert manifest["openmm_version"] is None
    assert manifest["polyzymd_version"]
    assert manifest["provenance"] == {"packmol_seed": 1}
    assert sorted(manifest["artifacts"]) == [
        "gromacs/prod.mdp",
        "gromacs/system.gro",
        "gromacs/system.top",
        "gromacs/system_MOL0.itp",
        "solvated_system.pdb",
    ]
    assert manifest["artifacts"]["gromacs/system.gro"] == {
        "path": "gromacs/system.gro",
        "sha256": file_sha256(gromacs / "system.gro", use_cache=False),
    }


def test_a_build_manifest_records_the_openff_versions_that_built_the_system(tmp_path):
    """Both engines' systems are parameterized by OpenFF, so either build records its versions."""
    pytest.importorskip("openff.interchange")
    from polyzymd.simulation.artifact_integrity import write_gromacs_build_manifest
    from polyzymd.utils.version import package_version

    gromacs = tmp_path / "gromacs"
    gromacs.mkdir()
    write_gromacs_build_manifest(tmp_path, gromacs, _Config(), 3)

    manifest = json.loads((tmp_path / MANIFEST_NAME).read_text())
    assert manifest["openff_toolkit_version"] == package_version("openff.toolkit")
    assert manifest["openff_interchange_version"] == package_version("openff.interchange")
    assert manifest["openff_interchange_version"] not in (None, "0.0.0")


@pytest.mark.parametrize(
    "marker", ["gromacs/em.log", "gromacs/eq_01.tpr", "gromacs/prod.cpt", "gromacs/state.cpt"]
)
def test_rebuild_is_refused_once_a_gromacs_run_has_started(tmp_path, marker):
    (tmp_path / "gromacs").mkdir()
    (tmp_path / marker).write_text("")

    with pytest.raises(ArtifactIntegrityError, match="Refusing to rebuild"):
        assert_rebuild_allowed(tmp_path)


def test_a_refused_rebuild_names_the_folder_to_remove_and_the_option(tmp_path):
    """A failed run leaves minimization/; the refusal says what to do about it."""
    run = tmp_path / "my run_run1"
    (run / "minimization").mkdir(parents=True)

    with pytest.raises(ArtifactIntegrityError) as error:
        assert_rebuild_allowed(run)
    message = str(error.value)
    assert f"remove the folder {run} (rm -r '{run}')" in message
    assert "--scratch-dir <new folder>" in message
    assert "output.scratch_directory" in message


def test_rebuild_is_allowed_over_gromacs_build_outputs(tmp_path):
    gromacs = tmp_path / "gromacs"
    gromacs.mkdir()
    for name in (
        "system.gro",
        "system.top",
        "system_MOL0.itp",
        "em.mdp",
        "eq_01_nvt.mdp",
        "prod.mdp",
        "run_system_gromacs.sh",
    ):
        (gromacs / name).write_text("")
    (tmp_path / MANIFEST_NAME).write_text("{}")
    (tmp_path / "progress.json").write_text("{}")

    assert_rebuild_allowed(tmp_path)


def test_rebuild_is_refused_once_an_openmm_run_has_started(tmp_path):
    (tmp_path / "equilibration_0").mkdir()

    with pytest.raises(ArtifactIntegrityError, match="equilibration_0"):
        assert_rebuild_allowed(tmp_path)


def test_a_run_built_before_rc5_is_read_through_its_old_record(tmp_path) -> None:
    """Existing runs keep build_manifest.json; new builds write build_provenance.json."""
    from polyzymd.simulation.artifact_integrity import build_record_path

    (tmp_path / "build_manifest.json").write_text("{}")
    assert build_record_path(tmp_path).name == "build_manifest.json"
    (tmp_path / "build_provenance.json").write_text("{}")
    assert build_record_path(tmp_path).name == "build_provenance.json"


def test_the_build_record_summarizes_protein_modifications_for_people() -> None:
    from polyzymd.simulation.artifact_integrity import provenance_markdown

    modifications = {
        "declared": [
            {"kind": "mutate", "site": "A:Q5", "to": "ASN"},
            {
                "kind": "attach",
                "site": "A:N5",
                "type": "glycan",
                "fragment": {"pdb_path": "/x/glycam_G42666HT.pdb", "sha256": "ab"},
                "reaction": "N-glycosylation",
            },
        ],
        "parameterization": {
            "segments": ["PROT"] * 300 + ["G001"] * 55,
            "sites": [
                {
                    "name": "G001",
                    "type": "glycan",
                    "atom_indices": list(range(60)),
                    "force_field": ["GLYCAM_06j-1.xml"],
                    "charges": {"method": "library"},
                }
            ],
        },
        "mbuild": {
            "version": "1.4.0",
            "requested_revision": "biopolymers-v0.1.0",
            "commit": "84e0f9b",
        },
    }
    text = provenance_markdown({"provenance": {"protein_modifications": modifications}})
    assert "## Protein modifications" in text
    assert "| 2 | attach | A:N5 | glycan | glycam_G42666HT.pdb | N-glycosylation |" in text
    assert "Segments: PROT 300 atoms, G001 55 atoms" in text
    assert text.count("PROT") < 5


def test_validate_build_bundle_allows_openmm_platform_change(tmp_path, passing_audit):
    """A CPU build validates after switching openmm.platform to CUDA, while physics changes fail."""
    from polyzymd.config.schema import OpenMMEngineConfig

    class _PlatformConfig:
        def __init__(self, *, platform="CPU", precision="mixed", device_index=None, temp=300.0):
            self.openmm = OpenMMEngineConfig(
                platform=platform, precision=precision, device_index=device_index
            )
            self.temp = temp

        def model_copy(self, *, update=None):
            openmm = (update or {}).get("openmm", self.openmm)
            return _PlatformConfig(
                platform=openmm.platform,
                precision=openmm.precision,
                device_index=openmm.device_index,
                temp=self.temp,
            )

        def model_dump(self, mode="json"):
            return {"openmm": self.openmm.model_dump(mode=mode), "temp": self.temp}

    topology, system, positions = _tiny_openmm_bundle()
    cpu_cfg = _PlatformConfig(platform="CPU")
    publish_build_bundle(tmp_path, topology, system, positions, cpu_cfg)

    # Switching from CPU to CUDA (and changing precision or device) must pass both bundle and audit gates.
    cuda_cfg = _PlatformConfig(platform="CUDA", precision="single", device_index="0")
    validate_build_bundle(tmp_path, cuda_cfg)

    # Changing a physics setting alongside the platform switch must still be refused.
    hot_cuda_cfg = _PlatformConfig(platform="CUDA", temp=350.0)
    with pytest.raises(ArtifactIntegrityError, match="Configuration does not match"):
        validate_build_bundle(tmp_path, hot_cuda_cfg)


def test_build_manifest_records_tool_versions_and_applied_nonbonded_settings(
    tmp_path, passing_audit
):
    """OpenMM and GROMACS build records store tool versions and applied nonbonded/PME settings."""
    import openmm
    from openmm import unit

    from polyzymd.simulation.artifact_integrity import write_gromacs_build_manifest

    topology, system, positions = _tiny_openmm_bundle()
    nb = openmm.NonbondedForce()
    nb.addParticle(0.0, 0.3 * unit.nanometer, 0.1 * unit.kilojoule_per_mole)
    nb.setNonbondedMethod(openmm.NonbondedForce.PME)
    nb.setCutoffDistance(0.9 * unit.nanometer)
    nb.setUseSwitchingFunction(True)
    nb.setSwitchingDistance(0.8 * unit.nanometer)
    nb.setEwaldErrorTolerance(1e-4)
    nb.setUseDispersionCorrection(True)
    system.addForce(nb)

    openmm_dir = tmp_path / "openmm_run"
    manifest = publish_build_bundle(openmm_dir, topology, system, positions, _Config())
    for key in (
        "openff_toolkit_version",
        "openff_interchange_version",
        "openff_forcefields_version",
        "openff_nagl_version",
        "openff_nagl_models_version",
        "packmol_version",
        "gromacs_version",
    ):
        assert key in manifest
    applied = manifest["provenance"]["applied_nonbonded"]
    assert applied["nonbonded_method"] == "PME"
    assert applied["cutoff_nm"] == pytest.approx(0.9)
    assert applied["use_switching_function"] is True
    assert applied["switching_distance_nm"] == pytest.approx(0.8)
    assert applied["ewald_error_tolerance"] == pytest.approx(1e-4)
    assert applied["use_dispersion_correction"] is True

    gmx_root = tmp_path / "gmx_run"
    gmx_dir = gmx_root / "gromacs"
    gmx_dir.mkdir(parents=True)
    (gmx_root / "solvated_system.pdb").write_text("pdb")
    (gmx_dir / "system.gro").write_text("gro")
    (gmx_dir / "system.top").write_text('#include "system_MOL0.itp"\n')
    (gmx_dir / "system_MOL0.itp").write_text("itp")
    (gmx_dir / "prod.mdp").write_text(
        "cutoff-scheme = Verlet\n"
        "coulombtype = PME\n"
        "rcoulomb = 0.9\n"
        "vdwtype = Cut-off\n"
        "vdw-modifier = Potential-switch\n"
        "rvdw-switch = 0.8\n"
        "rvdw = 0.9\n"
        "DispCorr = EnerPres\n"
        "ewald-rtol = 1e-4\n"
    )
    gmx_manifest = write_gromacs_build_manifest(gmx_root, gmx_dir, _Config(), 3, {})
    gmx_applied = gmx_manifest["provenance"]["applied_nonbonded"]
    assert gmx_applied["coulombtype"] == "PME"
    assert gmx_applied["rcoulomb"] == "0.9"
    assert gmx_applied["rvdw-switch"] == "0.8"
    assert gmx_applied["dispcorr"] == "EnerPres"
    assert gmx_applied["ewald-rtol"] == "1e-4"
