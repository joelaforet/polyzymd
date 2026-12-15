"""project freeze: what each study's manifest in a project lists."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.analyses.test_project import project  # noqa: F401  (fixture)

pytest.importorskip("MDAnalysis")
pytestmark = [pytest.mark.filterwarnings("ignore"), pytest.mark.usefixtures("git_identity")]


def test_project_study_manifests_list_what_git_tracks(project: Path) -> None:  # noqa: F811
    """A study's manifest in a project lists the files the deposit holds."""
    from polyzymd.analyses.project_freeze import freeze_project
    from polyzymd.analyses.study_git import init_repository

    (project / ".gitignore").write_text("__pycache__/\ndata.local.yaml\n")
    init_repository(project, "start")
    (project / "lipa" / "__pycache__").mkdir()
    (project / "lipa" / "__pycache__" / "x.pyc").write_bytes(b"x")
    freeze_project(project)
    manifest = json.loads((project / "lipa" / "manifest.json").read_text())
    assert not any("__pycache__" in name for name in manifest["files"])
    assert manifest["git"]["parent_commit"]


def test_a_stray_file_is_named_once(project: Path) -> None:  # noqa: F811
    """Project freeze names a file it does not deposit in one warning line."""
    from polyzymd.analyses.project_freeze import freeze_project
    from polyzymd.analyses.study_git import init_repository

    (project / ".gitignore").write_text("data.local.yaml\n")
    (project / "lipa" / "notes.txt").write_text("private\n")
    init_repository(project, "start")
    warnings = freeze_project(project).warnings
    assert len([w for w in warnings if "not deposited" in w]) == 1, warnings


def test_every_deposited_project_file_matches_a_manifest_entry(project: Path) -> None:  # noqa: F811
    """Each file in the project zip has the size and SHA-256 a manifest gives for it.

    One condition config keeps absolute directories, which the deposit removes,
    and one has relative directories, which it keeps.
    """
    import hashlib
    import zipfile

    import yaml

    from polyzymd.analyses.project_freeze import freeze_project
    from polyzymd.analyses.study_git import init_repository

    relative = project / "rml" / "conditions" / "half" / "config.yaml"
    data = yaml.safe_load(relative.read_text())
    data["output"] = {"projects_directory": "../../runs/half", "scratch_directory": None}
    relative.write_text(yaml.safe_dump(data, sort_keys=False))
    (project / ".gitignore").write_text("data.local.yaml\n")
    init_repository(project, "start")
    result = freeze_project(project)
    (archive,) = result.upload.glob("*-project-v*.zip")
    manifests = {"": json.loads((project / "manifest.json").read_text())}
    for label in ("lipa", "rml"):
        manifests[f"{label}/"] = json.loads((project / label / "manifest.json").read_text())
    with zipfile.ZipFile(archive) as opened:
        members = {
            name.removeprefix("study/"): opened.read(name)
            for name in opened.namelist()
            if not name.endswith("/")
        }
    assert "rml/conditions/half/config.yaml" in members
    assert b"../../runs/half" in members["rml/conditions/half/config.yaml"]
    assert str(project.parent).encode() not in members["lipa/conditions/half/config.yaml"]
    for name, content in members.items():
        if Path(name).name == "manifest.json":
            continue
        prefix = f"{Path(name).parts[0]}/" if f"{Path(name).parts[0]}/" in manifests else ""
        entry = manifests[prefix]["files"].get(name.removeprefix(prefix))
        assert entry, f"{name} is in no manifest"
        assert entry == {"size": len(content), "sha256": hashlib.sha256(content).hexdigest()}, name
    for path in result.upload.iterdir():
        if path.suffix != ".zip" and path.name not in ("manifest.json", "README.md"):
            if path.name != "manifest-1.schema.json":
                assert path.read_bytes() == members[path.name], path.name


def test_every_engine_input_and_final_frame_path_names_its_deposited_file(
    project: Path,  # noqa: F811
) -> None:
    """Each study manifest's engine input and final frame paths name the file in the deposit and its zip."""
    import hashlib
    import zipfile

    from polyzymd.analyses.project_freeze import freeze_project
    from polyzymd.analyses.study_git import init_repository

    (project / ".gitignore").write_text("data.local.yaml\n")
    init_repository(project, "start")
    result = freeze_project(project)
    zipped = {}
    for part in ("engine_inputs", "final_frames"):
        with zipfile.ZipFile(result.upload / f"{part}.zip") as opened:
            zipped.update({name: opened.read(name) for name in opened.namelist()})
    checked = 0
    for label in ("lipa", "rml"):
        manifest = json.loads((result.deposit / "study" / label / "manifest.json").read_text())
        for condition in manifest["conditions"].values():
            for replicate in condition["replicates"].values():
                for entry in [*replicate["engine_inputs"], replicate["final_frame"]]:
                    content = (result.deposit / entry["path"]).read_bytes()
                    assert hashlib.sha256(content).hexdigest() == entry["sha256"], entry["path"]
                    assert zipped[entry["path"]] == content, entry["path"]
                    checked += 1
    assert checked


def test_the_upload_guide_of_a_project_names_the_project_file_and_command(
    project: Path,  # noqa: F811
) -> None:
    """A project's UPLOAD.md says to edit project.yaml and run project freeze."""
    from polyzymd.analyses.project_freeze import freeze_project

    text = freeze_project(project).guide.read_text()
    assert "project.yaml" in text and "polyzymd project freeze" in text
    assert "study.yaml" not in text and "study freeze" not in text


def test_manifest_schema_validates_study_and_project_manifests() -> None:
    """manifest-1.schema.json accepts both study and project manifests."""
    import pytest

    from polyzymd.analyses.study_freeze import MANIFEST_SCHEMA_FILE

    jsonschema = pytest.importorskip("jsonschema")
    schema_path = (
        Path(__file__).resolve().parents[2]
        / "src"
        / "polyzymd"
        / "analyses"
        / "schemas"
        / MANIFEST_SCHEMA_FILE
    )
    schema = json.loads(schema_path.read_text(encoding="utf-8"))

    study_manifest = {
        "schema": "polyzymd-study-manifest/1",
        "created": "2026-12-15T00:00:00+00:00",
        "versions": {"polyzymd": "1.4.0"},
        "equilibration": "0ns",
        "stride": 1,
        "conditions": {"Water": {"config": "conditions/water/config.yaml", "replicates": {}}},
        "analyses": {},
        "files": {},
        "warnings": [],
    }
    project_manifest = {
        "schema": "polyzymd-project-manifest/1",
        "created": "2026-12-15T00:00:00+00:00",
        "project_file": {"path": "project.yaml", "sha256": "a" * 64},
        "versions": {"polyzymd": "1.4.0"},
        "studies": {"trpcage": "trpcage/manifest.json"},
        "conditions": {"trpcage/Water": {"folder": "trpcage"}},
        "analyses": {},
        "files": {},
        "warnings": [],
    }
    jsonschema.validate(study_manifest, schema)
    jsonschema.validate(project_manifest, schema)

    bad_project = dict(project_manifest)
    bad_project.pop("studies")
    with pytest.raises(jsonschema.ValidationError):
        jsonschema.validate(bad_project, schema)
