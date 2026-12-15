"""Regression tests for manifest schema validation and ad-hoc Study.results()."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from polyzymd.analyses.exceptions import ProtocolError
from polyzymd.analyses.study import Study
from polyzymd.analyses.study_freeze import MANIFEST_SCHEMA_FILE


def test_manifest_schema_validates_study_and_project_manifests() -> None:
    """manifest-1.schema.json accepts both study and project manifests."""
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


def test_study_results_reads_adhoc_report_not_listed_in_study_yaml(tmp_path: Path) -> None:
    """Study.results() reads an ad-hoc results/<run>/report.json even if omitted from study.yaml."""
    cfg_dir = tmp_path / "conditions" / "water"
    cfg_dir.mkdir(parents=True)
    (cfg_dir / "config.yaml").write_text("name: water\n", encoding="utf-8")
    (tmp_path / "study.yaml").write_text(
        "equilibration: 0ns\nconditions:\n  Water: conditions/water/config.yaml\n",
        encoding="utf-8",
    )
    import numpy as np

    ad_hoc_dir = tmp_path / "results" / "rg"
    rec_dir = ad_hoc_dir / "polyzymd_results" / "rg" / "Water" / "replicate_1"
    rec_dir.mkdir(parents=True)
    record = {"name": "rg", "condition": "Water", "replicate": 1, "unit": "A"}
    (rec_dir / "record.json").write_text(json.dumps(record), encoding="utf-8")
    np.savez(
        rec_dir / "series.npz",
        values=np.array([7.33]),
        frames=np.array([0]),
        times=np.array([0.0]),
    )

    study = Study(tmp_path)
    loaded = study.results("rg")
    assert len(loaded.table) == 1
    assert float(loaded.table["value"].iloc[0]) == pytest.approx(7.33)

    with pytest.raises(ProtocolError):
        study.results("nonexistent")
