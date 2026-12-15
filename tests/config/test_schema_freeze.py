"""Freeze test for the exported SimulationConfig JSON Schema."""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from polyzymd.cli.main import cli
from polyzymd.config.schema import simulation_config_json_schema

FROZEN_SCHEMA = Path(__file__).parent / "data" / "simulation_config_schema.json"


def test_schema_matches_frozen_snapshot() -> None:
    """Any change to the SimulationConfig JSON Schema must update the frozen snapshot."""
    current = simulation_config_json_schema()
    assert FROZEN_SCHEMA.is_file(), (
        f"Missing frozen schema snapshot {FROZEN_SCHEMA}. "
        "Generate it with `polyzymd schema -o tests/config/data/simulation_config_schema.json`."
    )
    frozen = json.loads(FROZEN_SCHEMA.read_text(encoding="utf-8"))
    assert current == frozen, (
        "SimulationConfig JSON Schema changed. If intentional, update "
        "tests/config/data/simulation_config_schema.json with `polyzymd schema -o "
        "tests/config/data/simulation_config_schema.json`."
    )


def test_schema_top_level_contract() -> None:
    """Exported JSON Schema declares the Pydantic v2 dialect and forbids unknown keys.

    Draft 2020-12 is the current latest finalized JSON Schema specification and
    the dialect emitted by Pydantic v2 (using ``$defs``). Declaring ``$schema``
    lets IDE YAML plugins and validators select the right parser.
    """
    schema = simulation_config_json_schema()
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"].endswith("simulation-config-1.schema.json")
    assert schema["additionalProperties"] is False
    assert "simulation_phases" in schema["properties"]
    assert "thermodynamics" in schema["properties"]


def test_cli_schema_stdout_and_output_file(tmp_path: Path) -> None:
    """`polyzymd schema` prints valid JSON to stdout and writes identical output with -o."""
    runner = CliRunner()
    stdout_res = runner.invoke(cli, ["schema"])
    assert stdout_res.exit_code == 0, stdout_res.output
    parsed_stdout = json.loads(stdout_res.output)
    assert parsed_stdout == simulation_config_json_schema()

    out_file = tmp_path / "schemas" / "config.schema.json"
    file_res = runner.invoke(cli, ["schema", "-o", str(out_file)])
    assert file_res.exit_code == 0, file_res.output
    assert out_file.is_file()
    assert json.loads(out_file.read_text(encoding="utf-8")) == parsed_stdout
