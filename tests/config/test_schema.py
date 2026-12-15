"""Test that all public modules can be imported."""

import copy
import json
import logging
import re
from pathlib import Path

import pytest
import yaml
from pydantic import ValidationError

from polyzymd.config.schema import CoSolventSpec, SimulationConfig
from tests._support.analysis_testkit import write_simulation_config

PROTEIN_FF = "ff14sb_off_impropers_0.0.4.offxml"
SAGE = "openff-2.3.0.offxml"
PRESET = {"method": "preset"}
NAGL = {"method": "nagl", "model": "openff-gnn-am1bcc-1.0.0.pt"}
#: The keys every cached polymer solute shares in these tests.
CACHED_POLYMER = {
    "type": "polymer",
    "type_prefix": "TEST",
    "force_field": [SAGE],
    "charges": {"method": "preset"},
}
_ONE_ATOM_PDB = (
    "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00  0.00           C\nEND\n"
)


@pytest.fixture
def minimal_config_data(tmp_path):
    """Provide minimal valid SimulationConfig input data, with a one-atom enzyme PDB."""
    (tmp_path / "test.pdb").write_text(_ONE_ATOM_PDB)
    return {
        "name": "test_simulation",
        "engine": "openmm",
        "solutes": [
            {
                "type": "protein",
                "name": "TestEnzyme",
                "pdb_path": str(tmp_path / "test.pdb"),
                "force_field": [PROTEIN_FF],
                "charges": {"method": "library"},
            }
        ],
        "solvent": {"force_field": [SAGE], "water": {"model": "tip3p"}},
        "thermodynamics": {"temperature": 300.0},
        "simulation_phases": {
            "equilibration_stages": [
                {
                    "name": "eq1",
                    "duration": 0.1,
                    "temperature": 300.0,
                    "ensemble": "NVT",
                }
            ],
            "production": {
                "ensemble": "NPT",
                "duration": 1.0,
                "samples": 10,
                "checkpoint_interval": 60.0,
            },
        },
    }


class TestImports:
    """Test basic package imports."""

    def test_import_polyzymd(self):
        """Test main package import."""
        import polyzymd

        assert hasattr(polyzymd, "__version__")

    def test_import_config(self):
        """Test config module import."""
        from polyzymd.config import SimulationConfig

        assert SimulationConfig is not None

    def test_import_schema(self):
        """Test schema imports."""
        from polyzymd.config.schema import (
            OutputConfig,
            PolymerSolute,
            ProteinSolute,
            SimulationPhasesConfig,
            SmallMoleculeSolute,
            SolventConfig,
            ThermodynamicsConfig,
        )

        assert ProteinSolute is not None
        assert SmallMoleculeSolute is not None
        assert PolymerSolute is not None
        assert SolventConfig is not None
        assert ThermodynamicsConfig is not None
        assert SimulationPhasesConfig is not None
        assert OutputConfig is not None

    def test_version_format(self):
        """Test version string format."""
        import polyzymd

        version = polyzymd.__version__
        # Should be semver format: X.Y.Z
        parts = version.split(".")
        assert len(parts) >= 2, f"Version {version} should have at least major.minor"
        assert parts[0].isdigit(), f"Major version should be numeric: {parts[0]}"
        assert parts[1].isdigit(), f"Minor version should be numeric: {parts[1]}"


class TestConfigValidation:
    """Test configuration validation."""

    def test_protein_solute_required_fields(self):
        """A protein solute needs its type, PDB and force field; its name defaults to the type."""
        from pydantic import ValidationError

        from polyzymd.config.schema import ProteinSolute

        with pytest.raises(ValidationError):
            ProteinSolute(type="protein", pdb_path="test.pdb", charges={"method": "library"})
        with pytest.raises(ValidationError, match="charges"):
            ProteinSolute(type="protein", pdb_path="test.pdb", force_field=[PROTEIN_FF])

        config = ProteinSolute(
            type="protein",
            pdb_path="test.pdb",
            force_field=[PROTEIN_FF],
            charges={"method": "library"},
        )
        assert config.name == "protein"
        assert config.pdb_path == Path("test.pdb")

    def test_monomer_probabilities_sum(self):
        """Test that monomer probabilities must sum to 1.0."""
        from pydantic import ValidationError

        from polyzymd.config.schema import MonomerSpec, PolymerSolute

        # Should fail if probabilities don't sum to 1.0
        with pytest.raises(ValidationError):
            PolymerSolute(
                **CACHED_POLYMER,
                monomers=[
                    MonomerSpec(label="A", probability=0.5, name="MonA"),
                    MonomerSpec(label="B", probability=0.3, name="MonB"),  # Sum = 0.8
                ],
                length=5,
                count=2,
                sdf_directory=Path("/tmp/test"),  # Required for cached mode
            )

        # Should succeed if probabilities sum to 1.0
        config = PolymerSolute(
            **CACHED_POLYMER,
            monomers=[
                MonomerSpec(label="A", probability=0.7, name="MonA"),
                MonomerSpec(label="B", probability=0.3, name="MonB"),
            ],
            length=5,
            count=2,
            sdf_directory=Path("/tmp/test"),  # Required for cached mode
        )
        assert len(config.monomers) == 2

    @pytest.mark.parametrize("length", [1, 2])
    def test_dynamic_polymer_length_one_and_two_are_refused(self, length: int):
        """A dynamic chain's length counts its two caps, so 1- and 2-mers have no repeat unit."""
        from polyzymd.config.schema import MonomerSpec, PolymerSolute

        cap = [{"label": "H", "smiles": "[*][H]", "probability": 1.0}]
        arguments = {
            "type": "polymer",
            "force_field": [SAGE],
            "charges": NAGL,
            "type_prefix": "TEST",
            "generation_mode": "dynamic",
            "monomers": [
                MonomerSpec(label="A", probability=1.0, name="MMA", smiles="[*]CC([*])(C)C(=O)OC"),
            ],
            "end_groups": {"head": cap, "tail": cap},
            "count": 1,
        }
        with pytest.raises(ValidationError, match="length 5 is 2 ends \\+ 3 repeat units"):
            PolymerSolute(**arguments, length=length)
        assert PolymerSolute(**arguments, length=3).length == 3

    def test_cached_polymer_length_one_is_accepted(self):
        """Cached polymer configuration should allow single-monomer SDF inputs."""
        from polyzymd.config.schema import MonomerSpec, PolymerSolute

        config = PolymerSolute(
            **CACHED_POLYMER,
            generation_mode="cached",
            monomers=[MonomerSpec(label="A", probability=1.0, name="EGMA")],
            length=1,
            count=1,
            sdf_directory=Path("/tmp/test"),
        )

        assert config.length == 1

    def test_thermodynamics_config(self):
        """Test ThermodynamicsConfig validation and defaults."""
        from pydantic import ValidationError

        from polyzymd.config.schema import ThermodynamicsConfig

        # Temperature is required (no default)
        with pytest.raises(ValidationError):
            ThermodynamicsConfig()

        # Should succeed with temperature provided
        config = ThermodynamicsConfig(temperature=300.0)
        assert config.temperature == 300.0
        assert config.pressure == 1.0  # Default pressure

    def test_ion_config_defaults_to_neutralization_without_salt(self):
        """IonConfig should neutralize without adding bulk salt by default."""
        from polyzymd.config.schema import IonConfig

        config = IonConfig()
        assert config.neutralize is True
        assert config.nacl_concentration == 0.0

    def test_ion_config_nacl_description_says_salt_comes_before_neutralizing_ions(self):
        """IonConfig should say the NaCl concentration is salt added before neutralizing ions."""
        from polyzymd.config.schema import IonConfig

        description = IonConfig.model_fields["nacl_concentration"].description

        assert description == "NaCl salt concentration (mol/L), before neutralizing ions"


class TestCoSolventCompositionValidation:
    """Test co-solvent mole fraction and concentration validation."""

    def test_concentration_cosolvent_does_not_crash_validator(self):
        """Concentration-based co-solvents should validate without mole fractions."""
        from polyzymd.config.schema import CoSolventSpec, SolventConfig

        config = SolventConfig(
            force_field=[SAGE],
            water={"model": "tip3p"},
            co_solvents=[CoSolventSpec(name="urea", concentration=2.0, charges=PRESET)],
        )
        assert len(config.co_solvents) == 1

    def test_mixed_mole_fraction_and_concentration_cosolvents(self):
        """Mixed mole_fraction and concentration co-solvents should validate."""
        from polyzymd.config.schema import CoSolventSpec, SolventConfig

        config = SolventConfig(
            force_field=[SAGE],
            water={"model": "tip3p"},
            co_solvents=[
                CoSolventSpec(name="dmso", mole_fraction=0.3, charges=PRESET),
                CoSolventSpec(name="urea", concentration=2.0, charges=PRESET),
            ],
        )
        assert len(config.co_solvents) == 2

    def test_mole_fractions_exceeding_one_rejected(self):
        """Total mole fractions >= 1.0 should be rejected."""
        from pydantic import ValidationError

        from polyzymd.config.schema import CoSolventSpec, SolventConfig

        with pytest.raises(ValidationError, match="mole fraction must be < 1.0"):
            SolventConfig(
                force_field=[SAGE],
                water={"model": "tip3p"},
                co_solvents=[
                    CoSolventSpec(name="dmso", mole_fraction=0.6, charges=PRESET),
                    CoSolventSpec(name="ethanol", mole_fraction=0.5, charges=PRESET),
                ],
            )

    def test_mole_fractions_below_one_accepted(self):
        """Total mole fractions < 1.0 should pass validation."""
        from polyzymd.config.schema import CoSolventSpec, SolventConfig

        config = SolventConfig(
            force_field=[SAGE],
            water={"model": "tip3p"},
            co_solvents=[
                CoSolventSpec(name="dmso", mole_fraction=0.3, charges=PRESET),
                CoSolventSpec(name="ethanol", mole_fraction=0.2, charges=PRESET),
            ],
        )
        assert len(config.co_solvents) == 2

    def test_exactly_one_composition_method_required(self):
        """Each co-solvent should have exactly one composition method."""
        from polyzymd.config.schema import CoSolventSpec

        with pytest.raises(
            ValidationError, match="give exactly one of mole_fraction, concentration"
        ):
            CoSolventSpec(name="dmso")

        with pytest.raises(
            ValidationError, match="give exactly one of mole_fraction, concentration"
        ):
            CoSolventSpec(name="dmso", mole_fraction=0.1, concentration=1.0, charges=PRESET)


class TestRunDirectoryNaming:
    """Test centralized run-directory naming helpers."""

    def test_output_config_format_directory_name_accepts_solvent_tokens(self):
        """Output formatter should support solvent template placeholders directly."""
        from polyzymd.config.schema import OutputConfig

        output = OutputConfig(
            naming_template=(
                "{enzyme}_{primary_solvent}_{cosolvent_composition}_{solvent_composition}_"
                "r{replicate}"
            ),
        )

        assert (
            output.format_directory_name(
                enzyme="LipA",
                substrate="apo",
                polymer_type="none",
                temperature=310.0,
                replicate=2,
                primary_solvent="water_tip3p",
                cosolvent_composition="dmso_30molpct",
                solvent_composition="water_tip3p_dmso_30molpct",
            )
            == "LipA_water_tip3p_dmso_30molpct_water_tip3p_dmso_30molpct_r2"
        )
        assert (
            output.format_directory_name(
                enzyme="LipA",
                substrate="apo",
                polymer_type="none",
                temperature=310.0,
                replicate=2,
                primary_solvent="water_tip3p",
                cosolvent_composition="dmso_30molpct",
            )
            == "LipA_water_tip3p_dmso_30molpct_water_tip3p_dmso_30molpct_r2"
        )

    def test_format_run_directory_name_uses_output_formatter(self, minimal_config_data):
        """Simulation formatter should route centralized values through OutputConfig."""
        from polyzymd.config.schema import SimulationConfig

        config = SimulationConfig(**minimal_config_data)
        calls = []
        original = config.output.format_directory_name

        def spy_format_directory_name(**values):
            calls.append(values)
            return original(**values)

        object.__setattr__(config.output, "format_directory_name", spy_format_directory_name)

        assert config.format_run_directory_name(4) == "TestEnzyme_apo_none_1ns_300K_run4"
        assert calls == [config._run_directory_template_values(4)]

    def test_a_modified_protein_gets_a_token_from_its_declared_changes(self, minimal_config_data):
        """Mutations or modifications add -mod<hash>; an unmodified protein keeps its 1.3 name."""
        import copy
        import re

        from polyzymd.config.schema import SimulationConfig

        plain = SimulationConfig(**minimal_config_data).format_run_directory_name(1)
        assert plain == "TestEnzyme_apo_none_1ns_300K_run1"

        def name(to: str) -> str:
            data = copy.deepcopy(minimal_config_data)
            data["solutes"][0]["mutations"] = [{"site": "A:G1", "to": to}]
            return SimulationConfig(**data).format_run_directory_name(1)

        alanine = name("ALA")
        assert re.fullmatch(r"TestEnzyme-mod[0-9a-f]{6}_apo_none_1ns_300K_run1", alanine)
        assert alanine == name("ALA") != name("SER")

    def test_a_polymer_sequence_block_gets_a_token(self, minimal_config_data, tmp_path):
        """Block and statistical chains of one composition get different names."""
        import copy

        from polyzymd.config.schema import SimulationConfig

        def name(sequence=None) -> str:
            data = copy.deepcopy(minimal_config_data)
            polymer = {
                "type": "polymer",
                "type_prefix": "TP",
                "monomers": [
                    {"label": "A", "probability": 0.5},
                    {"label": "B", "probability": 0.5},
                ],
                "length": 4,
                "count": 2,
                "sdf_directory": str(tmp_path),
                "force_field": [SAGE],
                "charges": {"method": "preset"},
            }
            if sequence is not None:
                polymer["sequence"] = sequence
            data["solutes"].append(polymer)
            return SimulationConfig(**data).format_run_directory_name(1)

        statistical = name()
        assert statistical == "TestEnzyme_apo_TP_A50_B50_1ns_300K_run1"
        block = name({"mode": "block", "blocks": [{"A": 2}, {"B": 2}]})
        assert block.startswith("TestEnzyme_apo_TP_A50_B50-seq") and block != statistical
        assert name({"mode": "block", "blocks": [{"B": 2}, {"A": 2}]}) != block

    def test_solvent_token_formatting(self, minimal_config_data):
        """Solvent placeholders should render safe composition tokens."""
        minimal_config_data["solvent"] = {
            "force_field": [SAGE],
            "water": {"model": "tip3p"},
            "co_solvents": [
                {"name": "urea", "concentration": 2.5, "charges": PRESET},
                {
                    "name": "tert butanol",
                    "smiles": "CC(C)(C)O",
                    "density": 0.78,
                    "mole_fraction": 0.125,
                    "charges": NAGL,
                },
                {"name": "dmso", "mole_fraction": 0.30, "charges": PRESET},
            ],
        }
        minimal_config_data["output"] = {
            "naming_template": "{primary_solvent}_{cosolvent_composition}_{solvent_composition}"
        }

        config = SimulationConfig(**minimal_config_data)

        assert config.format_run_directory_name() == (
            "water_tip3p_dmso_30molpct_tert_butanol_12p5molpct_urea_2p5M_"
            "water_tip3p_dmso_30molpct_tert_butanol_12p5molpct_urea_2p5M"
        )

    def test_high_mole_fraction_solvent_token_does_not_crash(self, minimal_config_data):
        """Student DMSO case should format using mole-fraction tokens."""
        minimal_config_data["solvent"] = {
            "force_field": [SAGE],
            "water": {"model": "tip3p"},
            "co_solvents": [{"name": "dmso", "mole_fraction": 0.99, "charges": PRESET}],
        }
        minimal_config_data["output"] = {"naming_template": "{cosolvent_composition}"}

        config = SimulationConfig(**minimal_config_data)

        assert config.format_run_directory_name() == "dmso_99molpct"
        assert config._cosolvent_composition_token() == "dmso_99molpct"

    def test_absent_cosolvent_uses_none_and_primary_only_composition(self, minimal_config_data):
        """No co-solvents should produce none and primary-only solvent composition."""
        minimal_config_data["output"] = {
            "naming_template": "{primary_solvent}_{cosolvent_composition}_{solvent_composition}"
        }

        config = SimulationConfig(**minimal_config_data)

        assert config.format_run_directory_name() == "water_tip3p_none_water_tip3p"

    def test_duration_below_one_ns_is_not_rounded_to_zero(self, minimal_config_data):
        """A 5 ps run is named 0.005ns, not 0ns; whole-ns durations are unchanged."""
        from polyzymd.config.schema import SimulationConfig

        minimal_config_data["simulation_phases"]["production"]["duration"] = 0.005
        assert (
            SimulationConfig(**minimal_config_data).format_run_directory_name(1)
            == "TestEnzyme_apo_none_0.005ns_300K_run1"
        )
        minimal_config_data["simulation_phases"]["production"]["duration"] = 100.0
        assert "_100ns_" in SimulationConfig(**minimal_config_data).format_run_directory_name(1)

    def test_existing_run_folder_named_0ns_is_reused_for_a_short_run(
        self, minimal_config_data, tmp_path
    ):
        """Folders named with 0ns by earlier versions are found; a 0.005ns folder wins."""
        from polyzymd.config.schema import SimulationConfig

        minimal_config_data["output"] = {"scratch_directory": str(tmp_path)}
        minimal_config_data["simulation_phases"]["production"]["duration"] = 0.005
        config = SimulationConfig(**minimal_config_data)
        old = tmp_path / "TestEnzyme_apo_none_0ns_300K_run1"
        new = tmp_path / "TestEnzyme_apo_none_0.005ns_300K_run1"

        assert config.get_working_directory(1) == new
        old.mkdir()
        assert config.get_working_directory(1) == old
        assert config.discover_replicate_dirs() == [(1, old)]
        new.mkdir()
        assert config.get_working_directory(1) == new
        assert config.discover_replicate_dirs() == [(1, new)]

    def test_format_run_directory_name_and_working_directory_match(
        self, minimal_config_data, tmp_path
    ):
        """The public formatter should match get_working_directory().name."""
        minimal_config_data["output"] = {
            "scratch_directory": str(tmp_path),
            "naming_template": "{enzyme}_{temperature}K_run{replicate}_{solvent_composition}",
        }
        config = SimulationConfig(**minimal_config_data)

        run_name = config.format_run_directory_name(3)

        assert run_name == "TestEnzyme_300K_run3_water_tip3p"
        assert config.get_working_directory(3).name == run_name

    def test_discover_replicate_dirs_with_solvent_placeholder_and_middle_replicate(
        self, minimal_config_data, tmp_path
    ):
        """Discovery should work when solvent placeholders are present after replicate."""
        minimal_config_data["output"] = {
            "scratch_directory": str(tmp_path),
            "naming_template": "run{replicate}_{solvent_composition}_{enzyme}",
        }
        config = SimulationConfig(**minimal_config_data)
        first = tmp_path / config.format_run_directory_name(1)
        third = tmp_path / config.format_run_directory_name(3)
        first.mkdir()
        third.mkdir()
        (tmp_path / "runX_water_tip3p_TestEnzyme").mkdir()

        assert config.discover_replicate_dirs() == [(1, first), (3, third)]

    def test_discover_replicate_dirs_requires_replicate_placeholder(
        self, minimal_config_data, tmp_path
    ):
        """Discovery should fail clearly when the template has no replicate token."""
        minimal_config_data["output"] = {
            "scratch_directory": str(tmp_path),
            "naming_template": "{enzyme}_{solvent_composition}",
        }
        config = SimulationConfig(**minimal_config_data)

        with pytest.raises(ValueError, match=r"does not include the \{replicate\} placeholder"):
            config.discover_replicate_dirs()


class TestSimulationPhasesConfig:
    """Test staged equilibration requirements."""

    def test_refuses_report_interval_and_names_samples(self):
        """production.report_interval is refused; the error says samples sets the cadence."""
        from polyzymd.config.schema import SimulationPhaseConfig

        with pytest.raises(ValidationError, match="'report_interval' was removed.*'samples'"):
            SimulationPhaseConfig(
                ensemble="NPT",
                duration=1.0,
                samples=10,
                report_interval=50000,
                checkpoint_interval=60.0,
            )

    def test_requires_equilibration_stages(self):
        from pydantic import ValidationError

        from polyzymd.config.schema import SimulationPhaseConfig, SimulationPhasesConfig

        production = SimulationPhaseConfig(
            ensemble="NPT",
            duration=1.0,
            samples=10,
            checkpoint_interval=60.0,
            time_step=2.0,
        )

        with pytest.raises(
            ValidationError, match="equilibration_stages is missing: list at least one stage"
        ):
            SimulationPhasesConfig(production=production)

    def test_rejects_empty_equilibration_stages(self):
        from pydantic import ValidationError

        from polyzymd.config.schema import SimulationPhaseConfig, SimulationPhasesConfig

        production = SimulationPhaseConfig(
            ensemble="NPT",
            duration=1.0,
            samples=10,
            checkpoint_interval=60.0,
            time_step=2.0,
        )

        with pytest.raises(ValidationError, match="must contain at least one stage"):
            SimulationPhasesConfig(equilibration_stages=[], production=production)

    def test_rejects_a_zero_ns_equilibration_stage(self):
        from pydantic import ValidationError

        from polyzymd.config.schema import EquilibrationStageConfig

        with pytest.raises(ValidationError, match="greater than 0"):
            EquilibrationStageConfig(name="nvt", duration=0.0, temperature=300.0)

    def test_rejects_legacy_segments_field(self):
        """Legacy simulation_phases.segments should be rejected."""
        from pydantic import ValidationError

        from polyzymd.config.schema import EquilibrationStageConfig, SimulationPhasesConfig

        with pytest.raises(ValidationError, match="Extra inputs are not permitted"):
            SimulationPhasesConfig(
                equilibration_stages=[
                    EquilibrationStageConfig(
                        name="heating",
                        ensemble="NVT",
                        duration=1.0,
                        samples=10,
                        temperature=300.0,
                    )
                ],
                production={
                    "ensemble": "NPT",
                    "duration": 1.0,
                    "samples": 10,
                    "checkpoint_interval": 60.0,
                },
                segments=[],
            )


class TestEquilibrationTemperatureRamp:
    """Validate increment-based temperature ramps and derived durations."""

    @staticmethod
    def _stage(**overrides):
        from polyzymd.config.schema import EquilibrationStageConfig

        values = {
            "name": "heating",
            "temperature_start": 60.0,
            "temperature_end": 300.0,
            "temperature_increment": 1.0,
            "temperature_interval_steps": 600,
            "time_step": 2.0,
        }
        values.update(overrides)
        return EquilibrationStageConfig(**values)

    def test_derives_duration_without_user_duration(self):
        stage = self._stage()

        assert stage.resolved_duration == pytest.approx(0.288)
        assert stage.temperature_ramp_updates == 240

    def test_shortens_final_increment_to_hit_endpoint(self):
        stage = self._stage(
            temperature_start=100.0,
            temperature_end=112.0,
            temperature_increment=5.0,
            temperature_interval_steps=100,
        )

        assert stage.temperature_ramp_updates == 3
        assert stage.resolved_duration == pytest.approx(0.0006)
        assert stage.temperature_at_step(200, 300) == pytest.approx(110.0)
        assert stage.temperature_at_step(300, 300) == pytest.approx(112.0)

    def test_fractional_increment_does_not_add_spurious_update(self):
        stage = self._stage(
            temperature_start=60.0,
            temperature_end=60.7,
            temperature_increment=0.1,
            temperature_interval_steps=100,
        )

        assert stage.temperature_ramp_updates == 7
        assert stage.resolved_duration == pytest.approx(0.0014)

    def test_serialized_ramp_omits_derived_duration_and_round_trips(self):
        from polyzymd.config.schema import EquilibrationStageConfig

        stage = self._stage()
        serialized = stage.model_dump()

        assert "duration" not in serialized
        restored = EquilibrationStageConfig.model_validate(serialized)
        assert restored.resolved_duration == stage.resolved_duration
        assert restored.temperature_ramp_updates == stage.temperature_ramp_updates

    def test_rejects_duration_with_increment_based_ramp(self):
        with pytest.raises(ValidationError, match="Do not specify 'duration'"):
            self._stage(duration=0.2)

    def test_requires_duration_for_constant_temperature(self):
        from polyzymd.config.schema import EquilibrationStageConfig

        with pytest.raises(ValidationError, match="require 'duration'"):
            EquilibrationStageConfig(name="equilibration", temperature=300.0)

    @pytest.mark.parametrize("end", [60.0, 50.0])
    def test_requires_increasing_temperature(self, end):
        with pytest.raises(ValidationError, match="must be <"):
            self._stage(temperature_end=end)

    def test_refuses_temperature_interval_and_names_the_step_key(self):
        from polyzymd.config.schema import EquilibrationStageConfig

        removed = "'temperature_interval' was removed.*'temperature_interval_steps'"
        with pytest.raises(ValidationError, match=removed):
            EquilibrationStageConfig(
                name="heating",
                temperature_start=60.0,
                temperature_end=300.0,
                temperature_increment=1.0,
                temperature_interval=1200.0,
            )

    def test_refuses_duration_only_ramp_and_names_the_step_key(self):
        from polyzymd.config.schema import EquilibrationStageConfig

        with pytest.raises(
            ValidationError, match="Do not specify 'duration'.*'temperature_interval_steps'"
        ):
            EquilibrationStageConfig(
                name="heating",
                duration=0.3,
                temperature_start=60.0,
                temperature_end=300.0,
            )

    def test_constant_stage_does_not_emit_ramp_deprecation_warning(self):
        import warnings

        from polyzymd.config.schema import EquilibrationStageConfig

        with warnings.catch_warnings():
            warnings.simplefilter("error", DeprecationWarning)
            stage = EquilibrationStageConfig(
                name="equilibration",
                duration=0.1,
                temperature=300.0,
            )

        assert stage.resolved_duration == pytest.approx(0.1)

    def test_rejects_decimal_rate(self):
        from polyzymd.config.schema import EquilibrationStageConfig

        with pytest.raises(ValidationError, match="not supported"):
            EquilibrationStageConfig(
                name="heating",
                temperature_start=60.0,
                temperature_end=300.0,
                temperature_ramp_rate=0.8333333333333334,
            )


class TestOutputConfig:
    """Tests for output path configuration."""

    def test_defaults_use_projects_as_effective_scratch(self):
        """Default output settings should write scratch data under projects."""
        from polyzymd.config.schema import OutputConfig

        config = OutputConfig()

        assert config.projects_directory == Path(".")
        assert config.scratch_directory is None
        assert config.effective_scratch_directory == Path(".")

    def test_base_directory_field_is_rejected(self):
        """OutputConfig should reject the removed base_directory field."""
        from polyzymd.config.schema import OutputConfig

        with pytest.raises(ValidationError, match="base_directory"):
            OutputConfig(base_directory="/tmp/old-output")

    def test_output_base_directory_yaml_data_is_rejected(self, minimal_config_data):
        """SimulationConfig data should reject stale output.base_directory."""
        minimal_config_data["output"] = {"base_directory": "/tmp/old-output"}

        with pytest.raises(ValidationError, match="base_directory"):
            SimulationConfig(**minimal_config_data)


class TestEngineConfig:
    """Tests for engine configuration fields."""

    def test_explicit_openmm_engine_parses(self, minimal_config_data):
        """Explicit OpenMM engine should be accepted."""
        config = SimulationConfig(**minimal_config_data)
        assert config.engine == "openmm"

    def test_gromacs_engine_parses(self, minimal_config_data):
        """Setting engine to gromacs should work."""
        minimal_config_data["engine"] = "gromacs"
        config = SimulationConfig(**minimal_config_data)
        assert config.engine == "gromacs"

    def test_invalid_engine_rejected(self, minimal_config_data):
        """Invalid engine names should be rejected."""
        minimal_config_data["engine"] = "lammps"
        with pytest.raises(ValidationError):
            SimulationConfig(**minimal_config_data)

    def test_openmm_engine_config_defaults(self, minimal_config_data):
        """OpenMM engine config should have sensible defaults."""
        config = SimulationConfig(**minimal_config_data)
        assert config.openmm.platform == "CUDA"
        assert config.openmm.precision == "mixed"

    def test_gromacs_engine_config_defaults(self, minimal_config_data):
        """GROMACS engine config should have sensible defaults."""
        config = SimulationConfig(**minimal_config_data)
        assert config.gromacs.gmx_binary is None
        assert config.gromacs.grompp_flags == ""
        assert config.gromacs.mdrun_flags_equilibration is None
        assert config.gromacs.mdrun_flags_production is None
        assert config.gromacs.command_prefix is None
        assert config.gromacs.mpi_launcher_flags == ""
        assert config.gromacs.env_exports == {}
        assert config.gromacs.setup_commands == []
        assert config.gromacs.ntmpi == 1
        assert config.gromacs.slurm_ntasks is None
        assert config.gromacs.ntomp == 8
        assert config.gromacs.gpu is False
        assert config.gromacs.memory == "16G"

    def test_gromacs_slurm_ntasks_default_none(self, minimal_config_data):
        """GROMACS slurm_ntasks should default to None."""
        config = SimulationConfig(**minimal_config_data)
        assert config.gromacs.slurm_ntasks is None

    def test_gromacs_slurm_ntasks_override(self, minimal_config_data):
        """GROMACS slurm_ntasks should accept explicit override values."""
        minimal_config_data["gromacs"] = {"slurm_ntasks": 16}
        config = SimulationConfig(**minimal_config_data)
        assert config.gromacs.slurm_ntasks == 16

    def test_gromacs_slurm_ntasks_zero_rejected(self, minimal_config_data):
        """GROMACS slurm_ntasks must be a positive integer."""
        minimal_config_data["gromacs"] = {"slurm_ntasks": 0}
        with pytest.raises(ValidationError):
            SimulationConfig(**minimal_config_data)

    def test_gromacs_engine_config_gpu_enabled(self, minimal_config_data):
        """GROMACS config should accept explicit GPU settings."""
        minimal_config_data["gromacs"] = {"gpu": True, "ntomp": 4}
        config = SimulationConfig(**minimal_config_data)
        assert config.gromacs.gpu is True
        assert config.gromacs.ntomp == 4

    def test_gromacs_ntomp_validation(self, minimal_config_data):
        """GROMACS ntomp must be positive."""
        minimal_config_data["gromacs"] = {"ntomp": 0}
        with pytest.raises(ValidationError):
            SimulationConfig(**minimal_config_data)

    def test_gromacs_engine_config_custom(self, minimal_config_data):
        """Custom GROMACS settings should be parsed."""
        minimal_config_data["engine"] = "gromacs"
        minimal_config_data["gromacs"] = {
            "gmx_binary": "gmx_mpi",
            "mdrun_flags": "-ntmpi 1 -ntomp 8",
            "mdrun_flags_equilibration": "-ntomp 4",
            "mdrun_flags_production": "-ntomp 8 -plumed plumed_setup.dat",
            "command_prefix": "singularity exec --rocm --bind /scratch /path/to/gromacs.sif",
            "mpi_launcher_flags": "-genv I_MPI_FABRICS shm:tcp",
            "env_exports": {
                "GMX_GPU_DD_COMMS": "true",
                "GMX_FORCE_UPDATE_DEFAULT_GPU": "true",
            },
            "setup_commands": [
                "source /opt/gromacs/bin/GMXRC",
                "export PATH=$PATH:/opt/plumed/bin",
            ],
        }
        config = SimulationConfig(**minimal_config_data)
        assert config.gromacs.gmx_binary == "gmx_mpi"
        assert config.gromacs.mdrun_flags == "-ntmpi 1 -ntomp 8"
        assert config.gromacs.mdrun_flags_equilibration == "-ntomp 4"
        assert config.gromacs.mdrun_flags_production == "-ntomp 8 -plumed plumed_setup.dat"
        assert (
            config.gromacs.command_prefix
            == "singularity exec --rocm --bind /scratch /path/to/gromacs.sif"
        )
        assert config.gromacs.mpi_launcher_flags == "-genv I_MPI_FABRICS shm:tcp"
        assert config.gromacs.env_exports["GMX_GPU_DD_COMMS"] == "true"
        assert config.gromacs.setup_commands[0] == "source /opt/gromacs/bin/GMXRC"

    def test_missing_engine_field_is_rejected(self, minimal_config_data):
        """Configs without engine field should fail validation."""
        minimal_config_data.pop("engine", None)
        with pytest.raises(ValidationError):
            SimulationConfig(**minimal_config_data)


class TestGromacsEngineConfigWarnings:
    """Tests for GROMACS config warning validators."""

    @pytest.mark.parametrize(
        "field", ["mdrun_flags", "mdrun_flags_equilibration", "mdrun_flags_production"]
    )
    def test_noconfout_is_refused(self, minimal_config_data, field):
        """-noconfout stops mdrun writing the final checkpoint that marks a run finished."""
        minimal_config_data["gromacs"] = {field: "-nb gpu -noconfout"}
        with pytest.raises(ValidationError, match="-noconfout"):
            SimulationConfig(**minimal_config_data)

    def test_gpu_ntmpi_warning(self, minimal_config_data, caplog):
        """gpu=True + ntmpi>1 should log a warning."""

        minimal_config_data["gromacs"] = {"gpu": True, "ntmpi": 4, "gpus": 2}
        with caplog.at_level(logging.WARNING):
            config = SimulationConfig(**minimal_config_data)

        assert any("thread-MPI" in r.message for r in caplog.records)
        assert config.gromacs.gpu is True
        assert config.gromacs.ntmpi == 4

    def test_no_warning_gpu_ntmpi_1(self, minimal_config_data, caplog):
        """gpu=True + ntmpi=1 should not warn."""

        minimal_config_data["gromacs"] = {"gpu": True, "ntmpi": 1}
        with caplog.at_level(logging.WARNING):
            SimulationConfig(**minimal_config_data)

        assert not any("thread-MPI" in r.message for r in caplog.records)

    def test_no_warning_cpu_ntmpi_high(self, minimal_config_data, caplog):
        """gpu=False + ntmpi>1 should not warn."""

        minimal_config_data["gromacs"] = {"gpu": False, "ntmpi": 4}
        with caplog.at_level(logging.WARNING):
            SimulationConfig(**minimal_config_data)

        assert not any("thread-MPI" in r.message for r in caplog.records)

    def test_mdrun_flags_ntmpi_conflict_warns(self, minimal_config_data, caplog):
        """mdrun_flags with -ntmpi != config ntmpi should warn."""

        minimal_config_data["gromacs"] = {"ntmpi": 1, "mdrun_flags": "-ntmpi 4"}
        with caplog.at_level(logging.WARNING):
            SimulationConfig(**minimal_config_data)

        assert any("ntmpi" in r.message and "override" in r.message for r in caplog.records)

    def test_mdrun_flags_ntomp_conflict_warns(self, minimal_config_data, caplog):
        """mdrun_flags with -ntomp != config ntomp should warn."""

        minimal_config_data["gromacs"] = {"ntomp": 8, "mdrun_flags": "-ntomp 16"}
        with caplog.at_level(logging.WARNING):
            SimulationConfig(**minimal_config_data)

        assert any("ntomp" in r.message and "override" in r.message for r in caplog.records)

    def test_mdrun_flags_matching_no_warning(self, minimal_config_data, caplog):
        """mdrun_flags matching config fields should not warn."""

        minimal_config_data["gromacs"] = {
            "ntmpi": 1,
            "ntomp": 12,
            "mdrun_flags": "-ntmpi 1 -ntomp 12 -nb gpu",
        }
        with caplog.at_level(logging.WARNING):
            SimulationConfig(**minimal_config_data)

        assert not any("override" in r.message for r in caplog.records)

    def test_mdrun_flags_malformed_no_crash(self, minimal_config_data):
        """Malformed mdrun_flags should not crash validation."""
        minimal_config_data["gromacs"] = {"mdrun_flags": "-ntmpi 'unclosed"}
        config = SimulationConfig(**minimal_config_data)
        assert config.gromacs.mdrun_flags == "-ntmpi 'unclosed"

    def test_mdrun_flags_empty_no_warning(self, minimal_config_data, caplog):
        """Empty mdrun_flags should not produce warnings."""

        minimal_config_data["gromacs"] = {"mdrun_flags": ""}
        with caplog.at_level(logging.WARNING):
            SimulationConfig(**minimal_config_data)

        assert not any("override" in r.message for r in caplog.records)


class TestMinimizationConfig:
    """Runtime-only minimization block: defaults on, never part of the build hash."""

    def test_defaults_freeze_solute(self, minimal_config_data):
        cfg = SimulationConfig(**minimal_config_data)
        m = cfg.simulation_phases.minimization
        assert m.freeze_solute is True
        assert m.max_iterations == 0
        assert m.tolerance == pytest.approx(10.0)

    def test_explicit_values_are_honored(self, minimal_config_data):
        minimal_config_data["simulation_phases"]["minimization"] = {
            "freeze_solute": False,
            "max_iterations": 500,
            "tolerance": 1.0,
        }
        cfg = SimulationConfig(**minimal_config_data)
        assert cfg.simulation_phases.minimization.freeze_solute is False
        assert cfg.simulation_phases.minimization.max_iterations == 500
        assert cfg.simulation_phases.minimization.tolerance == pytest.approx(1.0)

    def test_rejects_unknown_keys(self, minimal_config_data):
        minimal_config_data["simulation_phases"]["minimization"] = {"freeze_protein": True}
        with pytest.raises(ValidationError):
            SimulationConfig(**minimal_config_data)

    def test_does_not_change_build_config_hash(self, minimal_config_data):
        """Pre-built bundles must stay valid whether or not the block is present."""
        import copy

        from polyzymd.simulation.artifact_integrity import config_hash

        without = SimulationConfig(**copy.deepcopy(minimal_config_data))
        with_block = copy.deepcopy(minimal_config_data)
        with_block["simulation_phases"]["minimization"] = {"freeze_solute": False}
        with_ = SimulationConfig(**with_block)
        assert config_hash(without) == config_hash(with_)
        assert "minimization" not in without.model_dump(mode="json")["simulation_phases"]


class TestUnreadFields:
    """Keys kept only so old configs load warn once and stay out of shipped configs."""

    def test_an_unread_key_warns_once(self, minimal_config_data, monkeypatch, caplog):
        import copy

        from polyzymd.config import schema

        monkeypatch.setattr(schema, "_WARNED_UNREAD", set())
        data = copy.deepcopy(minimal_config_data)
        data["output"] = {"trajectory_format": "xtc", "save_checkpoint": False}
        with caplog.at_level(logging.WARNING, logger="polyzymd.config.schema"):
            SimulationConfig(**data)
            SimulationConfig(**copy.deepcopy(data))

        warnings = [r.getMessage() for r in caplog.records if "is not read" in r.getMessage()]
        assert warnings == [
            "output.save_checkpoint is not read: both engines always write checkpoints. "
            "Leave it out of new configs.",
            "output.trajectory_format is not read: OpenMM writes dcd and GROMACS writes xtc. "
            "Leave it out of new configs.",
        ]

    def test_a_config_without_unread_keys_does_not_warn(
        self, minimal_config_data, monkeypatch, caplog
    ):

        from polyzymd.config import schema

        monkeypatch.setattr(schema, "_WARNED_UNREAD", set())
        with caplog.at_level(logging.WARNING, logger="polyzymd.config.schema"):
            SimulationConfig(**minimal_config_data)

        assert "is not read" not in caplog.text

    def test_shipped_configs_give_no_unread_key(self):
        """Templates and examples (some are Jinja, so the text is searched) list no unread key."""
        import re

        from polyzymd.config.schema import OutputConfig

        root = Path(__file__).resolve().parents[2]
        shipped = [
            *(root / "src/polyzymd/templates").rglob("*.yaml"),
            *(root / "src/polyzymd/templates").rglob("*.jinja"),
            *(root / "examples").rglob("*.yaml"),
        ]
        keys = "|".join(OutputConfig.UNREAD_FIELDS)
        assert shipped
        for path in shipped:
            assert not re.search(rf"^\s*({keys}):", path.read_text(), re.M), path


class TestPolymerPackingSphereConfinement:
    """``polymers.packing.confine_to_sphere`` and its effect on the build hash."""

    @staticmethod
    def _polymer_block():
        return {
            **CACHED_POLYMER,
            "type_prefix": "SBMA-EGMA",
            "length": 5,
            "count": 10,
            "sdf_directory": "/tmp/test",
            "monomers": [
                {"label": "A", "probability": 1.0, "name": "SBMA", "smiles": "C=C"},
            ],
        }

    def test_default_is_true(self):
        from polyzymd.config.schema import PolymerPackingConfig

        assert PolymerPackingConfig().confine_to_sphere is True

    def test_can_be_disabled(self):
        from polyzymd.config.schema import PolymerPackingConfig

        assert PolymerPackingConfig(confine_to_sphere=False).confine_to_sphere is False

    def test_refuses_exclude_solute_bbox_and_names_the_sphere(self):
        from polyzymd.config.schema import PolymerPackingConfig

        with pytest.raises(
            ValidationError, match="'exclude_solute_bbox' was removed.*'confine_to_sphere'"
        ):
            PolymerPackingConfig(exclude_solute_bbox=True)

    def test_refuses_packing_box_vectors_and_names_the_paddings(self):
        from polyzymd.config.schema import PolymerPackingConfig

        with pytest.raises(
            ValidationError,
            match="'box_vectors' was removed.*'polymers.packing.padding'.*'solvent.box.padding'",
        ):
            PolymerPackingConfig(box_vectors=[8.0, 10.0, 12.0])

    def test_changes_the_build_hash_of_polymer_configs(self, minimal_config_data):
        """Polymer systems built before this change must be rebuilt."""
        import copy

        from polyzymd.simulation.artifact_integrity import config_hash

        base = copy.deepcopy(minimal_config_data)
        base["solutes"].append(self._polymer_block())
        default = SimulationConfig(**copy.deepcopy(base))

        disabled = copy.deepcopy(base)
        disabled["solutes"][-1]["packing"] = {"confine_to_sphere": False}
        assert config_hash(default) != config_hash(SimulationConfig(**disabled))

    def test_leaves_control_configs_untouched(self, minimal_config_data):
        """A config without a polymer solute never sees the new key."""
        import copy

        control = SimulationConfig(**copy.deepcopy(minimal_config_data))
        assert control.polymers is None
        assert "packing" not in str(control.model_dump(mode="json")["solutes"])

    def test_minimization_stays_out_of_the_hash(self, minimal_config_data):
        """The runtime-only minimization block must remain excluded."""
        import copy

        from polyzymd.simulation.artifact_integrity import config_hash

        base = copy.deepcopy(minimal_config_data)
        base["solutes"].append(self._polymer_block())
        without = SimulationConfig(**copy.deepcopy(base))
        with_block = copy.deepcopy(base)
        with_block["simulation_phases"]["minimization"] = {"freeze_solute": False}
        assert config_hash(without) == config_hash(SimulationConfig(**with_block))


SDS = "CCCCCCCCCCCCOS(=O)(=O)[O-]"


def _config_with_solvent(tmp_path: Path, **solvent) -> SimulationConfig:
    path = write_simulation_config(tmp_path / "c", scratch=tmp_path / "s")
    (tmp_path / "c" / "test.pdb").write_text("END\n")
    data = yaml.safe_load(path.read_text())
    if solvent:
        data["solvent"] = {"force_field": [SAGE], "water": {"model": "tip3p"}, **solvent}
    path.write_text(yaml.safe_dump(data))
    return SimulationConfig.from_yaml(path)


class TestCoSolventAmount:
    def test_a_count_is_a_third_way_to_give_the_amount(self, tmp_path: Path) -> None:
        """A co-solvent takes a number of molecules, or a concentration, but not both."""
        sds = {"name": "sds", "smiles": SDS, "count": 8, "charges": NAGL}
        config = _config_with_solvent(tmp_path, co_solvents=[sds])
        assert config.solvent.co_solvents[0].count == 8
        with pytest.raises(ValidationError, match="exactly one"):
            _config_with_solvent(tmp_path, co_solvents=[{**sds, "concentration": 0.1}])

    def test_custom_cosolvents_name_their_charges(self, tmp_path: Path) -> None:
        """A molecule PolyzyMD ships no charges for must say how it is charged."""
        with pytest.raises(ValidationError, match="needs charges"):
            _config_with_solvent(tmp_path, co_solvents=[{"name": "sds", "smiles": SDS, "count": 8}])
        config = _config_with_solvent(
            tmp_path,
            co_solvents=[{"name": "sds", "smiles": SDS, "count": 8, "charges": NAGL}],
        )
        assert config.solvent.co_solvents[0].charges.method == "nagl"


def test_checkpoint_interval_has_a_default_and_unknown_keys_are_refused(tmp_path: Path) -> None:
    """checkpoint_interval defaults to 60 s, and a key a section does not define is refused."""
    import yaml

    from tests._support.analysis_testkit import write_simulation_config

    path = write_simulation_config(tmp_path / "c", scratch=tmp_path / "s")
    (tmp_path / "c" / "test.pdb").write_text("END\n")
    data = yaml.safe_load(path.read_text())
    del data["simulation_phases"]["production"]["checkpoint_interval"]
    path.write_text(yaml.safe_dump(data))
    assert SimulationConfig.from_yaml(path).simulation_phases.production.checkpoint_interval == 60.0
    data["solvent"] = {
        "force_field": [SAGE],
        "co_solvents": [
            {"name": "x", "smiles": "CO", "concentration": 1.0, "bananas": 3, "charges": NAGL}
        ],
    }
    path.write_text(yaml.safe_dump(data))
    with pytest.raises(ValidationError, match="bananas"):
        SimulationConfig.from_yaml(path)


_CYSTINE_TEMPLATES = (
    Path(__file__).resolve().parents[2]
    / "examples"
    / "pdb_preparation"
    / "4cha"
    / "nterminal_cystine_substructure.json"
)


def _config_with_templates(tmp_path: Path, templates):
    """Load a config whose enzyme.custom_substructures_path is templates.json beside it."""
    import shutil

    import yaml

    from polyzymd.config.schema import SimulationConfig
    from tests._support.analysis_testkit import write_simulation_config

    path = write_simulation_config(tmp_path / "c", scratch=tmp_path / "s")
    (tmp_path / "c" / "test.pdb").write_text("END\n")
    if isinstance(templates, Path):
        shutil.copy(templates, tmp_path / "c" / "templates.json")
    else:
        (tmp_path / "c" / "templates.json").write_text(templates)
    data = yaml.safe_load(path.read_text())
    data["solutes"][0]["custom_substructures_path"] = "templates.json"
    path.write_text(yaml.safe_dump(data))
    return SimulationConfig.from_yaml(path)


class TestCustomSubstructures:
    def test_the_config_takes_the_file_relative_to_itself(self, tmp_path: Path) -> None:
        """enzyme.custom_substructures_path resolves against the config's folder, like pdb_path."""
        config = _config_with_templates(tmp_path, _CYSTINE_TEMPLATES)
        assert (
            config.enzyme.custom_substructures_path == (tmp_path / "c" / "templates.json").resolve()
        )

    def test_a_file_of_another_shape_is_refused(self, tmp_path: Path) -> None:
        """A templates file that does not map residue names to SMARTS and atom names is refused."""
        with pytest.raises(ValidationError, match="must map each residue name"):
            _config_with_templates(tmp_path, json.dumps({"NCYX": ["N", "CA"]}))


def test_openmm_runs_refuse_the_anisotropic_barostat_whatever_the_engine_key(
    tmp_path: Path,
) -> None:
    """A GROMACS config with barostat MCA loads, but running it on OpenMM is refused."""
    path = write_simulation_config(tmp_path / "c", scratch=tmp_path / "s")
    (tmp_path / "c" / "test.pdb").write_text("END\n")
    data = yaml.safe_load(path.read_text())
    data["engine"] = "gromacs"
    data["simulation_phases"]["production"].update(ensemble="NPT", barostat="MCA")
    path.write_text(yaml.safe_dump(data))
    config = SimulationConfig.from_yaml(path)
    config.require_engine_barostats("gromacs")
    with pytest.raises(ValueError, match="set engine: gromacs"):
        config.require_engine_barostats("openmm")


def test_box_shape_refuses_truncated_octahedron():
    """Only the box shapes the build can make are accepted."""
    from polyzymd.config.schema import BoxConfig

    with pytest.raises(ValidationError, match="'cube', 'rhombic_dodecahedron' or 'rectangular'"):
        BoxConfig(shape="truncated_octahedron")


@pytest.mark.parametrize("name", ["methylurea", "acetate", "sodium_dodecyl_sulfate", "proline"])
def test_default_cosolvent_residue_name_avoids_protein_nucleic_water_and_ion_names(
    minimal_config_data, name: str
) -> None:
    """A config without residue_name loads, and its derived name is not one a selection takes."""
    entry = {"name": name, "smiles": "CCO", "count": 1, "charges": NAGL}
    minimal_config_data["solvent"] = {
        "force_field": [SAGE],
        "water": {"model": "tip3p"},
        "co_solvents": [entry],
    }
    config = SimulationConfig(**minimal_config_data)
    config.require_buildable()

    from polyzymd.config.schema import reserved_residue_names

    (cosolvent,) = config.solvent.co_solvents
    assert len(cosolvent.residue_name) == 3
    assert cosolvent.residue_name not in reserved_residue_names()
    assert cosolvent.residue_name == CoSolventSpec(**entry).residue_name


def test_explicit_clashing_cosolvent_residue_name_loads_but_is_not_built(
    minimal_config_data,
) -> None:
    """A config that names a co-solvent GLY loads for analysis; validate and build refuse it."""
    minimal_config_data["solvent"] = {
        "force_field": [SAGE],
        "water": {"model": "tip3p"},
        "co_solvents": [
            {"name": "glycerol", "mole_fraction": 0.1, "residue_name": "GLY", "charges": PRESET}
        ],
    }
    config = SimulationConfig(**minimal_config_data)
    with pytest.raises(ValueError, match="residue_name"):
        config.require_buildable()


@pytest.mark.parametrize("model", ["spce", "tip4p", "tip4pew", "opc"])
def test_water_models_the_build_cannot_make_load_but_are_not_built(minimal_config_data, model):
    """Configs of existing runs with another water model load; a new build refuses them."""
    minimal_config_data["solvent"] = {"force_field": [SAGE], "water": {"model": model}}
    config = SimulationConfig(**minimal_config_data)
    with pytest.raises(ValueError, match="use model: tip3p for new systems"):
        config.require_buildable()


def test_opc3_water_is_built_with_its_own_file_after_the_solvent_force_field(
    minimal_config_data,
):
    from polyzymd.config.schema import water_force_fields

    minimal_config_data["solvent"] = {"force_field": [SAGE], "water": {"model": "opc3"}}
    config = SimulationConfig(**minimal_config_data)
    config.require_buildable(inputs=False)
    assert water_force_fields(config.solvent.force_field, config.solvent.water.model) == [
        SAGE,
        "opc3.offxml",
    ]
    assert water_force_fields([SAGE], "tip3p") == [SAGE]


def test_tip3p_configs_keep_their_build_hash() -> None:
    """Adding OPC3 leaves the identity of every TIP3P config as it was."""
    from polyzymd.config.loader import load_config
    from polyzymd.simulation.artifact_integrity import config_hash

    quickstart = Path(__file__).resolve().parents[2] / "examples" / "quickstart"
    assert config_hash(load_config(quickstart / "config.yaml")) == (
        "c5fb38361e015c2a96f105a976ce01f772d0b7411e14fd31fe88e59bd8248b89"
    )


_DISTANCE_RESTRAINT = {
    "type": "flat_bottom",
    "name": "substrate_active_site",
    "atom1": {"component": "TestEnzyme", "selection": "resid 76 and name OG"},
    "atom2": {"component": "TestEnzyme", "selection": "name C1"},
    "distance": 3.5,
}


def test_gromacs_refuses_enabled_distance_restraints(minimal_config_data):
    """GROMACS runs apply no distance restraints, so a build refuses an enabled one."""
    minimal_config_data["engine"] = "gromacs"
    minimal_config_data["restraints"] = [_DISTANCE_RESTRAINT]
    config = SimulationConfig(**minimal_config_data)
    with pytest.raises(ValueError, match="set engine: openmm"):
        config.require_buildable()
    minimal_config_data["restraints"] = [{**_DISTANCE_RESTRAINT, "enabled": False}]
    SimulationConfig(**minimal_config_data).require_buildable()
    minimal_config_data["engine"] = "openmm"
    minimal_config_data["restraints"] = [_DISTANCE_RESTRAINT]
    config = SimulationConfig(**minimal_config_data)
    config.require_buildable()
    with pytest.raises(ValueError, match="set engine: openmm"):
        config.require_buildable("gromacs")


def test_gromacs_refuses_position_restraints_on_groups_it_cannot_restrain(minimal_config_data):
    """GROMACS writes position restraints for protein, ligand and polymer groups only."""
    minimal_config_data["engine"] = "gromacs"
    stage = minimal_config_data["simulation_phases"]["equilibration_stages"][0]
    stage["position_restraints"] = [{"group": "protein_heavy"}]
    SimulationConfig(**minimal_config_data).require_buildable()
    stage["position_restraints"] = [{"group": "water_only"}]
    with pytest.raises(ValueError, match="water_only"):
        SimulationConfig(**minimal_config_data).require_buildable()


@pytest.mark.parametrize(
    ("stages", "fix"),
    [
        ([[("protein_heavy", 4184.0)], [("protein_heavy", 1000.0)]], "same force_constant"),
        ([[("protein_heavy", 4184.0)], [("protein_backbone", 4184.0)]], "same protein group"),
    ],
)
def test_gromacs_refuses_position_restraints_its_export_would_merge(
    minimal_config_data, stages, fix
):
    """GROMACS writes one block per group and one switch for all protein groups."""
    minimal_config_data["engine"] = "gromacs"
    first = minimal_config_data["simulation_phases"]["equilibration_stages"][0]
    minimal_config_data["simulation_phases"]["equilibration_stages"] = [
        {
            **first,
            "name": f"eq{i}",
            "position_restraints": [{"group": group, "force_constant": fc} for group, fc in stage],
        }
        for i, stage in enumerate(stages)
    ]
    config = SimulationConfig(**minimal_config_data)
    with pytest.raises(ValueError, match=fix):
        config.require_buildable()
    config.require_buildable("openmm")


@pytest.mark.parametrize("key", ["kcl_concentration", "mgcl2_concentration"])
def test_salts_the_build_does_not_add_load_but_are_not_built(minimal_config_data, key):
    """Configs of existing runs with KCl or MgCl2 load; a new build refuses them."""
    minimal_config_data["solvent"] = {
        "force_field": [SAGE],
        "water": {"model": "tip3p"},
        "ions": {key: 0.15},
    }
    config = SimulationConfig(**minimal_config_data)
    with pytest.raises(ValueError, match="use nacl_concentration"):
        config.require_buildable()
    minimal_config_data["solvent"] = {
        "force_field": [SAGE],
        "water": {"model": "tip3p"},
        "ions": {key: 0.0},
    }
    SimulationConfig(**minimal_config_data).require_buildable()


@pytest.mark.parametrize(
    ("path", "value", "message"),
    [
        (("simulation_phases", "production", "duration"), float("inf"), "finite"),
        (("thermodynamics", "temperature"), float("nan"), "finite"),
        (("thermodynamics", "temperature"), True, "must be a number, not true"),
        (("simulation_phases", "production", "samples"), False, "must be a number, not false"),
        (("output", "naming_template"), "{enzyme}_{foo}_run{replicate}", "unknown placeholders"),
        (("output", "naming_template"), "{enzyme}_{}", "unknown placeholders"),
    ],
)
def test_values_no_config_can_hold_are_refused_on_load(minimal_config_data, path, value, message):
    """Infinite numbers, true/false as numbers and unknown name placeholders are refused."""
    section = minimal_config_data
    for key in path[:-1]:
        section = section.setdefault(key, {})
    section[path[-1]] = value
    with pytest.raises(ValidationError, match=message):
        SimulationConfig(**minimal_config_data)


def _phase(data, where):
    phases = data["simulation_phases"]
    return phases["production"] if where == "production" else phases["equilibration_stages"][0]


@pytest.mark.parametrize(
    ("edit", "message"),
    [
        (lambda d: _phase(d, "production").update(ensemble="NVE"), "ensemble NVE is not run"),
        (lambda d: _phase(d, "eq").update(ensemble="NVE"), "ensemble NVE is not run"),
        (
            lambda d: _phase(d, "production").update(thermostat="NoseHoover"),
            "NoseHoover runs only with engine gromacs",
        ),
        (
            lambda d: _phase(d, "eq").update(thermostat="Andersen"),
            "Andersen runs only with engine gromacs",
        ),
        (lambda d: _phase(d, "production").update(samples=600000), "more than its 500000 steps"),
        (lambda d: _phase(d, "eq").update(duration=1e-7), "shorter than one 2 fs time step"),
        (
            lambda d: _phase(d, "eq").update(position_restraints=[{"group": "ligand_heavy"}]),
            "no substrate",
        ),
        (
            lambda d: _phase(d, "eq").update(position_restraints=[{"group": "polymer_heavy"}]),
            "no enabled polymers",
        ),
        (lambda d: d.update(output={"naming_template": "{enzyme}_x"}), "no {replicate}"),
        (
            lambda d: d.update(output={"naming_template": "{enzyme}/x_run{replicate}"}),
            "not a single folder name",
        ),
        (lambda d: _phase(d, "eq").update(name="a/b"), "used in a folder name"),
        (lambda d: d.update(openmm={"platform": "GPU"}), "not an OpenMM platform"),
        (lambda d: d.update(openmm={"precision": "dubble"}), "not an OpenMM precision"),
    ],
)
def test_settings_a_new_build_would_not_run_as_written_load_but_are_refused(
    minimal_config_data, edit, message
):
    """Old runs with these settings still load; validate and build refuse them."""
    edit(minimal_config_data)
    config = SimulationConfig(**minimal_config_data)
    with pytest.raises(ValueError, match=message):
        config.require_buildable()


def test_gromacs_runs_nose_hoover_and_refuses_bad_job_settings(minimal_config_data):
    """GROMACS runs NoseHoover; its memory and command prefix must suit the job script."""
    minimal_config_data["engine"] = "gromacs"
    minimal_config_data["simulation_phases"]["production"]["thermostat"] = "NoseHoover"
    SimulationConfig(**minimal_config_data).require_buildable()
    minimal_config_data["gromacs"] = {"memory": "lots"}
    with pytest.raises(ValueError, match="not a SLURM --mem value"):
        SimulationConfig(**minimal_config_data).require_buildable()
    minimal_config_data["gromacs"] = {"command_prefix": "singularity exec --bind $PWD img.sif"}
    with pytest.raises(ValueError, match="characters the job script refuses"):
        SimulationConfig(**minimal_config_data).require_buildable()


def test_new_openmm_builds_of_a_gromacs_config_refuse_the_anisotropic_barostat(
    minimal_config_data,
):
    """run/submit --engine openmm on a GROMACS MCA config are refused before the run."""
    minimal_config_data["engine"] = "gromacs"
    minimal_config_data["simulation_phases"]["production"]["barostat"] = "MCA"
    config = SimulationConfig(**minimal_config_data)
    config.require_buildable()
    with pytest.raises(ValueError, match="MCA"):
        config.require_buildable("openmm")


class TestIonicStrengthConfig:
    def test_ionic_strength_is_optional(self) -> None:
        """Without ionic_strength the salt is set by nacl_concentration, as before."""
        from polyzymd.config.schema import IonConfig

        assert IonConfig().ionic_strength is None
        assert IonConfig(ionic_strength=0.13).ionic_strength == 0.13

    def test_ionic_strength_and_nacl_concentration_are_exclusive(self) -> None:
        """One config cannot ask for both a salt concentration and an ionic strength."""
        from polyzymd.config.schema import IonConfig

        with pytest.raises(ValueError, match="ionic_strength"):
            IonConfig(ionic_strength=0.13, nacl_concentration=0.15)

    def test_ionic_strength_requires_neutralize(self) -> None:
        """Ionic strength sets the ions of a neutral box, so neutralize: false is refused."""
        from polyzymd.config.schema import IonConfig

        with pytest.raises(ValueError, match="neutralize"):
            IonConfig(ionic_strength=0.13, neutralize=False)

    def test_a_config_without_it_keeps_its_build_hash(self) -> None:
        """An unset ionic_strength is left out of the dump, so pre-built bundles stay valid."""
        from polyzymd.config.schema import IonConfig

        assert "ionic_strength" not in IonConfig().model_dump(mode="json")
        assert IonConfig(ionic_strength=0.13).model_dump(mode="json")["ionic_strength"] == 0.13


class TestPolymerSequence:
    """The `sequence` block of a polymer: modes, pinned positions and its errors."""

    @staticmethod
    def _polymer(sequence=None, length=9, **extra):
        from polyzymd.config.schema import PolymerSolute

        data = {
            "type": "polymer",
            "type_prefix": "TP",
            "generation_mode": "dynamic",
            "monomers": [
                {"label": "A", "name": "SBMA", "probability": 0.7, "smiles": "[*]CC([*])C"},
                {"label": "B", "name": "EGPMA", "probability": 0.3, "smiles": "[*]CC([*])CC"},
                {"label": "N", "name": "NHS", "probability": 0.0, "smiles": "[*]CC([*])CO"},
            ],
            "end_groups": {
                "head": [{"label": "H", "smiles": "[*][H]", "probability": 1.0}],
                "tail": [{"label": "H", "smiles": "[*][H]", "probability": 1.0}],
            },
            "length": length,
            "count": 2,
            "force_field": ["openff-2.3.0.offxml"],
            "charges": {"method": "nagl", "model": "openff-gnn-am1bcc-1.0.0.pt"},
            **extra,
        }
        if sequence is not None:
            data["sequence"] = sequence
        return PolymerSolute(**data)

    def test_without_sequence_nothing_is_pinned_and_the_dump_is_unchanged(self) -> None:
        polymer = self._polymer()
        assert polymer.sequence_pattern() is None
        assert "sequence" not in polymer.model_dump()

    def test_fixed_positions_count_the_whole_chain_and_take_names_or_labels(self) -> None:
        polymer = self._polymer({"fixed": {5: "NHS", 2: "B"}})
        assert polymer.sequence_pattern() == [None, "B", None, None, "N", None, None, None, None]

    def test_blocks_lay_out_runs_over_every_position(self) -> None:
        polymer = self._polymer(
            {"mode": "block", "blocks": [{"H": 1}, {"SBMA": 3}, {"N": 1}, {"A": 3}, {"H": 1}]}
        )
        assert polymer.sequence_pattern() == list("HAAANAAAH")

    def test_explicit_units(self) -> None:
        polymer = self._polymer({"mode": "explicit", "units": list("HAABNBAAH")})
        assert polymer.sequence_pattern() == list("HAABNBAAH")

    def test_a_cap_position_takes_a_monomer_only_when_a_cap_carries_its_label(self) -> None:
        caps = {
            "head": [{"label": "A", "smiles": "[*]C", "probability": 1.0}],
            "tail": [{"label": "H", "smiles": "[*][H]", "probability": 1.0}],
        }
        polymer = self._polymer({"fixed": {1: "SBMA"}}, end_groups=caps)
        assert polymer.sequence_pattern()[0] == "A"

    @pytest.mark.parametrize(
        ("sequence", "message"),
        [
            ({"mode": "block", "blocks": [{"A": 3}, {"N": 1}]}, "hold 4 positions but"),
            ({"mode": "explicit", "units": ["A"] * 8}, "list 8 positions but the chain has 9"),
            ({"fixed": {10: "N"}}, "position 10 is outside the chain's positions 1..9"),
            ({"fixed": {2: "PEG"}}, "unknown monomer 'PEG' at position 2"),
            ({"fixed": {1: "SBMA"}}, "position 1 is the head cap, so it takes one of the"),
            ({"fixed": {9: "N"}}, "position 9 is the tail cap"),
            ({"mode": "block"}, "mode block needs `blocks`"),
            ({"units": ["A"] * 9}, "`units` is for mode explicit"),
            ({"mode": "block", "blocks": [{"A": 3, "N": 4}]}, "each block is one"),
        ],
    )
    def test_errors_name_the_problem(self, sequence, message) -> None:
        with pytest.raises(ValidationError, match=re.escape(message)):
            self._polymer(sequence)


def test_the_mod_token_is_the_start_of_the_modification_identity(minimal_config_data) -> None:
    import copy

    from polyzymd.config.modifications import modification_identity
    from polyzymd.config.schema import SimulationConfig

    data = copy.deepcopy(minimal_config_data)
    data["solutes"][0]["mutations"] = [{"site": "A:G1", "to": "ALA"}]
    config = SimulationConfig(**data)
    token = modification_identity(config.enzyme)[:6]
    assert config.format_run_directory_name(1) == f"TestEnzyme-mod{token}_apo_none_1ns_300K_run1"


class TestRectangularBox:
    """A rectangular box with padding per axis, rotated onto the solute's principal axes."""

    def _config(self, data: dict, **box) -> SimulationConfig:
        data = copy.deepcopy(data)
        data["solvent"]["box"] = box
        return SimulationConfig.model_validate(data)

    def test_padding_per_axis_needs_a_rectangular_box(self, minimal_config_data) -> None:
        config = self._config(
            minimal_config_data, shape="rectangular", padding={"x": 1.0, "y": 1.1, "z": 2.0}
        )
        assert config.solvent.box.padding_xyz == (1.0, 1.1, 2.0)
        assert config.solvent.box.alignment == "principal_axes"
        with pytest.raises(ValidationError, match="padding per axis needs shape: rectangular"):
            self._config(minimal_config_data, padding={"x": 1.0, "y": 1.0, "z": 2.0})

    def test_alignment_is_only_for_a_rectangular_box(self, minimal_config_data) -> None:
        with pytest.raises(ValidationError, match="align: principal_axes is for shape"):
            self._config(minimal_config_data, shape="cube", align="principal_axes")
        config = self._config(minimal_config_data, shape="rectangular", padding=1.2, align="none")
        assert config.solvent.box.alignment == "none"
        assert config.solvent.box.padding_xyz == (1.2, 1.2, 1.2)

    def test_existing_boxes_dump_as_before(self, minimal_config_data) -> None:
        """A cube or a dodecahedron gains no key, so its build hash does not change."""
        for shape in ("cube", "rhombic_dodecahedron"):
            dumped = self._config(minimal_config_data, shape=shape, padding=1.2).model_dump(
                mode="json"
            )["solvent"]["box"]
            assert set(dumped) == {"padding", "shape", "target_density", "tolerance"}
            assert dumped["padding"] == 1.2

    def test_each_axis_needs_the_cutoff_plus_a_margin(self, minimal_config_data) -> None:
        """Sage and the ff14SB port cut van der Waals off at 0.9 nm, so 1.0 nm is the minimum."""
        thin = self._config(
            minimal_config_data, shape="rectangular", padding={"x": 1.0, "y": 0.8, "z": 1.5}
        )
        with pytest.raises(ValueError, match=r"y = 0.8 nm is below the 1 nm"):
            thin.require_buildable(inputs=False)
        self._config(
            minimal_config_data, shape="rectangular", padding={"x": 1.0, "y": 1.0, "z": 1.5}
        ).require_buildable(inputs=False)


def test_protein_charge_handlers_reads_installed_offxml_without_openff() -> None:
    """Installed SMIRNOFF force fields resolve without importing openff.toolkit."""
    import sys

    from polyzymd.config.schema import protein_charge_handlers

    protein_charge_handlers.cache_clear()
    before = "openff.toolkit" in sys.modules

    nagl_ff14, lib_ff14 = protein_charge_handlers(("ff14sb_off_impropers_0.0.4.offxml",))
    nagl_sage, lib_sage = protein_charge_handlers(("openff-2.2.1.offxml",))

    assert nagl_ff14 is None
    assert lib_ff14 is True
    assert nagl_sage is None
    assert lib_sage is False
    if not before:
        assert "openff.toolkit" not in sys.modules


def test_protein_charge_handlers_reads_local_nagl_offxml(tmp_path: Path) -> None:
    """A local .offxml file with NAGLCharges returns its model_file attribute."""
    from polyzymd.config.schema import protein_charge_handlers

    ff_path = tmp_path / "custom_rosemary.offxml"
    ff_path.write_text(
        '<?xml version="1.0" encoding="utf-8"?>\n'
        '<SMIRNOFF version="0.3" aromaticity_model="OEAroModel_MDL">\n'
        '  <NAGLCharges version="0.3" model_file="openff-gnn-am1bcc-1.0.0.pt"/>\n'
        "</SMIRNOFF>\n",
        encoding="utf-8",
    )
    protein_charge_handlers.cache_clear()
    nagl_model, library = protein_charge_handlers((str(ff_path),))
    assert nagl_model == "openff-gnn-am1bcc-1.0.0.pt"
    assert library is False
