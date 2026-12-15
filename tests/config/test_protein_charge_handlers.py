"""Tests for fast XML parsing in protein_charge_handlers()."""

from __future__ import annotations

import sys
from pathlib import Path

from polyzymd.config.schema import protein_charge_handlers


def test_protein_charge_handlers_reads_installed_offxml_without_openff() -> None:
    """Installed SMIRNOFF force fields resolve without importing openff.toolkit."""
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
