"""Regression tests for the N-glycan HCD fragment generators.

`generate_n_glycan_remainders` and `generate_n_glycan_bions` were promoted from
`nglyco_annotate_spectra` into the shared glycan_library (2026-07-06) so the
engine owns N-glycan fragment math alongside `generate_n_glycan_y_ions`. These
tests lock the composition-gating behavior that makes the ions trustworthy
(no NeuAc oxonium for asialo glycans, biosynthetically valid remainders).
"""
import pytest

from spectrum_annotator_ddzby import (
    generate_n_glycan_remainders,
    generate_n_glycan_bions,
)
from spectrum_annotator_ddzby.glycan_library import _classify_glycan_type_simple


HEXNAC = 203.0794
NEUAC = 291.0954


def test_classify_simple():
    assert _classify_glycan_type_simple({"HexNAc": 2, "Hex": 8}) == "high_mannose"
    assert _classify_glycan_type_simple({"HexNAc": 2, "Hex": 3}) == "paucimannose"
    assert _classify_glycan_type_simple({"HexNAc": 3, "Hex": 6}) == "hybrid"
    assert _classify_glycan_type_simple({"HexNAc": 4, "Hex": 5}) == "complex"
    assert _classify_glycan_type_simple({"HexNAc": 1, "Hex": 1}) == "unknown"


def test_remainders_have_y0_and_intact():
    rem = generate_n_glycan_remainders({"HexNAc": 2, "Hex": 8})
    assert rem[""] == 0.0                      # Y0 / bare peptide
    assert "intact" in rem                     # full glycan
    # reducing-end GlcNAc (Y1) at one HexNAc residue mass
    assert rem["+N"] == pytest.approx(HEXNAC, abs=1e-3)
    # no partial exceeds the intact mass
    assert max(rem.values()) == pytest.approx(rem["intact"], abs=1e-3)


def test_highmannose_mannose_ladder():
    rem = generate_n_glycan_remainders({"HexNAc": 2, "Hex": 8})
    # linear mannose tree: N2H4..N2H8 intermediates all present
    for h in range(4, 9):
        assert f"+N2H{h}" in rem


def test_bions_gate_on_sialic_acid():
    # asialo high-mannose must NOT produce a NeuAc oxonium
    asialo = generate_n_glycan_bions({"HexNAc": 2, "Hex": 8})
    assert "NeuAc" not in asialo
    # a sialylated complex glycan must produce NeuAc (292) and its -H2O (274)
    sialo = generate_n_glycan_bions({"HexNAc": 4, "Hex": 5, "NeuAc": 2})
    assert sialo["NeuAc"] == pytest.approx(NEUAC + 1.007276, abs=1e-3)
    assert "NeuAc-H2O" in sialo


def test_bions_lacdinac_gate():
    # LacdiNAc marker (HexNAc-HexNAc) only when extra HexNAc present (n_N >= 4)
    assert "HexNAc-HexNAc" in generate_n_glycan_bions({"HexNAc": 5, "Hex": 4})
    assert "HexNAc-HexNAc" not in generate_n_glycan_bions({"HexNAc": 3, "Hex": 5})


def test_bions_always_have_core():
    # every N-glycan carries the HexNAc + Hex core oxonium/disaccharide ions
    for comp in ({"HexNAc": 2, "Hex": 5}, {"HexNAc": 4, "Hex": 5, "NeuAc": 1}):
        ions = generate_n_glycan_bions(comp)
        assert "HexNAc" in ions and "Hex" in ions and "HexNAc-Hex" in ions


RESIDUE = {"HexNAc": 203.0794, "Hex": 162.0528, "Fuc": 146.0579, "NeuAc": 291.0954, "NeuGc": 307.0903}


def _mz_from_name(name):
    """What the label says: '-' joins residues, a leading digit counts them, '-H2O' is a water loss."""
    mass = 1.007276
    for part in name.split("-"):
        n = int(part[0]) if part[0].isdigit() else 1
        part = part.lstrip("0123456789")
        mass += -18.0106 * n if part == "H2O" else RESIDUE[part] * n
    return mass


@pytest.mark.parametrize("comp", [
    {"HexNAc": 2, "Hex": 8}, {"HexNAc": 4, "Hex": 5, "NeuAc": 1}, {"HexNAc": 5, "Hex": 6, "Fuc": 2, "NeuAc": 3},
    {"HexNAc": 4, "Hex": 5, "Fuc": 1, "NeuAc": 1, "NeuGc": 1}])
def test_every_bion_label_names_its_own_mass(comp):
    for name, mz in generate_n_glycan_bions(comp).items():
        if name != "HexNAc_138":                                  # a cross-ring fragment, no residue sum
            assert mz == pytest.approx(_mz_from_name(name), abs=2e-3), name


def test_454_is_sialyl_hexose_and_two_linked_neuac_give_583():
    """Shen 2021 (10.1038/s41592-021-01209-0) MOESM4, page 1: branch 6 draws 454.2 as NeuAc on Gal and
    branch 9 draws 583.2, 745.3 and 1239.4. 454 was labelled as a disialyl marker until 2026-12-26."""
    one = generate_n_glycan_bions({"HexNAc": 4, "Hex": 5, "NeuAc": 1})
    assert one["Hex-NeuAc"] == pytest.approx(454.156, abs=2e-3)
    assert not any("NeuAc-NeuAc" in n or "isialyl" in n for n in one)
    three = generate_n_glycan_bions({"HexNAc": 5, "Hex": 6, "NeuAc": 3})
    assert not any("isialyl" in n for n in three)
    for name, mz in (("NeuAc-NeuAc", 583.198), ("NeuAc-NeuAc-Hex", 745.251), ("3NeuAc-Hex-HexNAc", 1239.426)):
        assert three[name] == pytest.approx(mz, abs=2e-3)
