"""The unplaced-glycan mode: a glycan the caller could not place is drawn as not placed.

`alternative_placements` gives the other placements of the same glycans that are still open. The
panel must then state none of them: no residue is drawn as the site, and a backbone fragment is
searched for only when its m/z is the same under every placement. The tests are built on one small
peptide where the answer can be worked out by hand.

    T A P A T S A P K     Ser/Thr at 1, 5, 6; one HexNAc
    placement A: T1       placement B: T5

    c1..c4 hold the HexNAc under A and nothing under B  -> depend on the placement
    c5..c8 hold it under both                           -> the same under both
    z1..z4 (residues 6-9 at most) hold nothing in both  -> the same under both
    z5..z8 hold it under B and not under A              -> depend on the placement
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from spectrum_annotator_ddzby import FragmentCalculator, SpectrumAnnotator

PEPTIDE = "TAPATSAPK"
HEXNAC = 203.0794
ON_T1 = [{'position': 1, 'residue': 'T', 'mass': HEXNAC, 'name': 'HexNAc'}]
ON_T5 = [{'position': 5, 'residue': 'T', 'mass': HEXNAC, 'name': 'HexNAc'}]
CHARGE = 3


def _precursor_mz():
    return FragmentCalculator(PEPTIDE, ON_T1, CHARGE).precursor_mass / CHARGE + 1.007276


def _spectrum(extra_mz=()):
    """A quiet noise floor plus the peaks a test asks for (seeded: the fixture must not vary)."""
    rng = np.random.default_rng(7)
    mz = np.concatenate([rng.uniform(150, 1100, 300), np.asarray(extra_mz, float)])
    inten = np.concatenate([rng.uniform(1, 30, 300), np.full(len(extra_mz), 5000.0)])
    order = np.argsort(mz)
    return mz[order], inten[order]


def _annotator(mods=ON_T1, alternatives=None, activation="EThcD", extra_mz=(), **kw):
    mz, inten = _spectrum(extra_mz)
    return SpectrumAnnotator(peptide=PEPTIDE, modifications=mods, precursor_charge=CHARGE,
                             precursor_mz=_precursor_mz(), exp_mz=mz, exp_intensity=inten,
                             activation_type=activation, glycan_labels={m['position']: 'HexNAc' for m in mods},
                             alternative_placements=alternatives, sn_threshold=0.0, **kw)


def _numbers(annotator, ion_type):
    return {i.ion_number for i in annotator.theoretical_ions if i.ion_type == ion_type}


def test_without_alternatives_nothing_changes():
    plain = _annotator()
    assert plain.site_unplaced is False and plain.placement_dependent == []
    assert _numbers(plain, 'c') == set(range(1, 9)) and _numbers(plain, 'z') == set(range(1, 9))


def test_only_fragments_with_the_same_mass_under_every_placement_are_searched_for():
    a = _annotator(alternatives=[ON_T5])
    assert a.site_unplaced is True
    assert a.candidate_positions == [1, 5]
    assert _numbers(a, 'c') == {5, 6, 7, 8}
    assert _numbers(a, 'z') == {1, 2, 3, 4}
    dependent = set(a.placement_dependent)
    assert {('c', n) for n in (1, 2, 3, 4)} <= dependent
    assert {('z', n) for n in (5, 6, 7, 8)} <= dependent


def test_the_result_does_not_depend_on_which_placement_is_given_first():
    def kept(annotator):
        return {(i.ion_type, i.ion_number, i.charge, round(i.mz, 3))
                for i in annotator.theoretical_ions if i.ion_type in ('b', 'c', 'y', 'z')}
    assert kept(_annotator(ON_T1, [ON_T5])) == kept(_annotator(ON_T5, [ON_T1]))


def test_hcd_keeps_the_bare_fragments_and_drops_the_glycan_carrying_ones_that_depend():
    a = _annotator(alternatives=[ON_T5], activation="HCD")
    b_ions = [i for i in a.theoretical_ions if i.ion_type == 'b']
    # a bare b ion is expected under either placement (the glycan is lost in HCD), so every bond stays
    assert {i.ion_number for i in b_ions if not i.has_modification} >= {1, 2, 3, 4}
    # b1..b4 with the HexNAc exist only if it sits on T1: not searched for
    assert not [i for i in b_ions if i.has_modification and i.ion_number < 5]
    # b5..b8 carry it under both placements: kept
    assert {i.ion_number for i in b_ions if i.has_modification} == {5, 6, 7, 8}


def test_a_peak_that_would_decide_the_site_is_not_labelled_when_the_site_is_open():
    c2_with_hexnac = next(i.mz for i in _annotator().theoretical_ions
                          if i.ion_type == 'c' and i.ion_number == 2 and i.charge == 1 and not i.neutral_loss)
    placed = _annotator(extra_mz=[c2_with_hexnac])
    open_site = _annotator(alternatives=[ON_T5], extra_mz=[c2_with_hexnac])
    assert any(i.ion_type == 'c' and i.ion_number == 2 for i in placed.matched_ions)
    assert not any(i.ion_type == 'c' and i.ion_number == 2 for i in open_site.matched_ions)


def test_another_composition_is_refused_as_a_placement():
    two = [{'position': 5, 'residue': 'T', 'mass': 2 * HEXNAC, 'name': 'HexNAc(2)'}]
    with pytest.raises(ValueError, match='another composition'):
        _annotator(alternatives=[two])


def test_the_panel_states_no_site_and_carries_the_note():
    a = _annotator(alternatives=[ON_T5], site_note='c/z peaks for/against the search: 2/1')
    fig = a.plot()
    try:
        texts = [t for ax in fig.axes for t in ax.texts]
        words = ' | '.join(t.get_text() for t in texts)
        assert '+ HexNAc\nnot placed' in words
        assert 'Glycan not placed (candidates T1, T5)' in words
        assert 'c/z peaks for/against the search: 2/1' in words
        letters = [t for t in texts if t.get_text() in set(PEPTIDE) and len(t.get_text()) == 1]
        assert len(letters) == len(PEPTIDE)
        assert not [t for t in letters if t.get_fontweight() == 'bold']      # no residue shown as the site
        coloured = sorted(round(t.get_position()[0] + 0.5) for t in letters if t.get_color() != 'black')
        assert coloured == [1, 5]                                            # both candidates, alike
    finally:
        plt.close(fig)


def test_a_placed_glycan_is_still_drawn_bold_on_its_residue():
    fig = _annotator().plot()
    try:
        letters = [t for ax in fig.axes for t in ax.texts if len(t.get_text()) == 1 and t.get_text() in set(PEPTIDE)]
        assert sorted(round(t.get_position()[0] + 0.5) for t in letters if t.get_fontweight() == 'bold') == [1]
        assert 'not placed' not in ' '.join(t.get_text() for ax in fig.axes for t in ax.texts)
    finally:
        plt.close(fig)


# --------------------------------------------------------------------------------------------------
# show_placement_dependent: the placement-dependent peaks in one grey style (off by default)
# --------------------------------------------------------------------------------------------------
def _c2(mods):
    return next(i.mz for i in FragmentCalculator(PEPTIDE, mods, CHARGE).get_all_ions_flat(
        include_neutral_losses=False) if i.ion_type == 'c' and i.ion_number == 2 and i.charge == 1)


def test_the_grey_set_is_off_by_default():
    a = _annotator(alternatives=[ON_T5], extra_mz=[_c2(ON_T1)])
    assert a.placement_dependent_matches == [] and a.placement_dependent_chance is None


def test_grey_peaks_are_searched_under_every_placement_and_named_with_what_they_carry():
    # c2 holds the HexNAc when it sits on T1 and nothing when it sits on T5: both peaks are there
    a = _annotator(alternatives=[ON_T5], extra_mz=[_c2(ON_T1), _c2(ON_T5)],
                   show_placement_dependent=True)
    c2 = {d['label']: d for d in a.placement_dependent_matches
          if d['fragment'] == 'c2' and d['charge'] == 1}
    assert set(c2) == {'c2+N1', 'c2+0'}
    assert c2['c2+N1']['placements'] == ['T1'] and c2['c2+0']['placements'] == ['T5']
    assert abs(c2['c2+N1']['observed_mz'] - _c2(ON_T1)) < 0.01
    # the same answer whichever placement the caller named first
    b = _annotator(mods=ON_T5, alternatives=[ON_T1], extra_mz=[_c2(ON_T1), _c2(ON_T5)],
                   show_placement_dependent=True)
    assert ({(d['label'], tuple(d['placements'])) for d in a.placement_dependent_matches}
            == {(d['label'], tuple(d['placements'])) for d in b.placement_dependent_matches})


def test_the_grey_set_changes_nothing_the_panel_counts():
    peaks = [_c2(ON_T1), _c2(ON_T5)]
    off = _annotator(alternatives=[ON_T5], extra_mz=peaks)
    on = _annotator(alternatives=[ON_T5], extra_mz=peaks, show_placement_dependent=True)
    key = lambda a: sorted((i.ion_type, i.ion_number, i.charge, i.neutral_loss, round(i.exp_mz, 4))
                           for i in a.matched_ions)
    assert key(on) == key(off)
    assert on.false_match_rate == off.false_match_rate
    assert on._get_fragmentation_coverage() == off._get_fragmentation_coverage()
    assert not any(i.ion_type == 'c' and i.ion_number == 2 for i in on.matched_ions)


def test_the_chance_level_is_given_for_the_grey_set_alone():
    a = _annotator(alternatives=[ON_T5], extra_mz=[_c2(ON_T1)], show_placement_dependent=True)
    n, by_chance = a.placement_dependent_chance
    assert n == len(a.placement_dependent_matches) >= 1 and by_chance >= 0.0


def test_grey_labels_are_drawn_in_one_style_and_never_instead_of_a_coloured_one():
    a = _annotator(alternatives=[ON_T5], extra_mz=[_c2(ON_T1), _c2(ON_T5)],
                   show_placement_dependent=True, site_note='a note')
    fig = a.plot()
    try:
        texts = [t for ax in fig.axes for t in ax.texts]
        grey = [t for t in texts if t.get_color() == '#4D4D4D']
        assert {'c2+N1', 'c2+0'} <= {t.get_text() for t in grey}
        assert {t.get_fontweight() for t in grey} == {'normal'}             # one style, not bold
        words = ' | '.join(t.get_text() for t in texts)
        assert 'expected by chance' in words and 'dark grey' in words
        note = next(t for t in texts if t.get_text() == 'a note')           # on a line of its own
        assert note.get_position()[1] < 0.2
    finally:
        plt.close(fig)


def test_labels_already_placed_block_a_later_set():
    from spectrum_annotator_ddzby.annotator import resolve_peak_labels
    assert resolve_peak_labels([(500.0, 50.0, 'x')]) == [(500.0, 50.0, 'x', 0)]
    assert resolve_peak_labels([(500.0, 50.0, 'x')], blocked=[(505.0, 52.0)]) == []
    far = resolve_peak_labels([(500.0, 50.0, 'x')], blocked=[(600.0, 52.0)])
    assert far == [(500.0, 50.0, 'x', 0)]
