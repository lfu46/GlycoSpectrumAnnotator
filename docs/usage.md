# Usage Guide

## Installation

```bash
pip install -e .
```

## Basic Usage

### Single Spectrum Annotation

```python
from glycospectrum import SpectrumAnnotator, parse_modifications_from_string
import pandas as pd

# Load spectrum
spectrum = pd.read_csv("spectrum.csv")

# Create annotator
annotator = SpectrumAnnotator(
    peptide="PEPTIDEK",
    modifications=parse_modifications_from_string("N-term(229.1629),5S(528.2859)"),
    precursor_charge=3,
    precursor_mz=500.0,
    exp_mz=spectrum['mz'].values,
    exp_intensity=spectrum['intensity'].values,
)

# Generate plot
fig = annotator.plot(output_path="annotated.pdf")
```

### Batch Processing

```python
from glycospectrum import annotate_spectra_batch

files, stats = annotate_spectra_batch(
    summary_file="summary.csv",
    spectra_dir="spectra/",
    output_dir="output/",
)
```

### A glycan that is not placed

When the spectrum does not show which Ser/Thr carries the glycan, pass the placements that are
still open as `alternative_placements` (each a full modification list, like `modifications`).
The panel then states none of them:

```python
on_t1 = [{'position': 1, 'residue': 'T', 'mass': 203.0794, 'name': 'HexNAc'}]
on_t5 = [{'position': 5, 'residue': 'T', 'mass': 203.0794, 'name': 'HexNAc'}]
annotator = SpectrumAnnotator(peptide='TAPATSAPK', modifications=on_t1,
                              alternative_placements=[on_t5],
                              site_note='c/z peaks for/against the search: 2/1',
                              activation_type='EThcD', ...)
```

- every candidate residue is underlined in the glycan colour and none is bold;
- the glycan is written once, to the right of the sequence, with "not placed";
- a b/c/y/z fragment is searched for and labelled only when its m/z is the same under every
  placement (`annotator.placement_dependent` lists the fragments left out). Y-type, oxonium and
  precursor ions are unchanged, and the unlabelled peaks stay visible;
- the second info line names the candidates and the number of fragments left out, then
  `site_note`.

A placement whose total mass differs from `modifications` raises `ValueError`: that is another
composition, not another placement. The annotator does not decide which placements are open;
the caller does.

## Configuration

See `config/default_config.yaml` for all available options.
