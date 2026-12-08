# Mumble

**Finding the perfect unimod match for your mass shifted PSM**

> [!IMPORTANT]
> Mumble is under active development and should be considered **beta** software. It is usable
> and already improves identification rates on open-modification-search-style data, but
> occasional errors can still occur, especially on unusual input files or uncommon
> modifications. Results should be reviewed before downstream use, and issues can be reported on
> the [issue tracker](https://github.com/compomics/mumble/issues).

## Overview

Mumble proposes explanations for the precursor mass shift of PSMs from an open or
wide-tolerance search: Unimod modifications, amino acid substitutions and peptide extensions.
For every PSM it writes one candidate PSM per explanation and per site.

Mumble does not score the candidates or estimate a false discovery rate. Its output is a list
of candidates, not of identifications. Choosing the best candidate per spectrum and controlling
the FDR is done by rescoring, in most cases with MS²Rescore.

## Use with MS²Rescore

Mumble is built into [MS²Rescore](https://github.com/compomics/ms2rescore) as a PSM generator.
Install both with:

```bash
pip install --pre "ms2rescore[mumble]"
```

and add Mumble to the MS²Rescore configuration:

```toml
[ms2rescore.psm_generator.mumble]
mass_error = 0.02
include_mumble_decoys = true
isotope_errors = [0, 1]
```

MS²Rescore then:

- runs Mumble on all PSMs, decoys included, and keeps the original PSMs next to the candidates
  (`include_decoy_psm` and `include_original_psm` are always on);
- computes features for the original PSMs and the candidates and rescores them together;
- with `rank_sites`, reports per spectrum the best-supported candidate and its site, with a
  localisation status and confidence.

The Mumble metadata (see [Output](#output)) is kept in the MS²Rescore output as
`meta:<key>` columns. The
[MS²Rescore Mumble user guide](https://ms2rescore.readthedocs.io/en/latest/userguide/mumble/)
describes the full configuration, the output columns and the report.

## Features

- **PSM Modification**: Apply specific modifications to PSMs and generate modified PSM lists.
- **Mass Shift Localization**: Identify potential modifications in peptides by localizing mass shifts.
- **Flexible Input/Output**: Read PSMs from various file formats, modify them, and write the results to different output formats.
- **Customizable Modifications**: Supports the addition of amino acid combinations and handles custom modifications through the Unimod database.

## Candidate types

Mumble explains a mass shift with three types of candidates, recorded in
`metadata["candidate_type"]`:

- **extension**: the peptide extended by the residues next to it in the protein
  (`aa_combinations`, requires a `fasta_file`);
- **modification**: a Unimod modification placed on an allowed residue or terminus;
- **substitution**: an amino acid substitution. The default modification list includes them;
  `exclude_mutations` turns them off.

The order of preference between types is **extension, then modification, then
substitution**. In the following cases, two candidates of different types give the same or
nearly the same fragment ions, and only the preferred one is returned:

- A single modification at a peptide end (the terminus or the end residue) with the mass of
  the residues next to the peptide in the protein is not returned when the extension by those
  residues is. For example, `[Carbamidomethyl]-PEPTIDE` is dropped in favour of `GPEPTIDE`
  when the protein has Gly before `PEPTIDE`, because Carbamidomethyl and Gly have the same
  mass. Unimod modifications with an amino acid mass at a peptide end, such as GG (equal to
  Asn), are therefore reported as extensions when the protein has that residue there.
- A substitution with the same residue masses as the original peptide or as a modification
  candidate is not returned.

With `include_mumble_decoys`, the decoy sites of a modification follow its remaining real
sites.

## Installation

### Prerequisites

- Python 3.10 or higher
- pip (Python package installer)

### Required Libraries

Install the required Python library using the following command:

```bash
pip install mumble
```


## Usage

### Command-Line Interface (CLI) Usage

Mumble provides a command-line interface to modify PSMs based on mass shifts, as well as several parameters for customization. You can use the `mumble` command to interact with the tool.

#### Basic Command Syntax

To run the CLI, use the following command:

```bash
mumble [OPTIONS] INPUT_FILE
```

Where `INPUT_FILE` is the path to the input file containing the PSM data. It can also be given
with `--psm-list`.

For a standalone run whose output will be rescored, add `--include-original-psm` and
`--include-decoy-psm`, so that the original PSMs compete with their candidates and decoy PSMs
get candidates as well.

#### Parameters:

Here are the available options you can pass when running the command:

- **`--psm-list`**: Path to the input file containing the PSM data, if not given as `INPUT_FILE`.
- **`--modification-file`**: Path to a restriction list of modifications to use from Unimod. Defaults to `default_ptm_list.tsv` included with the package, which includes amino acid substitutions and leaves out Oxidation of M (set it as a variable modification in the search).
- **`--psm-file-type`**: Type of the input file to read with PSM_utils (e.g., `mzid`, `tsv`). Default is "infer".
- **`--aa-combinations`**: Maximum number of amino acids that can be added to the N- or C-terminus of the peptide, as found in the protein sequence. Requires a `fasta_file`. Default is `0`.
- **`--fasta-file`**: Path to a fasta file (for use with `aa_combinations`).
- **`--mass-error`**: Mass error for the mass shift, default is `0.02`.
- **`--output-file`**: Path to the output file to write modified PSMs.
- **`--write-filetype`**: Type of the output file to write with PSM_utils (e.g., `tsv`, `csv`). Default is `tsv`.
- **`--include-decoy-psm`**: Also generate candidates for decoy PSMs. Needed when the output is rescored with target-decoy FDR control.
- **`--include-mumble-decoys`**: Also place each single modification on residues it cannot occupy (one decoy site per real site). Decoy-site PSMs are flagged in `metadata["mumble_decoy_site"]` and serve as negatives for site-localisation models.
- **`--isotope-errors`**: Precursor isotope error (number of 13C spacings) to consider when matching a mass shift. Repeat the option for several values, e.g. `--isotope-errors 0 --isotope-errors 1`. Default is `0`. The assigned value is written to `metadata["isotope_error"]`.
- **`--include-original-psm`**: Flag to keep the original PSMs in the modified PSM list. Original PSMs and their candidates get the mass shift in Da of the original PSM in `metadata["mass_shift"]`, and original PSMs get `metadata["unexplained_mass_shift"]`, `True` when no candidate or isotope error explains it.
- **`--combination-length`**: Maximum number of modifications per combination. All lower numbers will be included as well. Default is `1`.
- **`--exclude-mutations`**: If set, no amino acid substitution candidates are generated (modifications with the Unimod classification 'AA substitution').
- **`--config-file`**: Path to a config file for additional configuration parameters (e.g., custom modification sets, advanced settings).
- **`--log-level`**: Set the logging level. Options: `DEBUG`, `INFO`, `WARNING`, `ERROR`, `CRITICAL`. Default is `INFO`.
- **`--clear-cache`**: Remove the modification cache file and exit early.
- **`--all-unimod-modifications`**: Use all available modifications from Unimod instead of a subset.

#### Examples:

1. **Generate candidates for a PSM file**:
```bash
mumble --psm-list "path/to/psm_file.mzid" --mass-error 0.02 --output-file "modified_psms.tsv"
```

2. **Modify a list of PSMs with custom configurations**:
```bash
mumble --psm-list "path/to/psm_file.mzid" --fasta-file "path/to/proteins.fasta" --aa-combinations 5 --config-file "path/to/config_file.json"
```

3. **Clear the cache and exit**:
```bash
mumble --clear-cache
```

4. **Using a custom modification file**:
```bash
mumble --psm-list "path/to/psm_file.mzid" --modification-file "path/to/custom_ptm_list.tsv"
```

#### Config file usage

You can also use a configuration file to specify options that will be loaded automatically when running the command. This allows you to store commonly used parameters without needing to pass them every time.

Example configuration file (`config_file.json`):

```json
{
    "mass_error": 0.05,
    "aa_combinations": 2,
    "psm_file_type": "mzid",
    "output_file": "output.tsv"
}
```

You can then specify the path to this file using the `--config-file` option:

```bash
mumble --config-file "path/to/config_file.json"
```

### Python API 
Here's a quick example of how to use the PSM Modification Handler through the python API for single PSMs:

```python
>>> from mumble import PSMHandler
>>> from psm_utils import PSM

>>> # Initialize the PSMHandler
>>> psm_handler = PSMHandler(aa_combinations=0, fasta_file=None, mass_error=0.02)

>>> # Create a minimal PSM to generate modified version from
>>> psm = PSM(
...     peptidoform="ARTHR/3",
...     precursor_mz=228.129628 # Required information
... )
>>> # Generate proteoforms for given PSM with a certain MZ
>>> modified_proteoforms = psm_handler.get_modified_peptidoforms_list(psm, include_original_psm=False)


>>> # Write the modified PSM list to a file
>>> psm_handler.write_modified_psm_list(modified_proteoforms, output_file="modified_proteoforms.tsv", psm_file_type="tsv")

>>> print(modified_proteoforms)
# [
#     PSM(
#         peptidoform="[Acetyl]-ARTHR/3"
#         precursor_mz=228.129628
#     )
# ]
```
Here's a quick example of how to use the PSM Modification Handler through the python API for PSM lists:
```python
>>> # Add modified PSMs, reading directly from a PSM file
>>> # (add_modified_psms also accepts a list of PSM objects or a PSMList)
>>> modified_psm_list = psm_handler.add_modified_psms(
...     "path/to/psm_file.mzid",
...     psm_file_type="mzid",
...     include_decoy_psm=False,
...     include_original_psm=True,
... )

>>> # Write the modified PSM list to a file
>>> psm_handler.write_modified_psm_list(modified_psm_list, output_file="modified_psms.tsv", psm_file_type="tsv")
```
For more information on PSM objects and PSM lists visit [psm_utils](https://github.com/compomics/psm_utils)

## Output

The output contains one row per candidate, and with `include_original_psm` also the original
PSMs. Each candidate keeps the spectrum, score and other fields of the PSM it was generated
from; its `peptidoform` (and `protein_list` for extensions) is the candidate. Mumble adds these
keys to the PSM metadata, written as `meta:<key>` columns in a TSV file:

| Key | Description |
|---|---|
| `original_psm` | `True` for an original PSM, `False` for a candidate. |
| `candidate_type` | `original`, `modification`, `substitution` or `extension`; joined with `+` for a combination of types. |
| `candidate_name` | Names of the mass shifts of the candidate (empty for an original PSM). Extensions are named with a `+` prefix, such as `+GG`. |
| `isotope_error` | Isotope error at which the candidate explains the precursor mass. For an original PSM, the isotope error at which the unmodified peptide fits (`0` if it does not fit). |
| `mass_shift` | With `include_original_psm`: the mass shift in Da between the precursor and the unmodified peptide of the original PSM, on the original PSM and its candidates. |
| `unexplained_mass_shift` | Original PSMs only: `True` when the unmodified peptide fits at none of the `isotope_errors` and no candidate was generated. |
| `mumble_decoy_site` | With `include_mumble_decoys` only: `True` for a decoy site, `False` for a real candidate or an original PSM. |

## Testing

The project includes unit tests using `pytest` to ensure code reliability.

### Running Tests

To run the tests, simply use the following command:

```bash
pytest
```

### Contributing


Contributions are welcome! Please follow these steps:

1. Fork the repository.
2. Create a new branch (`git checkout -b feature/your-feature-name`).
3. Commit your changes (`git commit -m 'Add some feature'`).
4. Push to the branch (`git push origin feature/your-feature-name`).
5. Open a pull request.

## License

This project is licensed under the Apache License 2.0 - see the [LICENSE](LICENSE) file for details.

## Acknowledgments

- **PSMUtils**: For providing core utilities for PSM handling. ([psm_utils](https://github.com/compomics/psm_utils))
- **Pyteomics**: For offering tools to handle mass spectrometry data. ([pyteomics](https://github.com/levitsky/pyteomics))

