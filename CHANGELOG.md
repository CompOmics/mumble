# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- `metadata["candidate_type"]` and `metadata["candidate_name"]` on every PSM: the type of its
  candidate (`modification` or `extension`, joined with `+` for mixed combinations; `original`
  for the original PSM) and the names of its mass shifts, with extensions named `+` plus their
  residues (for example `+GG`).
- `metadata["mass_shift"]` and `metadata["unexplained_mass_shift"]` on original PSMs: the mass
  shift in Da, and `True` when the unmodified peptide fits at none of the `isotope_errors` and no
  candidate was generated. The candidates of an original PSM carry its `mass_shift`.

### Changed
- The default modification list (`default_ptm_list.tsv`) includes Lactylation, the residues C
  (Carbamidomethyl, Oxidation), M (Dioxidation) and K (Hex), and the C-terminal modifications
  Amidated, Methyl and Cation:Na. It no longer includes 98 reagent and probe modifications (biotin, organophosphate
  and labelling reagents, ubiquitin probes) or entries that are absent from the bundled Unimod
  database. Oxidation of M is not included; set it as a variable modification in the search.
- `add_modified_psms` no longer returns a candidate whose peptidoform (charge included) is that of
  an input PSM of the same spectrum. Identical candidates of one spectrum are returned once: a
  real candidate before a decoy site, then the one derived from the best-ranked input PSM.
- A single modification at a peptide end (terminus or end residue) is no longer generated when an
  amino-acid combination (`aa_combinations`) on that side explains the same mass shift at the same
  isotope error, for example `[Carbamidomethyl]-PEPTIDE` when the protein has Gly before
  `PEPTIDE`. The decoy sites of that modification follow the remaining real sites.
- Candidates of one spectrum with the same modified positions and the same mass on every residue,
  such as GG and Dicarbamidomethyl on the same lysine, are returned as one candidate. It carries
  the modification with the lowest Unimod accession; `metadata["candidate_name"]` lists the names
  of all merged candidates, joined with `/` (for example `GG/Dicarbamidomethyl`). Decoy sites are
  merged the same way. The modification cache is rebuilt once.

### Removed
- Amino-acid substitution candidates and the `exclude_mutations` option
  (`--exclude-mutations`). Unimod entries classified as `AA substitution` are not used, also
  when listed in a modification file.

### Fixed
- Proteins are found in a fasta file that holds a single entry; amino-acid combinations were
  not generated against it.
- The candidates of a PSM are returned in a fixed order: allowed residues in the order of the
  modification list, then position in the peptide.
- Precursor masses are computed with the mass of a proton (was a hydrogen atom, `charge` x
  0.55 mDa per mass shift). Matches near the `mass_error` boundary can change.
- Amino-acid combinations (`aa_combinations`) are named with a `+` prefix (`+GG`) and are
  generated next to a Unimod modification of the same name (`GG`) (were skipped).
- Amino-acid combinations are checked against all proteins of a PSM (was the first protein
  only), and each extended PSM keeps only the proteins that contain its sequence.
- A decoy site with the same residue masses as a real candidate is no longer generated (e.g. a
  decoy on the first residue next to an allowed N-terminal site).
- PSMs without a decoy label (`is_decoy` unset) are processed (raised a `TypeError`).
- Each setup (mumble version, `combination_length` and modification file) has its own
  modification cache file (was one shared file). `--clear-cache` removes the files of all
  setups.
- The modification cache is rebuilt when it is unreadable. It is written to a temporary file
  that replaces the cache when complete; when the cache file is in use by another process, a
  warning is logged and the existing file is kept.

### Documentation
- README section "Candidate types": the two candidate types and the preference for an
  extension over a modification when they give the same or nearly the same fragment ions.
- README sections "Use with MS²Rescore" and "Output" (metadata keys), the settings for a
  standalone run whose output is rescored, and corrected CLI input description.

## [0.4.0] - 2026-10-08

### Added
- `include_mumble_decoys` option (default `false`): for every single-modification candidate,
  also generate the same modification on residues it cannot occupy (one decoy site per real
  site, evenly spread over the peptide). Candidates are flagged in `metadata["mumble_decoy_site"]`
  (`True` for decoy sites, `False` for real candidates and, when kept, the original PSM). Intended
  as within-spectrum negatives for site-localisation models and false-localisation-rate estimates.
  Also available as `--include-mumble-decoys` on the command line.
- `isotope_errors` option (default `[0]`, CLI `--isotope-errors`): mass shifts are also matched
  after subtracting k 13C spacings for each listed isotope error k, so a modification is found
  when a 13C peak was selected as the monoisotopic precursor. Shifted lookups are skipped when the
  unmodified peptide already fits at one of the isotope errors. Every PSM gets
  `metadata["isotope_error"]`: the k of its candidate, or for the original PSM the k at which the
  unmodified peptide fits (`0` if it does not fit).

### Fixed
- Amino-acid combinations (`aa_combinations`) were never merged into the sorted mass lookup and
  could not be matched to any mass shift.
- An amino-acid combination named like a Unimod modification (`GG`) overwrote that modification.

## [0.3.0] - 2026-07-15

### Changed
- Cache directory now uses `platformdirs` (user cache location).
- `localize_mass_shift` caches per-modification results and shares them across combinations. Removed an unused recursive check.
- Bumped minimum `rustyms` version to 0.10.0.
- Marked the project as beta software in the README and package classifiers.
- Various small packaging and bug fixes (argument handling in `PSMHandler`, `.gitignore`, README clarifications).

[Unreleased]: https://github.com/CompOmics/mumble/compare/v0.4.0...HEAD
[0.4.0]: https://github.com/CompOmics/mumble/releases/tag/v0.4.0
[0.3.0]: https://github.com/CompOmics/mumble/releases/tag/v0.3.0
