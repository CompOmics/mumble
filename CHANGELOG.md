# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- `metadata["candidate_type"]` and `metadata["candidate_name"]` on every PSM: the type of its
  candidate (`modification`, `substitution` or `extension`, joined with `+` for mixed
  combinations; `original` for the original PSM) and the names of its mass shifts.
- `metadata["mass_shift"]` and `metadata["unexplained_mass_shift"]` on original PSMs: the mass
  shift in Da, and `True` when the unmodified peptide fits at none of the `isotope_errors` and no
  candidate was generated.

### Changed
- `add_modified_psms` no longer returns a candidate whose peptidoform (charge included) is that of
  an input PSM of the same spectrum, such as a shorter input PSM extended to the sequence of
  another input PSM. Identical candidates of one spectrum are returned once: a real candidate
  before a decoy site, then the one derived from the best-ranked input PSM.
- A single modification at a peptide end (terminus or end residue) is no longer generated when an
  amino-acid combination (`aa_combinations`) on that side explains the same mass shift at the same
  isotope error, for example `[Carbamidomethyl]-PEPTIDE` when the protein has Gly before
  `PEPTIDE`. Only the extended peptide is returned, and the decoy sites of that modification
  follow the remaining real sites.
- An amino-acid substitution candidate is dropped when the original peptide or a modification
  candidate has the same residue masses (e.g. `Asn->Asp` and `N[Deamidated]`); the modification
  candidate is kept.

### Fixed
- Precursor masses were computed with the mass of a hydrogen atom instead of a proton, making
  every mass shift `charge` x 0.55 mDa too small. Matches near the `mass_error` boundary can change.
- Amino-acid combinations (`aa_combinations`) named like a Unimod modification (`GG`) were
  skipped. They are now named with a `+` prefix (`+GG`), so both explanations are generated.
- Amino-acid combinations were only checked against the first protein of a PSM. All proteins are
  now checked, and each extended PSM keeps only the proteins that contain its sequence.
- Decoy sites (`include_mumble_decoys`) are no longer generated for amino-acid substitutions
  (was a copy of the unmodified peptide flagged as decoy site). A substitution placed on a
  residue other than its source residue no longer yields a candidate.
- A decoy site with the same residue masses as a real candidate is no longer generated (e.g. a
  decoy on the first residue next to an allowed N-terminal site, which gives the same fragment
  ions as the real site).
- An amino-acid substitution with several source residues (`Xle->Val` on L and I) is applied to
  each of them (was only the last listed residue, so for example no Leu to Val candidates). The
  target residue no longer requires a substitution with that residue as source in the
  modification list.

### Documentation
- README section "Candidate types": the three candidate types and the order of preference
  between them (extension, modification, substitution) when they give the same or nearly the
  same fragment ions.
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
