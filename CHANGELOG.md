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
  candidate was generated. The candidates of an original PSM carry its `mass_shift`.

### Changed
- The default modification list (`default_ptm_list.tsv`) includes 136 amino-acid substitutions
  (`exclude_mutations` turns them off), Lactylation, the residues C (Carbamidomethyl,
  Oxidation), M (Dioxidation) and K (Hex), and the C-terminal modifications Amidated, Methyl and
  Cation:Na. It no longer includes 98 reagent and probe modifications (biotin, organophosphate
  and labelling reagents, ubiquitin probes) or entries that are absent from the bundled Unimod
  database. Oxidation of M is not included; set it as a variable modification in the search.
- `add_modified_psms` no longer returns a candidate whose peptidoform (charge included) is that of
  an input PSM of the same spectrum. Identical candidates of one spectrum are returned once: a
  real candidate before a decoy site, then the one derived from the best-ranked input PSM.
- A single modification at a peptide end (terminus or end residue) is no longer generated when an
  amino-acid combination (`aa_combinations`) on that side explains the same mass shift at the same
  isotope error, for example `[Carbamidomethyl]-PEPTIDE` when the protein has Gly before
  `PEPTIDE`. The decoy sites of that modification follow the remaining real sites.
- An amino-acid substitution candidate is dropped when the original peptide or a modification
  candidate has the same residue masses (e.g. `Asn->Asp` and `N[Deamidated]`); the modification
  candidate is kept.

### Fixed
- The candidates of a PSM are returned in a fixed order: allowed residues in the order of the
  modification list, then position in the peptide.
- Precursor masses are computed with the mass of a proton (was a hydrogen atom, `charge` x
  0.55 mDa per mass shift). Matches near the `mass_error` boundary can change.
- Amino-acid combinations (`aa_combinations`) are named with a `+` prefix (`+GG`) and are
  generated next to a Unimod modification of the same name (`GG`) (were skipped).
- Amino-acid combinations are checked against all proteins of a PSM (was the first protein
  only), and each extended PSM keeps only the proteins that contain its sequence.
- Decoy sites (`include_mumble_decoys`) are no longer generated for amino-acid substitutions
  (was a copy of the unmodified peptide flagged as decoy site). A substitution placed on a
  residue other than its source residue no longer yields a candidate.
- A decoy site with the same residue masses as a real candidate is no longer generated (e.g. a
  decoy on the first residue next to an allowed N-terminal site).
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
