import hashlib
import importlib
import importlib.resources
import itertools
import json
import logging
import os
import pickle
import tempfile
import warnings
from collections import namedtuple
from copy import deepcopy
from functools import cache
from pathlib import Path

import pandas as pd
import platformdirs
from psm_utils import PSM, Peptidoform, PSMList
from psm_utils.io import read_file, write_file
from psm_utils.utils import mz_to_mass
from pyteomics import proforma
from pyteomics.fasta import IndexedFASTA
from pyteomics.mass import std_aa_mass, unimod
from rich.pretty import pretty_repr
from rich.progress import BarColumn, Progress, SpinnerColumn, TextColumn, TimeElapsedColumn
from sqlalchemy import exc

# Add a logger
logger = logging.getLogger(__name__)

C13_SPACING = 1.0033548  # 13C - 12C mass difference (Da)
PROTON_MASS = 1.007276467  # (Da)
# Amino acid combinations (protein-level extensions) are named "+" + residues, e.g. "+GG",
# so they do not clash with Unimod names such as GG (ubiquitination remnant).
AA_ADDITION_PREFIX = "+"
# Version of the modification cache layout; part of the cache key
CACHE_FORMAT = 2

# suppress warnings from sqlalchemy
warnings.filterwarnings("ignore", category=exc.SAWarning, message=".*will copy column.*")


class PSMHandler:
    """Class that contains all information about the input file"""

    def __init__(self, config_file: str | None = None, **kwargs):
        """
        Initialize PSMHandler.

        Args:
            config_file (str, optional): Path to the JSON configuration file. Defaults to None.
            **kwargs: Additional configurations to override file-based settings.
        """
        self.config_loader = JSONConfigLoader(config_file) if config_file else None
        self.params = self._load_parameters(kwargs)

        # initialize modification seeker
        self.modification_handler = _ModificationHandler(
            mass_error=self.params["mass_error"],
            add_aa_combinations=self.params["aa_combinations"],
            fasta_file=self.params["fasta_file"],
            combination_length=self.params["combination_length"],
            modification_file=self.params["modification_file"],
            isotope_errors=self.params["isotope_errors"],
        )
        self.psm_file_name = None

    def _load_parameters(self, overrides: dict) -> dict:
        """
        Load configuration parameters from the JSON file and apply overrides.

        Args:
            overrides (dict): Dictionary of parameters to override.

        Returns:
            dict: Consolidated configuration parameters.
        """
        keys_with_defaults = {
            "mass_error": 0.02,
            "combination_length": 1,
            "aa_combinations": 0,
            "fasta_file": None,
            "psm_list": None,
            "output_file": None,
            "write_filetype": "tsv",
            "include_original_psm": False,
            "include_decoy_psm": False,
            "include_mumble_decoys": False,
            "psm_file_type": "infer",
            "modification_file": str(
                importlib.resources.files("mumble.package_data") / "default_ptm_list.tsv"
            ),
            "modification_mapping": {},
            "all_unimod_modifications": False,
            "isotope_errors": [0],
        }

        params = {
            key: overrides.get(
                key, self.config_loader.get(key, default) if self.config_loader else default
            )
            for key, default in keys_with_defaults.items()
        }
        if params["all_unimod_modifications"]:
            params["modification_file"] = False
        logger.info(f"Mumble config: {pretty_repr(params)}")

        return params

    @staticmethod
    def _find_mod_locations(peptidoform):
        """
        Find the locations of existing modifications in a peptide.

        Args:
            peptidoform (psm_utils.Peptidoform): Peptidoform object

        return:
            list: List of locations of existing modifications
        """
        locations = []

        if peptidoform.properties["n_term"] is not None:
            locations.append("N-term")

        if peptidoform.properties["c_term"] is not None:
            locations.append("C-term")

        for i, aa in enumerate(peptidoform.parsed_sequence):
            if aa[1] is not None:
                locations.append(i)

        return locations

    def _return_mass_shifted_peptidoform(
        self, modification_tuple_list, peptidoform
    ) -> Peptidoform:
        """
        Apply a list of modification tuples to a peptidoform.

        Args:
            modification_tuple_list (list of tuples): List of modification tuples containing local mass shifts.
            peptidoform (psm_utils.Peptidoform): Original peptidoform object to modify.

        Returns:
            list of psm_utils.Peptidoform: List of new peptidoform objects with applied modifications, or None if conflicting modifications exist.
        """

        new_peptidoforms = []
        new_peptidoform = deepcopy(peptidoform)

        existing_mod_locations = self._find_mod_locations(new_peptidoform)

        for modification_tuple in modification_tuple_list:

            new_peptidoform = deepcopy(peptidoform)
            for localised_mass_shift in modification_tuple.Localised_mass_shifts:
                loc, mod = localised_mass_shift
                if loc in existing_mod_locations:
                    return None
                else:
                    if loc == "N-term":
                        new_peptidoform.properties["n_term"] = [
                            self.cached_process_tag_tokens(mod)
                        ]
                    elif loc == "C-term":
                        new_peptidoform.properties["c_term"] = [
                            self.cached_process_tag_tokens(mod)
                        ]
                    elif loc == "prepeptide":
                        new_peptidoform.parsed_sequence = [
                            (aa, None) for aa in mod.removeprefix(AA_ADDITION_PREFIX)
                        ] + new_peptidoform.parsed_sequence

                    elif loc == "postpeptide":
                        new_peptidoform.parsed_sequence = new_peptidoform.parsed_sequence + [
                            (aa, None) for aa in mod.removeprefix(AA_ADDITION_PREFIX)
                        ]
                    else:
                        try:
                            aa = new_peptidoform.parsed_sequence[loc][0]
                        except IndexError:
                            logger.warning(f"IndexError for {peptidoform} at {loc} with {mod}")
                            raise IndexError("Localisation is not in peptide")

                        new_peptidoform.parsed_sequence[loc] = (
                            aa,
                            [self.cached_process_tag_tokens(mod)],
                        )
            new_peptidoforms.append(new_peptidoform)
        return new_peptidoforms

    @staticmethod
    def _create_new_psm(psm, new_peptidoform) -> PSM:
        """
        Create new psm with new peptidoform.

        Args:
            psm (psm_utils.PSM): PSM object
            new_peptidoform (psm_utils.Peptidoform): Peptidoform object

        return:
            psm_utils.PSM: PSM object
        """
        if new_peptidoform is None:
            return
        copy_psm = deepcopy(psm)
        copy_psm.peptidoform = new_peptidoform
        return copy_psm

    def _get_candidate_type(self, candidate) -> tuple[str, str]:
        """
        Classify a modification candidate.

        Args:
            candidate (Modification_candidate): Candidate from ``localize_mass_shift``

        return:
            tuple: Candidate type (``modification`` or ``extension``; the types of a
            combination joined with ``+``) and the names of its mass shifts,
            joined with ``,``. Extensions keep the ``+`` prefix of their residues.
        """
        types, names = set(), []
        for loc, mod in candidate.Localised_mass_shifts:
            types.add("extension" if loc in ("prepeptide", "postpeptide") else "modification")
            names.append(mod)
        return "+".join(sorted(types)), ",".join(names)

    @staticmethod
    def _residue_mass_profile(peptidoform):
        """
        Mass of each residue including its modifications, terminal modifications included.

        Args:
            peptidoform (psm_utils.Peptidoform): Peptidoform object

        return:
            tuple | None: Residue masses rounded to 0.1 mDa, or None for unknown residues or
            modifications without a mass.
        """
        try:
            masses = [
                std_aa_mass[aa] + sum(tag.mass for tag in mods or [])
                for aa, mods in peptidoform.parsed_sequence
            ]
            masses[0] += sum(tag.mass for tag in peptidoform.properties["n_term"] or [])
            masses[-1] += sum(tag.mass for tag in peptidoform.properties["c_term"] or [])
        except (KeyError, AttributeError, TypeError):
            return None
        return tuple(round(m, 4) for m in masses)

    def _merge_identical_candidates(self, psms) -> list:
        """
        Merge candidates that differ only in the name of their modifications.

        Candidates with the same modified positions and the same mass on every residue, such as
        GG and Dicarbamidomethyl on the same lysine, give identical fragment ions. Of each such
        group the candidate with the lowest Unimod accessions is kept, with the names of the
        whole group joined with ``/`` in ``metadata["candidate_name"]``. Candidates without a
        residue mass profile are kept as they are.

        Args:
            psms (list): Candidate PSMs of one spectrum.

        return:
            list: One PSM per group, in the order of the first candidate of each group.
        """
        unimod_ids = self.modification_handler.unimod_ids

        def accessions(psm):
            names = psm["metadata"]["candidate_name"]
            return tuple(unimod_ids.get(n, float("inf")) for n in names.split(",")), names

        groups = {}
        for i, psm in enumerate(psms):
            profile = self._residue_mass_profile(psm.peptidoform)
            key = (profile, self._modified_positions(psm.peptidoform)) if profile else ("", i)
            groups.setdefault(key, []).append(psm)
        merged = []
        for group in groups.values():
            kept = min(group, key=accessions)
            names = [kept["metadata"]["candidate_name"]]
            names += sorted({p["metadata"]["candidate_name"] for p in group} - set(names))
            kept["metadata"]["candidate_name"] = "/".join(names)
            merged.append(kept)
        return merged

    @staticmethod
    def _modified_positions(peptidoform) -> tuple:
        """Positions that carry a modification: residue indices, ``N-term`` and ``C-term``."""
        positions = [i for i, (_, mods) in enumerate(peptidoform.parsed_sequence) if mods]
        if peptidoform.properties["n_term"]:
            positions.append("N-term")
        if peptidoform.properties["c_term"]:
            positions.append("C-term")
        return tuple(positions)

    def _get_modified_peptidoforms(self, psm, include_original_psm=False) -> list:
        """
        Get modified peptidoforms derived from a single PSM.

        Args:
            psm (psm_utils.PSM): Original PSM object.
            include_original_psm (bool, optional): Whether to keep the original PSM alongside modified ones. Defaults to False.

        Returns:
            list: List of modified PSMs, or None if no modifications were applied.
        """
        modified_peptidoforms = []

        if include_original_psm:
            psm["metadata"]["original_psm"] = True
            # Isotope error at which the unmodified peptide explains the precursor, if any.
            original_isotope_error = self.modification_handler.get_original_isotope_error(psm)
            psm["metadata"]["isotope_error"] = str(original_isotope_error or 0)
            mass_shift = self.modification_handler._get_mass_shift(psm)
            psm["metadata"]["mass_shift"] = str(round(mass_shift, 6))
            psm["metadata"]["candidate_type"] = "original"
            psm["metadata"]["candidate_name"] = ""
            modified_peptidoforms.append(psm)

        include_mumble_decoys = self.params["include_mumble_decoys"]
        if include_mumble_decoys and include_original_psm:
            psm["metadata"]["mumble_decoy_site"] = False

        real, decoys = [], []
        modification_tuple_list = self.modification_handler.localize_mass_shift(
            psm, include_decoy_sites=include_mumble_decoys
        )
        if modification_tuple_list:
            new_proteoforms_list = self._return_mass_shifted_peptidoform(
                modification_tuple_list, psm.peptidoform
            )
            for candidate, new_proteoform in zip(modification_tuple_list, new_proteoforms_list):
                new_psm = self._create_new_psm(
                    psm,
                    new_proteoform,
                )
                if new_psm is not None and any(
                    loc in ("prepeptide", "postpeptide")
                    for loc, _ in candidate.Localised_mass_shifts
                ):
                    # The extended sequence may only occur in some of the original
                    # proteins, so the protein list is restricted to those proteins.
                    new_psm.protein_list = self.modification_handler.get_proteins_containing(
                        psm.protein_list, new_psm.peptidoform.sequence
                    )
                    if not new_psm.protein_list:
                        continue
                if new_psm is not None:
                    new_psm["metadata"]["original_psm"] = False
                    new_psm["metadata"]["isotope_error"] = str(
                        getattr(candidate, "isotope_error", 0)
                    )
                    candidate_type, candidate_name = self._get_candidate_type(candidate)
                    new_psm["metadata"]["candidate_type"] = candidate_type
                    new_psm["metadata"]["candidate_name"] = candidate_name
                    if include_mumble_decoys:
                        new_psm["metadata"]["mumble_decoy_site"] = candidate.decoy_site
                    if getattr(candidate, "decoy_site", False):
                        decoys.append(new_psm)
                    else:
                        real.append(new_psm)

        real = self._merge_identical_candidates(real)
        modified_peptidoforms.extend(real)
        # A decoy site with the same residue masses as a real candidate (e.g. residue 1 next to
        # an allowed N-terminal site) yields identical fragment ions and is not a decoy.
        profiles = {self._residue_mass_profile(p.peptidoform) for p in [psm, *real]}
        modified_peptidoforms.extend(
            p
            for p in self._merge_identical_candidates(decoys)
            if self._residue_mass_profile(p.peptidoform) not in profiles
        )

        if include_original_psm:
            # The original PSM is the only one returned when no candidate was found.
            psm["metadata"]["unexplained_mass_shift"] = (
                original_isotope_error is None and len(modified_peptidoforms) == 1
            )

        return modified_peptidoforms

    def get_modified_peptidoforms_list(self, psm, include_original_psm=False) -> PSMList:
        """
        Get modified peptidoforms derived from 1 PSM in a PSMList.

        Args:
            psm (psm_utils.PSM): PSM object
            include_original_psm (bool, optional): Keep the original PSM. Defaults to False.

        return:
            psm_utils.PSMList: PSMList object
        """
        modified_peptidoforms = self._get_modified_peptidoforms(
            psm, include_original_psm=include_original_psm
        )
        return PSMList(psm_list=modified_peptidoforms)

    def add_modified_psms(
        self,
        psm_list=None,
        psm_file_type=None,
        include_decoy_psm=None,
        include_original_psm=None,
    ) -> PSMList:
        """
        Add modified PSMs to a PSMList based on open modification searches.

        Args:
            psm_list (str, list, or PSMList): Path to a PSM file, list of PSMs, or a PSMList object.
            psm_file_type (str, optional): Type of PSM file to read, inferred automatically if not provided. Defaults to "infer".
            include_decoy_psm (bool, optional): Whether to generate decoys for the modified PSMs. Defaults to False.
            include_original_psm (bool, optional): Whether to keep the original unmodified PSMs. Defaults to False.

        Returns:
            psm_utils.PSMList: A new PSMList object containing the modified PSMs.
        """
        if psm_list is None:
            if psm_list := self.params["psm_list"]:
                pass
            else:
                raise ValueError("No PSM list provided")
        if include_decoy_psm is None:
            include_decoy_psm = self.params["include_decoy_psm"]
        if include_original_psm is None:
            include_original_psm = self.params["include_original_psm"]
        if psm_file_type is None:
            psm_file_type = self.params["psm_file_type"]

        logger.info(
            f"Adding modified PSMs to PSMlist {'WITH' if include_original_psm else 'WITHOUT'} originals, {'INCLUDING' if include_decoy_psm else 'EXCLUDING'} modfied decoys"
        )

        parsed_psm_list = self._parse_psm_list(
            psm_list, psm_file_type, self.params["modification_mapping"]
        )
        new_psm_list = []
        total_new_psms = 0
        mass_shifted_psms = 0

        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            BarColumn(),
            TextColumn("{task.completed}/{task.total} PSMs processed"),
            TimeElapsedColumn(),
            transient=False,
        ) as progress:

            task = progress.add_task("Processing PSMs...", total=len(parsed_psm_list))
            for psm in parsed_psm_list:
                if psm.is_decoy and not include_decoy_psm:
                    progress.update(task, advance=1)
                    continue
                new_psms = self._get_modified_peptidoforms(
                    psm, include_original_psm=include_original_psm
                )
                if new_psms:
                    mass_shifted_psms += 1
                    new_psm_list.extend(new_psms)
                progress.update(task, advance=1)

        n_before = len(new_psm_list)
        new_psm_list = self._drop_duplicate_candidates(new_psm_list, parsed_psm_list)
        logger.info(
            f"Dropped {n_before - len(new_psm_list)} candidates identical to an input PSM or to "
            "another candidate of the same spectrum"
        )
        total_new_psms = sum(not p["metadata"].get("original_psm") for p in new_psm_list)
        if total_new_psms != 0:
            logger.info(f"Added a total of {total_new_psms} on {mass_shifted_psms} different PSMs")
        else:
            logger.warning("No modified PSMs found, ensure open modification search was enabled")

        return PSMList(psm_list=new_psm_list)

    @staticmethod
    def _drop_duplicate_candidates(new_psms, input_psms) -> list:
        """
        Remove candidates that repeat a PSM of the same spectrum.

        A candidate is dropped when its peptidoform (charge included) is that of an input PSM of
        the same spectrum, for example a shorter input PSM extended to the sequence of another
        input PSM. Of identical candidates of one spectrum one is kept: a real candidate before a
        decoy site, then the candidate derived from the best-ranked input PSM. Targets and decoys
        are compared separately.

        Args:
            new_psms (list): PSMs from ``_get_modified_peptidoforms``, with or without the
                original PSMs.
            input_psms (iterable): The input PSMs.

        return:
            list: ``new_psms`` without the dropped candidates, in the same order.
        """

        def key(psm):
            return (psm.run, psm.collection, psm.spectrum_id, psm.is_decoy, str(psm.peptidoform))

        input_keys = {key(psm) for psm in input_psms}
        best = {}
        for i, psm in enumerate(new_psms):
            if psm["metadata"].get("original_psm"):
                continue
            k = key(psm)
            if k in input_keys:
                continue
            order = (
                bool(psm["metadata"].get("mumble_decoy_site", False)),
                psm.rank if psm.rank is not None else float("inf"),
                i,
            )
            if k not in best or order < best[k]:
                best[k] = order
        keep = {order[-1] for order in best.values()}
        return [
            psm
            for i, psm in enumerate(new_psms)
            if i in keep or psm["metadata"].get("original_psm")
        ]

    def _parse_psm_list(
        self, psm_list, psm_file_type="infer", modification_mapping=None
    ) -> PSMList:
        """
        Parse the psm list to get the peptidoform and protein information

        Args:
            psm_list (str, list, PSMList): Path to the psm file, list of PSMs or PSMList object
            psm_file_type (str, optional): Type of the input file to read with PSM_utlis.io.read_file. Defaults to "infer".

        return:
            psm_utils.PSMList: PSMList object
        """

        if type(psm_list) is PSMList:
            pass
        elif type(psm_list) is list:
            psm_list = PSMList(psm_list=psm_list)
        elif type(psm_list) is str:
            self.psm_file_name = Path(psm_list)
            psm_list = read_file(psm_list, filetype=psm_file_type)
            psm_list.rename_modifications(modification_mapping or {})
        elif type(psm_list) is not PSMList:
            raise TypeError("psm_list should be a path to a file or a PSMList object")

        return psm_list

    def write_modified_psm_list(self, psm_list, output_file=None, psm_file_type=None):
        """
        Write the modified PSM list to a file

        Args:
            psm_list (psm_utils.PSMList): PSMList object
            output_file (str, optional): Path to the output file. Defaults to None.
            psm_file_type (str, optional): Type of the output file to write with PSM_utlis.io.write_file. Defaults to "tsv".

        return:
            None
        """
        if not output_file:
            if output_file := self.params["output_file"]:
                pass

            elif self.psm_file_name:
                output_file = self.psm_file_name.stem + "_modified"

            elif not self.psm_file_name:
                logger.warning("No output file specified")
                output_file = "modified_psm_list"

        if not psm_file_type:
            psm_file_type = self.params["write_filetype"]

        logger.info(f"Writing modified PSM list to {output_file}")
        write_file(psm_list=psm_list, filename=output_file, filetype=psm_file_type)

    @staticmethod
    @cache
    def cached_process_tag_tokens(tag):
        """
        Process a tag token and cache the result.

        Args:
            tag (str): Tag token to process.

        Returns:
            str: Processed tag token.
        """
        return proforma.process_tag_tokens(tag)


class _ModificationHandler:
    """Class that handles modifications."""

    def __init__(
        self,
        mass_error=0.02,
        add_aa_combinations=0,
        fasta_file=None,
        combination_length=1,
        modification_file=None,
        isotope_errors=(0,),
    ) -> None:
        """
        Constructor of the class.

        Args:
            mass_error (float, optional): Mass error for the mass shift. Defaults to 0.02.
            add_aa_combinations (int, optional): Number of amino acid combinations to add as modification. Defaults to 0.
            fasta_file (str, optional): Path to the fasta file. Defaults to None.
            combination_length (int, optional): Maximum number of modifications per combination. All lower numbers will be included as well. Dfeaults to 1.
            isotope_errors (iterable of int, optional): Precursor isotope errors (number of 13C spacings) to consider when matching a mass shift. Defaults to (0,).
        """
        self.cache = _ModificationCache(
            combination_length=combination_length,
            modification_file=modification_file,
        )
        self.cache.load_cache()

        self.modification_df = self.cache.modification_df
        self.monoisotopic_masses = self.cache.monoisotopic_masses
        self.modifications_names = self.cache.modifications_names
        if len(self.modification_df["name"].unique()) == 0:
            raise ValueError(
                "No modifications found in the modification file. Please check fileformat."
            )
        logger.info(
            f'Including {len(self.modification_df["name"].unique())} unique modifications on {len(self.modification_df["name"])} sites'
        )

        if add_aa_combinations:
            if not fasta_file:
                raise ValueError("Fasta file is required to add amino acid combinations")
            self._add_amino_acid_combinations(add_aa_combinations)

        self.name_to_mass_residue_dict = self._get_name_to_mass_residue_dict()
        self.unimod_ids = {
            name: int(uid)
            for name, uid in zip(self.modification_df["name"], self.modification_df["unimod_id"])
            if pd.notna(uid)
        }

        self.mass_error = mass_error
        # Precursor isotope errors: for each k the shift minus k 13C spacings is also matched.
        self.isotope_errors = sorted(set(isotope_errors), key=abs)  # k = 0 first
        self.fasta_file = IndexedFASTA(fasta_file, label=r"^[\n]?>([\S]*)") if fasta_file else None

    def _get_name_to_mass_residue_dict(self):
        """
        Get dictionary with name as key and mass and residue as value

        return:
            dict: Dictionary with name as key and mass and residue as value
        """
        Modification = namedtuple("modification", ["mass", "residues", "restrictions"])

        return {
            row.name: Modification(row.monoisotopic_mass, row.residue, row.restriction)
            for row in self.modification_df.groupby(["monoisotopic_mass", "name"])
            .agg({"residue": list, "restriction": list})
            .reset_index()
            .itertuples()
        }  # TODO: used named tuple here

    def get_localisation(
        self, psm, modification_name, residue_list, restrictions
    ) -> list[namedtuple]:
        """
        Localise a given modification in a peptide

        Args:
            psm (psm_utils.PSM): PSM object
            modification_name (str): Name of the modification
            residue_list (list): List of residues
            restrictions (list): List of restrictions

            return:
                list: List of localised_mass_shift without duplicates, in the order of
                ``residue_list`` and, per residue, of position in the peptide
        """
        loc_list = []
        Localised_mass_shift = namedtuple("Localised_mass_shift", ["loc", "modification"])

        amino_acids_peptide = [x[0] for x in psm.peptidoform.parsed_sequence]

        for residue, restriction in zip(residue_list, restrictions):
            if (residue == "N-term") and (psm.peptidoform.properties["n_term"] is None):
                loc_list.append(Localised_mass_shift("N-term", modification_name))

            elif residue == "C-term" and (psm.peptidoform.properties["c_term"] is None):
                loc_list.append(Localised_mass_shift("C-term", modification_name))

            elif residue == "protein_level":
                loc_list.extend(
                    [
                        Localised_mass_shift(loc, mod)
                        for loc, mod in self.check_protein_level(psm, modification_name)
                    ]
                )
            elif restriction == "N-term" or restriction == "C-term":
                if (
                    restriction == "N-term"
                    and (psm.peptidoform.properties["n_term"] is None)
                    and (psm.peptidoform.parsed_sequence[0][0] == residue)
                ):
                    loc_list.append(Localised_mass_shift("N-term", modification_name))

                elif (
                    restriction == "C-term"
                    and (psm.peptidoform.properties["c_term"] is None)
                    and (psm.peptidoform.parsed_sequence[-1][0] == residue)
                ):
                    loc_list.append(Localised_mass_shift("C-term", modification_name))

                else:
                    continue

            elif residue in amino_acids_peptide:
                loc_list.extend(
                    [
                        Localised_mass_shift(i, modification_name)
                        for i, aa in enumerate(amino_acids_peptide)
                        if (aa == residue) and (psm.peptidoform.parsed_sequence[i][1] is None)
                    ]
                )

        # remove duplicate locations, keeping the first occurrence
        return list(dict.fromkeys(loc_list))

    @staticmethod
    def get_decoy_localisation(psm, modification_name, residue_list, n_sites) -> list:
        """
        Place a residue-specific modification on residues it cannot occupy.

        Used as within-spectrum negatives for site localisation. Returns at most ``n_sites``
        positions (the number of real candidate sites), evenly spread over the peptide, on
        unmodified residues that are not in ``residue_list``. Terminal and protein-level
        specificities are ignored; a modification without residue specificity gets no decoys.

        Args:
            psm (psm_utils.PSM): PSM object
            modification_name (str): Name of the modification
            residue_list (list): Residues the modification is allowed on
            n_sites (int): Number of real localisations, caps the number of decoy sites

        return:
            list: List of Localised_mass_shift on forbidden residues
        """
        Localised_mass_shift = namedtuple("Localised_mass_shift", ["loc", "modification"])
        allowed = {r for r in residue_list if len(r) == 1}
        if not allowed or n_sites == 0:
            return []
        forbidden = [
            i
            for i, (aa, mods) in enumerate(psm.peptidoform.parsed_sequence)
            if aa not in allowed and mods is None
        ]
        if len(forbidden) > n_sites:
            step = len(forbidden) / n_sites
            forbidden = [forbidden[int(k * step)] for k in range(n_sites)]
        return [Localised_mass_shift(i, modification_name) for i in forbidden]

    @staticmethod
    def _get_experimental_mass(psm) -> float:
        # psm_utils defaults to the mass of a hydrogen atom, not of a proton.
        return mz_to_mass(psm.precursor_mz, psm.get_precursor_charge(), adduct_mass=PROTON_MASS)

    @classmethod
    def _get_mass_shift(cls, psm) -> float:
        return cls._get_experimental_mass(psm) - psm.peptidoform.theoretical_mass

    def get_original_isotope_error(self, psm):
        """
        Isotope error at which the unmodified peptide explains the precursor mass.

        Args:
            psm (psm_utils.PSM): PSM object

        return:
            int | None: Smallest ``k`` in ``isotope_errors`` with the mass shift within
            ``mass_error`` of ``k`` 13C spacings, or None if the original does not fit.
        """
        mass_shift = self._get_mass_shift(psm)
        for k in self.isotope_errors:  # sorted by |k|
            if abs(mass_shift - k * C13_SPACING) <= self.mass_error:
                return k
        return None

    def localize_mass_shift(self, psm, include_decoy_sites=False) -> list[namedtuple]:
        """Give potential localisations of a mass shift in a peptide

        A single modification at a peptide end is not returned when an amino acid combination
        on that side explains the same mass shift at the same isotope error: extensions are
        preferred over modifications.

        Args:
            psm (psm_utils.PSM): PSM object
            include_decoy_sites (bool, optional): Also return candidates with single
                modifications placed on residues they cannot occupy, flagged
                ``decoy_site=True``. Defaults to False.

        return:
            list: List of Modification_candidate([localised_mass_shift], decoy_site)
        """
        mass_shift = self._get_mass_shift(psm)

        # Potential modifications per precursor isotope error: the observed shift minus k 13C
        # spacings, so a modification is found when a 13C peak was selected as the monoisotope.
        # If the unmodified peptide fits at one of the isotope errors, only k = 0 is searched.
        original_fits = self.get_original_isotope_error(psm) is not None
        isotope_errors = [0] if original_fits else self.isotope_errors
        potential_modifications = []  # (combination, isotope_error)
        for isotope_error in isotope_errors:
            try:
                indices = self._binary_range_search(
                    self.monoisotopic_masses,
                    mass_shift - isotope_error * C13_SPACING,
                    self.mass_error,
                )
            except KeyError:
                continue
            if indices:
                potential_modifications.extend(
                    (combination, isotope_error)
                    for combination in self.modifications_names[indices[0] : indices[1] + 1]
                )
        if not potential_modifications:
            return []

        Modification_candidate = namedtuple(
            "Modification_candidate",
            ["Localised_mass_shifts", "decoy_site", "isotope_error"],
            defaults=[False, 0],
        )

        # Unified cache for both individual modifications and combined localizations
        cache = {}

        def get_single_mod_localizations(mod_name, psm):
            if mod_name in cache:
                return cache[mod_name]

            residues = self.name_to_mass_residue_dict[mod_name].residues
            restrictions = self.name_to_mass_residue_dict[mod_name].restrictions
            localizations = self.get_localisation(psm, mod_name, residues, restrictions)
            cache[mod_name] = localizations
            return localizations

        def combine_localizations(loc_lists):
            # Create a hashable key for the cache
            cache_key = tuple(
                tuple(sorted((str(loc.loc), loc.modification) for loc in sublist))
                for sublist in loc_lists
            )

            if cache_key in cache:
                return cache[cache_key]

            result = []
            for combination in itertools.product(*loc_lists):
                positions = [loc.loc for loc in combination]
                if len(set(positions)) == len(positions):  # No overlap in positions
                    result.append(Modification_candidate(Localised_mass_shifts=list(combination)))

            cache[cache_key] = result
            return result

        # A modification at a peptide end with the mass of the residues next to the peptide in
        # the protein gives nearly the same fragment ions as the extension by those residues;
        # only the extension is kept.
        extension_sides = {
            (loc.loc, isotope_error)
            for combination, isotope_error in potential_modifications
            if len(combination) == 1 and combination[0].startswith(AA_ADDITION_PREFIX)
            for loc in get_single_mod_localizations(combination[0], psm)
        }
        last_residue = len(psm.peptidoform.parsed_sequence) - 1

        def drop_end_sites(localizations, isotope_error):
            ends = set()
            if ("prepeptide", isotope_error) in extension_sides:
                ends |= {"N-term", 0}
            if ("postpeptide", isotope_error) in extension_sides:
                ends |= {"C-term", last_residue}
            return [loc for loc in localizations if loc.loc not in ends]

        feasible_modifications_candidates = []
        for combination, isotope_error in potential_modifications:
            # Get localizations for each modification in the combination
            individual_localizations = [
                get_single_mod_localizations(mod, psm) for mod in combination
            ]
            if len(combination) == 1:
                individual_localizations = [
                    drop_end_sites(individual_localizations[0], isotope_error)
                ]

            # Combine localizations
            feasible_modifications_candidates.extend(
                candidate._replace(isotope_error=isotope_error)
                for candidate in combine_localizations(individual_localizations)
            )

            # Decoy sites: single modifications only, one decoy per real site.
            if include_decoy_sites and len(combination) == 1:
                mod = combination[0]
                decoys = self.get_decoy_localisation(
                    psm,
                    mod,
                    self.name_to_mass_residue_dict[mod].residues,
                    len(individual_localizations[0]),
                )
                feasible_modifications_candidates.extend(
                    Modification_candidate(
                        Localised_mass_shifts=[loc], decoy_site=True, isotope_error=isotope_error
                    )
                    for loc in decoys
                )

        return feasible_modifications_candidates if feasible_modifications_candidates else None

    @staticmethod
    def _binary_range_search(arr, target, error) -> tuple[int, int]:
        """
        Finds the indexes of values within a specified range in a sorted array.

        Args:
            arr (list of int/float): A sorted array in ascending order.
            target (int/float): The midpoint value defining the center of the range.
            error (int/float): The acceptable deviation from the target, defining the size of the range.

        Returns:
            tuple: A tuple containing the start and end indexes of the values that fall within the range
                [target - error, target + error]. If no values are found, returns an empty tuple.
        """
        if not arr:
            return ()

        def binary_left_index(arr, value) -> int:
            """
            Finds the index of the smallest element in a sorted array that is greater than or equal to a given value.
            """
            left, right = 0, len(arr) - 1
            while left <= right:
                mid = (left + right) // 2
                if arr[mid] >= value:
                    right = mid - 1
                else:
                    left = mid + 1
            return left

        def binary_right_index(arr, value) -> int:
            """
            Finds the index of the largest element in a sorted array that is less than or equal to a given value.
            """
            left, right = 0, len(arr) - 1
            while left <= right:
                mid = (left + right) // 2
                if arr[mid] <= value:
                    left = mid + 1
                else:
                    right = mid - 1
            return right

        lower_bound = target - error
        upper_bound = target + error

        left = binary_left_index(arr, lower_bound)
        right = binary_right_index(arr, upper_bound)

        # Check bounds and validity
        if left <= right and left < len(arr) and right >= 0:
            return (left, right)
        return ()

    def _add_amino_acid_combinations(self, number_of_aa=1):
        """
        Add amino acid masses to the modification dataframe

        Args:
            number_of_aa (int, optional): Number of amino acids to add. Defaults to 1.
        """
        aa_combinations = []
        for n in range(1, number_of_aa + 1):
            aa_combinations.extend(list(itertools.product("ACDEFGHIKLMNPQRSTVWY", repeat=n)))
        # Prefixed names keep combinations apart from Unimod names (e.g. "+GG" and GG), so
        # both explanations of the same mass shift are generated.
        aa_to_mass_dict = {
            AA_ADDITION_PREFIX + "".join(combo): sum([round(std_aa_mass[aa], 6) for aa in combo])
            for combo in aa_combinations
        }

        self.modification_df = pd.concat(
            [
                self.modification_df,
                pd.DataFrame(
                    {
                        "name": name,
                        "monoisotopic_mass": mass,
                        "classification": "AA addition",
                        "residue": "protein_level",
                        "restriction": "anywhere",
                    }
                    for name, mass in aa_to_mass_dict.items()
                ),
            ]
        )

        # Candidate lookup binary-searches monoisotopic_masses and the parallel
        # modifications_names, so the combinations are merged into those sorted lists.
        merged = sorted(
            list(zip(self.monoisotopic_masses, self.modifications_names))
            + [(mass, (name,)) for name, mass in aa_to_mass_dict.items()]
        )
        self.monoisotopic_masses = [mass for mass, _ in merged]
        self.modifications_names = [names for _, names in merged]

    def check_protein_level(self, psm, additional_aa):
        """
        Check if amino acid(s) precedes or follows a peptide in the protein sequence.

        Args:
            psm (psm_utils.PSM): PSM object
            additional_aa (str): Name of the amino acid combination, e.g. "+GG". The
                AA_ADDITION_PREFIX is optional.

        return:
            list: ("prepeptide" | "postpeptide", additional_aa) for each supported extension
        """

        # Do this for decoys? Then we should be able to reverese sequences and shuffled decoys will never work

        if psm.is_decoy:
            return []
        # All proteins of the PSM are checked. The proteins supporting an extension are
        # assigned per new PSM in PSMHandler._get_modified_peptidoforms.
        sequence = psm.peptidoform.sequence
        proteins = self.get_proteins_containing(psm.protein_list, sequence)

        residues = additional_aa.removeprefix(AA_ADDITION_PREFIX)

        found_additional_amino_acids = []
        if self.get_proteins_containing(proteins, residues + sequence):
            found_additional_amino_acids.append(("prepeptide", additional_aa))
        if self.get_proteins_containing(proteins, sequence + residues):
            found_additional_amino_acids.append(("postpeptide", additional_aa))

        return found_additional_amino_acids

    def get_proteins_containing(self, protein_list, sequence):
        """
        Get the proteins in protein_list whose sequence contains the given peptide sequence.

        Args:
            protein_list (list): List of protein accessions
            sequence (str): Peptide sequence

        return:
            list: Protein accessions that contain the sequence
        """
        proteins = []
        for protein in protein_list or []:
            try:
                if sequence in self._protein_record(protein).sequence:
                    proteins.append(protein)
            except KeyError:
                logger.debug(f"Protein {protein} not found in fasta file")
        return proteins

    def _protein_record(self, protein: str):
        """
        Record of one protein of the fasta file.

        A fasta file with a single entry is indexed under the whole header line, including the
        leading ``>``, so the accession is looked up with and without it.
        """
        try:
            return self.fasta_file[protein]
        except KeyError:
            return self.fasta_file[f">{protein}"]


class _ModificationCache:
    """Class that handles the cache for modifications."""

    def __init__(self, combination_length=1, modification_file=None) -> None:
        """
        Constructor of the class.

        Args:
            combination_length (int, optional): Maximum number of modifications per combination. All lower numbers will be included as well. Defaults to 1.
        """
        self.combination_length = combination_length
        self.modification_file_hash = (
            self._calculate_file_hash(modification_file) if modification_file else None
        )
        self.modification_inclusion_dict, self.filter_key = self._read_unimod_file(
            modification_file
        )
        self.monoisotopic_masses = []
        self.modifications_names = []
        self.modification_df = None

        key = hashlib.sha256(repr(self._cache_metadata()).encode()).hexdigest()[:16]
        self.cache_file = os.path.join(self._get_cache_dir(), f"modifications_cache_{key}.pkl")

    @classmethod
    def _remove_cache(cls):
        """
        Remove the modification cache files of all setups.
        """
        cache_dir = cls._get_cache_dir()
        cache_files = [
            f
            for f in os.listdir(cache_dir)
            if f.startswith("modifications_cache") and f.endswith(".pkl")
        ]
        for f in cache_files:
            os.remove(os.path.join(cache_dir, f))
        if cache_files:
            logger.info(f"Removed {len(cache_files)} modification cache file(s).")
        else:
            logger.warning("No modification cache files found.")

    def load_cache(self, force_reload=False):
        """
        Load the cache or generate it if it doesn't exist.

        Args:
            force_reload (bool, optional): If True, regenerate the cache even if it exists. Defaults to False.
        """
        self._load_or_generate_data(force_reload=force_reload)

    @classmethod
    def _get_cache_dir(cls):
        """
        Get the folder of the modification cache files.

        Each setup (mumble version, combination length and modification file) has its own cache
        file in this folder.

        return:
            str: path to the cache folder
        """
        cache_dir = platformdirs.user_cache_dir(appname="mumble")
        os.makedirs(cache_dir, exist_ok=True)
        return cache_dir

    @staticmethod
    def _calculate_file_hash(file_path: str) -> str:
        """
        Calculate the SHA-256 hash of a file.

        Args:
            file_path (str): Path to the file to hash.

        Returns:
            str: SHA-256 hash of the file.
        """
        sha256 = hashlib.sha256()
        with open(file_path, "rb") as f:
            for chunk in iter(lambda: f.read(4096), b""):
                sha256.update(chunk)
        return sha256.hexdigest()

    def _load_or_generate_data(self, force_reload: bool = False) -> None:
        """Load data from cache or generate and save it if cache doesn't exist."""
        if os.path.exists(self.cache_file) and not force_reload:
            logger.info("Checking cache")
            try:
                with open(self.cache_file, "rb") as f:
                    cache_data = pickle.load(f)
                metadata = cache_data["metadata"]
                modification_df = cache_data["modification_df"]
                monoisotopic_masses = cache_data["monoisotopic_masses"]
                modifications_names = cache_data["modifications_names"]
            except (
                OSError,
                EOFError,
                pickle.UnpicklingError,
                ImportError,
                AttributeError,
                TypeError,
                ValueError,
                IndexError,
                KeyError,
            ) as e:
                logger.info(f"Cache unreadable ({type(e).__name__}), regenerating")
                self._regenerate_and_save_cache()
                return
            if metadata != self._cache_metadata():
                logger.info("Cache does not match current configuration, regenerating")
                self._regenerate_and_save_cache()
                return
            logger.info("Using cached modification data")
            self.modification_df = modification_df
            self.monoisotopic_masses = monoisotopic_masses
            self.modifications_names = modifications_names
        else:
            self._regenerate_and_save_cache()

    def _cache_metadata(self) -> tuple:
        """Return the key that a cache file must match to be reused."""
        from mumble import __version__

        return (__version__, CACHE_FORMAT, self.combination_length, self.modification_file_hash)

    def get_unimod_database(self):
        """
        Read Unimod database to a DataFrame.

        Entries classified as isotopic label or amino acid substitution are skipped.
        """

        # Load Unimod database
        unimod_db = unimod.Unimod(
            "sqlite:///" + str(importlib.resources.files("mumble.package_data") / "unimod.db")
        )
        position_id_mapper = {
            2: "anywhere",
            3: "N-term",
            4: "C-term",
            5: "N-term",
            6: "C-term",
        }

        modifications = []
        for mod in unimod_db.mods:
            # Get modification name and ID
            name = mod.ex_code_name or mod.code_name
            unimod_id = mod.id

            # Filter based on custom inclusion dictionary
            if self.modification_inclusion_dict:
                key = unimod_id if self.filter_key == "unimod_id" else name
                if key not in self.modification_inclusion_dict:
                    continue

            # Default filtering for Unimod database
            elif mod.username_of_poster != "unimod" or any(
                term in name.lower() for term in ["xlink", "plex", "label"]
            ):
                continue

            monoisotopic_mass = mod.monoisotopic_mass

            for specificity in mod.specificities:
                classification = specificity.classification.classification

                # Skip based on classification
                if classification in ("Isotopic label", "AA substitution"):
                    continue

                position = specificity.position_id
                aa = specificity.amino_acid

                # Additional filtering based on inclusion dictionary
                if self.modification_inclusion_dict:
                    aa_list = self.modification_inclusion_dict.get(
                        unimod_id if self.filter_key == "unimod_id" else name
                    )
                    if aa_list and aa not in aa_list:
                        continue

                # Append modification details
                modifications.append(
                    {
                        "unimod_id": unimod_id,
                        "name": name,
                        "monoisotopic_mass": monoisotopic_mass,
                        "classification": classification,
                        "restriction": position_id_mapper.get(position, "unknown"),
                        "residue": aa,
                    }
                )

        # Create a DataFrame from the modifications
        self.modification_df = pd.DataFrame(
            modifications,
            columns=[
                "unimod_id",
                "name",
                "monoisotopic_mass",
                "classification",
                "restriction",
                "residue",
            ],
        )

    def _generate_modifications_combinations_lists(self, combination_length=1):
        """
        Generates all possible combinations of modifications and calculates their summed monoisotopic masses.
        This method creates unique combinations of modifications up to the specified combination length and calculates
        the total monoisotopic mass for each combination. The results are returned as two lists: one containing
        the summed monoisotopic masses and the other containing the corresponding modification combinations.
        The results are sorted by the summed monoisotopic masses in ascending order.

        Args:
        combination_length (int, optional): Maximum number of modifications per combination. All lower numbers will be included as well. Defaults to 1.

        Returns:
        tuple: A tuple containing two elements:
            - List[float]: A list of summed monoisotopic masses, sorted in ascending order.
            - List[tuple]: A list of tuples, where each tuple contains a combination of modification names
                        corresponding to the summed monoisotopic masses.
        """
        # Remove duplicates from the modification DataFrame
        modification_filtered_df = self.modification_df[
            ["name", "monoisotopic_mass"]
        ].drop_duplicates()
        mass_dict = dict(
            zip(modification_filtered_df["name"], modification_filtered_df["monoisotopic_mass"])
        )

        # Function to generate combinations
        def generate_combinations(items, length):
            if length == 0:
                yield ()
            elif length > 0:
                for i in range(len(items)):
                    for cc in generate_combinations(items[i:], length - 1):
                        yield (items[i],) + cc

        # Generate all unique combinations
        all_modifications = []
        all_masses = []
        unique_combinations = set()

        for r in range(1, combination_length + 1):
            for combo in generate_combinations(sorted(modification_filtered_df["name"]), r):
                if combo not in unique_combinations:
                    unique_combinations.add(combo)
                    all_modifications.append(combo)
                    all_masses.append(sum(mass_dict[mod] for mod in combo))

        # Sort the results by mass
        combined = sorted(zip(all_masses, all_modifications))

        if combined:
            monoisotopic_masses, modifications = zip(*combined)
            return list(monoisotopic_masses), list(modifications)
        else:
            return [], []

    def _write_cache(self, cache_data: dict) -> None:
        """
        Write the cache to a temporary file in the cache folder and move it into place.

        When the cache file is in use by another process (``PermissionError`` on Windows), a
        warning is logged and the existing cache file is kept. The temporary file is always removed.
        """
        fd, tmp_path = tempfile.mkstemp(dir=os.path.dirname(self.cache_file), suffix=".tmp")
        try:
            with os.fdopen(fd, "wb") as f:
                pickle.dump(cache_data, f)
            try:
                os.replace(tmp_path, self.cache_file)
            except PermissionError:
                logger.warning(f"{self.cache_file} is in use, modification cache not updated")
        finally:
            if os.path.exists(tmp_path):
                os.remove(tmp_path)

    def _regenerate_and_save_cache(self) -> None:
        """Regenerate data and save it to the cache."""
        logger.info("Generating new cache data")
        self.get_unimod_database()
        self.monoisotopic_masses, self.modifications_names = (
            self._generate_modifications_combinations_lists(self.combination_length)
        )
        logger.debug(
            f"New cache metadata: \ncombination length {self.combination_length}, \nmodification file hash {self.modification_file_hash}",
        )
        self._write_cache(
            {
                "metadata": self._cache_metadata(),
                "modification_df": self.modification_df,
                "monoisotopic_masses": self.monoisotopic_masses,
                "modifications_names": self.modifications_names,
            }
        )

    def _read_unimod_file(self, modification_file=None):
        """
        Read a list of modifications from a file.

        Args:
            modification_file (str, optional): Path to the modification file. Defaults to None.

        Returns:
            tuple: A tuple containing:
                - dict, None: Mapping from modification ID (str) to a list of amino acids (List[str]) where the modification can occur.
                - str, None: The column name used to generate the modification IDs.
        """

        if modification_file:
            df = pd.read_csv(modification_file, sep="\t")
            req_columns = ["unimod_id", "name"]
            for key in req_columns:
                if key in df.columns:
                    if "residue" in df.columns:
                        grouped = df.groupby([key]).agg({"residue": list}).reset_index()
                        return {row[key]: row["residue"] for _, row in grouped.iterrows()}, key
                    else:
                        return {row[key]: None for _, row in df.iterrows()}, key
            raise ValueError("Modification file should contain 'id' or 'name' column")
        else:
            return None, None


def remove_modification_cache():
    _ModificationCache._remove_cache()


class JSONConfigLoader:
    """Loads a single-level configuration from a JSON file."""

    def __init__(self, config_file: str):
        self.config = self._load_config(config_file)

    def _load_config(self, config_file: str):
        with open(config_file, "r") as f:
            return json.load(f)

    def get(self, key: str, default=None):
        """Retrieve a configuration value."""
        return self.config.get(key, default)
