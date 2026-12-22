import os
from collections import namedtuple
from pathlib import Path
from unittest.mock import MagicMock

import pandas as pd
import pytest
from psm_utils import PSM, Peptidoform, PSMList
from psm_utils.io import read_file
from pyteomics import proforma
from pyteomics.fasta import IndexedFASTA
from pyteomics.mass import std_aa_mass

from mumble import __version__
from mumble.mumble import (
    C13_SPACING,
    PROTON_MASS,
    PSMHandler,
    _ModificationCache,
    _ModificationHandler,
)

# Define named tuples globally
Localised_mass_shift = namedtuple("Localised_mass_shift", ["loc", "modification"])
Modification_candidate = namedtuple("Modification_candidate", ["Localised_mass_shifts"])


class TestPSMHandler:

    @pytest.fixture
    def setup_psmhandler(self):
        # Fixture for setting up PSMHandler with mocked dependencies
        psm = PSM(
            peptidoform="ART[Deoxy]HR",
            spectrum_id="some_spectrum",
            is_decoy=False,
            protein_list=["some_protein"],
        )

        mod_handler = MagicMock(spec=_ModificationHandler)
        mod_handler.unimod_ids = {}
        psm_handler = PSMHandler(aa_combinations=0, fasta_file=None, mass_error=0.02)
        psm_handler.modification_handler = mod_handler

        return psm_handler, mod_handler, psm

    @pytest.fixture
    def setup_psm(self):
        psm = PSM(
            peptidoform="VTFTETPENGSKW/2",
            spectrum_id="some_spectrum",
            is_decoy=False,
            protein_list=["some_protein"],
            precursor_mz="748.8581250320699",
        )

        return psm

    def test_find_mod_locations(self, setup_psmhandler):
        psm_handler, _, _ = setup_psmhandler

        peptidoform = MagicMock()
        peptidoform.properties = {"n_term": "some_mod", "c_term": None}
        peptidoform.parsed_sequence = [
            ("A", None),
            ("C", "mod1"),
            ("D", None),
            ("E", None),
            ("F", "mod2"),
        ]

        locations = psm_handler._find_mod_locations(peptidoform)
        assert locations == ["N-term", 1, 4]

    def test_return_mass_shifted_peptidoform(self, setup_psmhandler):
        psm_handler, _, psm = setup_psmhandler

        new_peptidoform_1_list = psm_handler._return_mass_shifted_peptidoform(
            [
                Modification_candidate(
                    Localised_mass_shifts=[
                        Localised_mass_shift(loc="C-term", modification="Ahx2+Hsl")
                    ]
                )
            ],
            psm.peptidoform,
        )

        assert new_peptidoform_1_list is not None
        assert new_peptidoform_1_list[0].properties["c_term"] == [
            proforma.process_tag_tokens("Ahx2+Hsl")
        ]

    def test_create_new_psm(self, setup_psmhandler):
        psm_handler, _, psm = setup_psmhandler

        new_peptidoform = "ARTAR"
        new_psm = psm_handler._create_new_psm(psm, new_peptidoform)

        assert new_psm is not None
        assert new_psm.peptidoform == new_peptidoform

    def test_get_modified_peptidoforms(self, setup_psmhandler):
        psm_handler, mod_handler, psm = setup_psmhandler

        # test 2 seprate Modification_candidate
        mod_handler.localize_mass_shift.return_value = [
            Modification_candidate(
                Localised_mass_shifts=[Localised_mass_shift("N-term", "Acetyl")]
            )
        ]
        new_psms = psm_handler._get_modified_peptidoforms(psm, include_original_psm=True)

        assert isinstance(new_psms, list)
        assert len(new_psms) == 2
        assert new_psms[1].peptidoform.properties["n_term"] == ["Acetyl"]
        assert new_psms[0] == psm

        # test 2 seprate Modification_candidate
        mod_handler.localize_mass_shift.return_value = [
            Modification_candidate(Localised_mass_shifts=[Localised_mass_shift(1, "Carbamyl")]),
            Modification_candidate(Localised_mass_shifts=[Localised_mass_shift(4, "Carbamyl")]),
        ]
        new_psms = psm_handler._get_modified_peptidoforms(psm, include_original_psm=False)

        assert isinstance(new_psms, list)
        assert len(new_psms) == 2
        assert new_psms[0].peptidoform == Peptidoform("AR[Carbamyl]T[Deoxy]HR")
        assert new_psms[1].peptidoform == Peptidoform("ART[Deoxy]HR[Carbamyl]")

        # test combination of Localised_mass_shift inside 1 Modification_candidate
        mod_handler.localize_mass_shift.return_value = [
            Modification_candidate(
                Localised_mass_shifts=[
                    Localised_mass_shift(1, "Carbamyl"),
                    Localised_mass_shift(4, "Carbamyl"),
                ]
            )
        ]
        new_psms = psm_handler._get_modified_peptidoforms(psm, include_original_psm=False)

        assert isinstance(new_psms, list)
        assert len(new_psms) == 1  # 1 combined psm expected
        assert new_psms[0].peptidoform == Peptidoform(
            "AR[Carbamyl]T[Deoxy]HR[Carbamyl]"
        )  # combination of mods

    def test_add_modified_psms(self, setup_psmhandler):
        psm_handler, mod_handler, psm = setup_psmhandler

        psm_list = [psm]
        mod_handler.localize_mass_shift.return_value = [
            Modification_candidate(Localised_mass_shifts=[Localised_mass_shift("N-term", "mod1")])
        ]
        new_psm_list = psm_handler.add_modified_psms(psm_list, include_original_psm=True)

        assert isinstance(new_psm_list, PSMList)
        assert len(new_psm_list) > 1

    def test_tool_combination_length_1(self, setup_psm):

        psm_handler = PSMHandler(combination_length=1, all_unimod_modifications=True)

        # retrigger get_unimod_database
        psm_handler.modification_handler.cache.load_cache(force_reload=True)
        psm = setup_psm

        result_psm_list = psm_handler.get_modified_peptidoforms_list(psm)

        # order of PSMs/peptidoforms doesn't matter
        expected_Peptidoforms = frozenset([Peptidoform("VTFTETPEN[Deamidated]GSKW/2")])
        result_Peptidoforms = frozenset(psm.peptidoform for psm in result_psm_list)

        # original psm should not be returned by default
        assert psm not in result_psm_list

        assert result_Peptidoforms == expected_Peptidoforms

    def test_tool_combination_length_2(self, setup_psm):

        psm_handler = PSMHandler(combination_length=2, all_unimod_modifications=True)

        # retrigger get_unimod_database
        psm_handler.modification_handler.cache._load_or_generate_data(force_reload=True)

        psm = setup_psm
        result_psm_list = psm_handler.get_modified_peptidoforms_list(psm)
        result_peptidoforms = [result_psm.peptidoform for result_psm in result_psm_list]

        assert result_peptidoforms == [
            Peptidoform("VTFTETPEN[Deamidated]GSKW/2"),
            Peptidoform("VTFTETP[Pro->HAVA]EN[Ammonia-loss]GSKW/2"),
        ]

    def test_tool_include_original_psm(self, setup_psm):
        # psm_handler = setup_psmhandler[0]
        psm_handler = PSMHandler(combination_length=1, all_unimod_modifications=True)

        psm = setup_psm

        result_psm_list = psm_handler.get_modified_peptidoforms_list(
            psm, include_original_psm=True
        )

        assert psm in result_psm_list
        assert len(result_psm_list) == 2


class TestModificationHandler:

    @pytest.fixture
    def setup_modhandler(self):
        # Fixture for setting up _ModificationHandler
        psm = PSM(
            peptidoform="ART[Deoxy]HR/3",
            spectrum_id="some_spectrum",
            is_decoy=False,
            protein_list=["some_protein"],
            precursor_mz=228.4614,
        )
        mod_handler = _ModificationHandler(mass_error=0.02)
        return mod_handler, psm

    @pytest.fixture
    def setup_modhandler_with_data(self):
        # Setup a _ModificationHandler instance with a sample modification DataFrame
        mod_handler = _ModificationHandler(mass_error=0.02)
        data = {
            "name": ["mod1", "mod2", "mod3"],
            "monoisotopic_mass": [10.0, 40.0, 20.0],
        }
        mod_handler.cache.modification_df = pd.DataFrame(data)

        return mod_handler

    @pytest.fixture
    def get_cache_paths(self):
        cache_dir = "modification_cache"
        cache_file_path = os.path.join(cache_dir, "length_1.pkl")  # just for testing
        return cache_dir, cache_file_path

    def test_get_unimod_database(self, setup_modhandler):
        mod_handler, _ = setup_modhandler
        # mod_handler.ModificationCache.get_unimod_database()

        assert mod_handler.modification_df is not None

    def test_add_amino_acid_combinations(self, setup_modhandler):
        mod_handler, _ = setup_modhandler

        mod_handler._add_amino_acid_combinations(2)
        assert mod_handler.modification_df is not None
        assert "+YP" in mod_handler.modification_df["name"].values
        assert "+Q" in mod_handler.modification_df["name"].values
        assert (
            mod_handler.modification_df[mod_handler.modification_df["name"] == "+YP"][
                "monoisotopic_mass"
            ].values[0]
            == 260.116093
        )

    def test_get_localisation(self, setup_modhandler):
        mod_handler, _ = setup_modhandler

        psm = PSM(
            peptidoform="QART[Deoxy]HRQ/3",
            spectrum_id="some_spectrum",
        )

        # Example input data
        modification_name = "mod1"
        residue_list = ["R", "N-term", "C-term", "Q", "protein_level"]
        restrictions = ["anywhere", "N-term", "C-term", "N-term", "anywhere"]

        # Mock the check_protein_level method
        mod_handler.check_protein_level = MagicMock(return_value=[("prepeptide", "mod1")])

        # Expected output: no duplicates, in the order of residue_list and position
        expected_output = [
            Localised_mass_shift(2, "mod1"),
            Localised_mass_shift(5, "mod1"),  # R in the sequence
            Localised_mass_shift("N-term", "mod1"),  # N-term modification (also Q at N-term)
            Localised_mass_shift("C-term", "mod1"),  # C-term modification
            Localised_mass_shift("prepeptide", "mod1"),  # protein level modification
        ]

        # Call the method
        result = mod_handler.get_localisation(psm, modification_name, residue_list, restrictions)

        # Assertions
        assert result == expected_output

        psm = PSM(
            peptidoform="KTIEVFDPDADTW/2",
            spectrum_id="some_spectrum",
        )

        # Example input data
        modification_name = "mod1"
        residue_list = ["F"]
        restrictions = ["N-term"]

        # Expected output
        expected_output = []

        # Call the method
        result = mod_handler.get_localisation(psm, modification_name, residue_list, restrictions)

        # Assertions
        assert result == expected_output

    # Helper function to compare expected and actual localisations
    def localisation_matches(self, expected, actual):
        """
        This function checks if the expected localisation is found within the actual Modification_candidate.
        It ignores the order of the Localised_mass_shift items.
        """
        expected_set = {frozenset(localisation.items()) for localisation in expected}
        actual_set = {
            frozenset({"loc": loc.loc, "modification": loc.modification}.items())
            for loc in actual.Localised_mass_shifts
        }

        return expected_set == actual_set

    # TODO: refactor after changes in localize_mass_shift
    def test_localize_mass_shift_combination_length_1(self, setup_modhandler):
        # Create an instance of the handler
        mod_handler, _ = setup_modhandler

        # Mock necessary attributes related to the UniMod database
        mod_handler.name_to_mass_residue_dict = {
            "mod1": MagicMock(residues=["M"], restrictions=None),
            "mod2": MagicMock(residues=["C"], restrictions=None),
            "mod3": MagicMock(residues=["N-term"], restrictions=None),
            "mod4": MagicMock(residues=["S", "T", "Y"], restrictions=None),
        }

        # Setting up 4 modifications: 2 close to the target mass shift, and 2 far
        mod_handler.monoisotopic_masses = [
            15.994915,  # Far from target
            43.005814,  # Close to target
            43.015814,  # Close to target
            79.966331,  # Far from target
        ]

        mod_handler.modifications_names = [
            ("mod1",),  # Far
            ("mod2",),  # Close§
            ("mod3",),  # Close
            ("mod4",),  # Far
        ]

        # Mock get_localisation to return valid positions for the modifications
        mod_handler.get_localisation = MagicMock(
            side_effect=[
                [
                    Localised_mass_shift(loc=1, modification="mod2"),
                    Localised_mass_shift(loc="N-term", modification="mod2"),
                ],  # Carbamyl localised at position 1 or N-terminal
                [
                    Localised_mass_shift(loc="N-term", modification="mod3"),
                    Localised_mass_shift(loc=1, modification="mod3"),
                ],  # Acetyl at N-terminal or 1
                # These won't be called since they are far from the target
                [Localised_mass_shift(loc=3, modification="Oxidation")],
                [Localised_mass_shift(loc=5, modification="Phospho")],
            ]
        )

        # Mock PSM object with necessary attributes
        psm = PSM(
            peptidoform="ART[Deoxy]HR/3",
            spectrum_id="some_spectrum",
            is_decoy=False,
            protein_list=["some_protein"],
            precursor_mz=208.79446854107334,  # Mock value
        )

        # Test Case: Localize mass shift for Carbamyl/Acetyl modifications (close masses)
        original_precursor_mz = psm.precursor_mz
        target_mass_shift = 43.005814  # We will aim for a mass shift close to this

        # Set the precursor m/z so it corresponds to a mass shift close to 43.005814 (Carbamyl)
        psm.precursor_mz = original_precursor_mz + (target_mass_shift / 3)

        localized_modifications = mod_handler.localize_mass_shift(psm)

        # Assertions to ensure only close modifications are tested
        assert localized_modifications is not None
        assert len(localized_modifications) == 4

        expected_localisations = [
            [
                {"loc": 1, "modification": "mod2"},
            ],
            [
                {"loc": "N-term", "modification": "mod3"},
            ],
            [
                {"loc": "N-term", "modification": "mod2"},
            ],
            [{"loc": 1, "modification": "mod3"}],
        ]

        # Check if every expected_localisations is present
        for expected in expected_localisations:
            match_found = any(
                self.localisation_matches(expected, actual) for actual in localized_modifications
            )
            assert (
                match_found
            ), f"Expected localisation {expected} not found in localized_modifications."

        # Ensure far masses are not tested (Oxidation and Phospho should be skipped)
        assert mod_handler.get_localisation.call_count == 2  # Only close ones should be called

    def test_localize_mass_shift_combination_length_2(self, setup_modhandler):
        # Create an instance of the handler
        mod_handler, _ = setup_modhandler

        # Value's not important for test this since get_localisation gets mocked. Needed so function doesn't crash when fetching the residues before calling get_localisation.
        mod_handler.name_to_mass_residue_dict = {
            "mod3": MagicMock(residues=["C"], restrictions=None),
            "mod2": MagicMock(residues=["N-term"], restrictions=None),
            "mod1": MagicMock(residues=["M"], restrictions=None),
            "mod4": MagicMock(residues=["S", "T", "Y"], restrictions=None),
            "mod5": MagicMock(residues=["S", "T", "Y"], restrictions=None),
        }

        # If this is updated the order of get_localisation MagicMock might need to be changed too
        modifications = [
            ("mod1", 15.994915, "Far", None, "M"),
            ("mod2", 43.005814, "Close_combined", None, "K"),
            ("mod3", 43.015814, "Close_combined", None, "K"),
            ("mod4", 79.966331, "Far", None, "S"),
            ("mod5", (43.005814 + 43.005814), "Close_alone", None, "K"),
        ]

        # Create the DataFrame
        mod_handler.cache.modification_df = pd.DataFrame(
            modifications,
            columns=[
                "name",
                "monoisotopic_mass",
                "classification",
                "restriction",
                "residue",
            ],
        )

        mod_handler.monoisotopic_masses, mod_handler.modifications_names = (
            mod_handler.cache._generate_modifications_combinations_lists(2)
        )

        # Mock get_localisation to return valid positions for the modifications
        # These should be in order with the combinations sorted on weights so if the list modifications changes this will probably need to be updated too
        mod_handler.get_localisation = MagicMock(
            side_effect=[
                [
                    Localised_mass_shift(loc=1, modification="mod2"),
                    Localised_mass_shift(loc="N-term", modification="mod2"),
                ],  # Carbamyl localised at position 1 or N-terminal
                [Localised_mass_shift(loc=1, modification="mod5")],
                [
                    Localised_mass_shift(loc="N-term", modification="mod3"),
                    Localised_mass_shift(loc=1, modification="mod3"),
                ],  # Acetyl at N-terminal or 1
                # These won't be called since they are far from the target
                [Localised_mass_shift(loc=3, modification="mod1")],
                [Localised_mass_shift(loc=5, modification="mod4")],
            ]
        )

        # Mock PSM object with necessary attributes
        psm = PSM(
            peptidoform="ART[Deoxy]HR/3",
            spectrum_id="some_spectrum",
            is_decoy=False,
            protein_list=["some_protein"],
        )

        # Test Case: Localize mass shift for Carbamyl/Acetyl modifications (close masses)
        target_mass_shift = 43.005814 + 43.005814  # We will aim for a mass shift close to this

        # Set the precursor m/z so it corresponds to a mass shift close to 43.005814 (Carbamyl)
        psm.precursor_mz = (psm.peptidoform.theoretical_mass + target_mass_shift) / 3 + PROTON_MASS

        localized_modifications = mod_handler.localize_mass_shift(psm)

        # Assertions to ensure only close modifications are tested
        assert localized_modifications is not None
        assert (
            len(localized_modifications) == 5
        )  # len((mod2,mod2);(mod2,mod2);(mod2,mod3);(mod3,mod2);(mod5,))

        expected_localisations = [
            [{"loc": 1, "modification": "mod2"}, {"loc": "N-term", "modification": "mod2"}],
            [{"loc": "N-term", "modification": "mod2"}, {"loc": 1, "modification": "mod3"}],
            [{"loc": "N-term", "modification": "mod3"}, {"loc": 1, "modification": "mod2"}],
            [{"loc": 1, "modification": "mod5"}],
        ]

        # Check if every expected_localisations is present
        for expected in expected_localisations:
            match_found = any(
                self.localisation_matches(expected, actual) for actual in localized_modifications
            )
            assert (
                match_found
            ), f"Expected localisation {expected} not found in localized_modifications."

        # Ensure far masses are not tested (Oxidation and Phospho should be skipped)
        assert (
            mod_handler.get_localisation.call_count == 3
        )  # Should only be called 3 times because of cache

    def test_check_protein_level(self, setup_modhandler):
        mod_handler, psm = setup_modhandler

        mod_handler.fasta_file = MagicMock(IndexedFASTA)
        mod_handler.fasta_file.__getitem__.return_value.sequence = "RASSLCTPARTHRQVMHUW"

        additional_aa = "TP"
        results = mod_handler.check_protein_level(psm, additional_aa)
        assert ("prepeptide", "TP") in results

        additional_aa = "Q"
        results = mod_handler.check_protein_level(psm, additional_aa)
        assert ("postpeptide", "Q") in results

    def test_generate_modifications_combinations_lists_length_1(self, setup_modhandler_with_data):
        mod_handler = setup_modhandler_with_data

        # Test the function with combination_length=1
        masses, combinations = mod_handler.cache._generate_modifications_combinations_lists(
            combination_length=1
        )

        # Expected results
        expected_masses = [
            10.0,
            20.0,
            40.0,
        ]
        expected_combinations = [
            ("mod1",),
            ("mod3",),
            ("mod2",),
        ]

        # Assertions
        assert masses == expected_masses
        assert combinations == expected_combinations

    def test_generate_modifications_combinations_lists_length_2(self, setup_modhandler_with_data):
        mod_handler = setup_modhandler_with_data

        # Test the function with combination_length=2
        masses, combinations = mod_handler.cache._generate_modifications_combinations_lists(
            combination_length=2
        )

        # Expected results
        expected_masses = [
            10.0,  # mod1 (10)
            10.0 + 10.0,  # mod1 + mod1 (20)
            20.0,  # mod3 (20)
            10.0 + 20.0,  # mod1 + mod3 (30)
            40.0,  # mod2 (40)
            20.0 + 20.0,  # mod3 + mod3 (40)
            10.0 + 40.0,  # mod1 + mod2 (50)
            20.0 + 40.0,  # mod3 + mod2 (60)
            40.0 + 40.0,  # mod2 + mod2 (80)
        ]
        expected_combinations = [
            ("mod1",),  # 10
            ("mod1", "mod1"),  # 20
            ("mod3",),  # 20
            ("mod1", "mod3"),  # 30
            ("mod2",),  # 40
            ("mod3", "mod3"),  # 40
            ("mod1", "mod2"),  # 50
            ("mod3", "mod2"),  # 60
            ("mod2", "mod2"),  # 80
        ]

        # Assertions for masses
        assert masses == expected_masses

        # Convert tuples to frozensets for comparison
        expected_combinations_set = {frozenset(x) for x in expected_combinations}
        combinations_set = {frozenset(x) for x in combinations}

        # Assertions for combinations (ignoring order within tuples and order of tuples in the list)
        assert combinations_set == expected_combinations_set

    def test_generate_modifications_combinations_lists_length_3(self, setup_modhandler_with_data):
        mod_handler = setup_modhandler_with_data

        # Test the function with combination_length=3
        masses, combinations = mod_handler.cache._generate_modifications_combinations_lists(
            combination_length=3
        )

        # Expected results
        expected_masses = [
            10.0,  # mod1 (10)
            10.0 + 10.0,  # mod1 + mod1 (20)
            20.0,  # mod3 (20)
            10.0 + 10.0 + 10.0,  # mod1 + mod1 + mod1 (30)
            10.0 + 20.0,  # mod1 + mod3 (30)
            20.0 + 20.0,  # mod3 + mod3 (40)
            10.0 + 10.0 + 20.0,  # mod1 + mod1 + mod3 (40)
            40.0,  # mod2 (40)
            10.0 + 40.0,  # mod1 + mod2 (50)
            10.0 + 20.0 + 20.0,  # mod1 + mod3 + mod3 (50)
            20.0 + 40.0,  # mod3 + mod2 (60)
            20.0 + 20.0 + 20.0,  # mod3 + mod3 + mod3 (60)
            10.0 + 10.0 + 40.0,  # mod1 + mod1 + mod2 (60)
            10.0 + 20.0 + 40.0,  # mod1 + mod3 + mod2 (70)
            40.0 + 40.0,  # mod2 + mod2 (80)
            20.0 + 20.0 + 40.0,  # mod3 + mod3 + mod2 (80)
            10.0 + 40.0 + 40.0,  # mod1 + mod2 + mod2 (90)
            20.0 + 40.0 + 40.0,  # mod3 + mod3 + mod2 (100)
            40.0 + 40.0 + 40.0,  # mod2 + mod2 + mod2 (120)
        ]

        expected_combinations = [
            ("mod1",),  # 10.0
            (
                "mod1",
                "mod1",
            ),  # 20.0
            ("mod3",),  # 20.0
            (
                "mod1",
                "mod1",
                "mod1",
            ),  # 30.0
            (
                "mod1",
                "mod3",
            ),  # 30.0
            (
                "mod3",
                "mod3",
            ),  # 40.0
            (
                "mod1",
                "mod1",
                "mod3",
            ),  # 40.0
            ("mod2",),  # 40.0
            (
                "mod1",
                "mod1",
                "mod3",
            ),  # 50.0
            (
                "mod1",
                "mod2",
            ),  # 50.0
            (
                "mod3",
                "mod2",
            ),  # 60.0
            (
                "mod3",
                "mod3",
                "mod3",
            ),  # 60.0
            (
                "mod1",
                "mod1",
                "mod2",
            ),  # 60.0
            (
                "mod1",
                "mod3",
                "mod2",
            ),  # 70.0
            (
                "mod2",
                "mod2",
            ),  # 80.0
            (
                "mod3",
                "mod3",
                "mod2",
            ),  # 80.0
            (
                "mod1",
                "mod2",
                "mod2",
            ),  # 90.0
            (
                "mod3",
                "mod2",
                "mod2",
            ),  # 100.0
            (
                "mod2",
                "mod2",
                "mod2",
            ),  # 120.0
        ]

        # Assertions for masses
        assert masses == expected_masses

        # Convert tuples to frozensets for comparison
        expected_combinations_set = {frozenset(x) for x in expected_combinations}
        combinations_set = {frozenset(x) for x in combinations}

        # Assertions for combinations (ignoring order within tuples and order of tuples in the list)
        assert combinations_set == expected_combinations_set

    def test_generate_modifications_combinations_lists_empty(self, setup_modhandler_with_data):
        mod_handler = setup_modhandler_with_data

        # Test the function with an empty DataFrame
        mod_handler.cache.modification_df = pd.DataFrame(columns=["name", "monoisotopic_mass"])

        masses, combinations = mod_handler.cache._generate_modifications_combinations_lists(
            combination_length=2
        )

        # Assertions
        assert masses == []
        assert combinations == []

    def test_single_combined_modifcations(self):

        current_dir = os.path.dirname(os.path.abspath(__file__))
        data_file_path = os.path.join(current_dir, "test_data", "unmapped_mass_shift_psms.tsv")

        psm_list_unmapped_psms = read_file(data_file_path, filetype="sage")

        psm_handler = PSMHandler(
            aa_combinations=0,
            fasta_file=None,
            mass_error=0.02,
            combination_length=1,
            all_unimod_modifications=True,
        )

        mapped_psms = psm_handler.add_modified_psms(
            psm_list_unmapped_psms, include_original_psm=False, include_decoy_psm=False
        )

        expected_peptidoforms = [
            "HSALDMTR[Deamidated]YW",
            "AAADSAVR[Deamidated]LW",
            "SVTEIQ[Deamidated]EKW",
            # QYSNNIRQL (+1.0047 Da) is the 13C peak, 0.0207 Da from deamidation
            "KSLPAEIN[Deamidated]RM",
            "KSLPAEINR[Deamidated]M",
            "KSSEVDN[Deamidated]WRII",
            "KSSEVDNWR[Deamidated]II",
            "SK[Dicarbamidomethyl]IDLHKY",
            "SKIDLHK[Dicarbamidomethyl]Y",
            "SKIDLH[Dicarbamidomethyl]KY",
            "[Dicarbamidomethyl]-SKIDLHKY",
            "[Lys]-VMEIHSKYW",
        ]
        assert len(mapped_psms) == 12
        assert set(expected_peptidoforms) == {
            psm.peptidoform.proforma.split("/")[0] for psm in mapped_psms
        }

    def test_double_combined_modifcations(self):

        current_dir = os.path.dirname(os.path.abspath(__file__))
        data_file_path = os.path.join(current_dir, "test_data", "unmapped_mass_shift_psms.tsv")

        psm_list_unmapped_psms = read_file(data_file_path, filetype="sage")

        psm_handler = PSMHandler(
            aa_combinations=0,
            fasta_file=None,
            mass_error=0.02,
            combination_length=2,
            all_unimod_modifications=True,
        )

        mapped_psms = psm_handler.add_modified_psms(
            psm_list_unmapped_psms, include_original_psm=False, include_decoy_psm=False
        )

        assert len(mapped_psms) == 313  # isobars at the same positions are merged


class TestMumbleDecoySites:
    def test_decoy_sites_are_flagged_and_balanced(self, tmp_path):
        from psm_utils import PSM

        handler = PSMHandler(include_mumble_decoys=True, include_original_psm=True)
        # ARTKQTARKSTGGKAPR with +79.9663: Phospho candidates on S/T/Y/... ; decoys elsewhere
        pf = Peptidoform("ARTKQTARKSTGGKAPR/2")
        psm = PSM(
            peptidoform=pf,
            spectrum_id="1",
            precursor_mz=(pf.theoretical_mass + 79.9663 + 2 * 1.007276) / 2,
        )
        psms = handler.get_modified_peptidoforms_list(psm, include_original_psm=True)
        assert psms[0]["metadata"]["original_psm"] is True
        assert psms[0]["metadata"]["mumble_decoy_site"] is False
        phospho = [p for p in psms[1:] if "Phospho" in str(p.peptidoform)]
        real = [p for p in phospho if not p["metadata"]["mumble_decoy_site"]]
        decoy = [p for p in phospho if p["metadata"]["mumble_decoy_site"]]
        assert real and len(decoy) == len(real)
        allowed = set(handler.modification_handler.name_to_mass_residue_dict["Phospho"].residues)
        for p in decoy:
            residue = str(p.peptidoform).split("[Phospho]")[0][-1]
            assert residue not in allowed, str(p.peptidoform)
        for p in real:
            residue = str(p.peptidoform).split("[Phospho]")[0][-1]
            assert residue in allowed or "[Phospho]-" in str(p.peptidoform), str(p.peptidoform)

    def test_decoy_with_real_residue_masses_is_dropped(self, tmp_path):
        from psm_utils import PSM

        mod_file = tmp_path / "mods.tsv"
        mod_file.write_text("name\tresidue\nPEITC\tK\nPEITC\tN-term\n")
        handler = PSMHandler(
            include_mumble_decoys=True, include_original_psm=True, modification_file=str(mod_file)
        )
        shift = handler.modification_handler.name_to_mass_residue_dict["PEITC"].mass
        pf = Peptidoform("ALGVLAQLIW/2")  # no K: the N-terminus is the only real site
        psm = PSM(
            peptidoform=pf,
            spectrum_id="1",
            precursor_mz=(pf.theoretical_mass + shift + 2 * PROTON_MASS) / 2,
        )
        psms = handler.get_modified_peptidoforms_list(psm, include_original_psm=True)
        candidates = {str(p.peptidoform): p["metadata"]["mumble_decoy_site"] for p in psms[1:]}

        assert candidates == {"[PEITC]-ALGVLAQLIW/2": False}  # A[PEITC] would be its fragment twin

    def test_isobaric_candidates_are_merged(self, tmp_path):
        from psm_utils import PSM

        mod_file = tmp_path / "mods.tsv"
        mod_file.write_text(
            "unimod_id\tname\tresidue\n121\tGG\tK\n1290\tDicarbamidomethyl\tK\n"
            "1290\tDicarbamidomethyl\tH\n"
        )
        handler = PSMHandler(
            include_mumble_decoys=True, include_original_psm=True, modification_file=str(mod_file)
        )
        shift = handler.modification_handler.name_to_mass_residue_dict["GG"].mass
        pf = Peptidoform("SLKEFHLR/2")
        psm = PSM(
            peptidoform=pf,
            spectrum_id="1",
            precursor_mz=(pf.theoretical_mass + shift + 2 * PROTON_MASS) / 2,
        )
        psms = handler.get_modified_peptidoforms_list(psm, include_original_psm=True)
        real = {
            str(p.peptidoform): p["metadata"]["candidate_name"]
            for p in psms[1:]
            if not p["metadata"]["mumble_decoy_site"]
        }
        decoys = [str(p.peptidoform) for p in psms[1:] if p["metadata"]["mumble_decoy_site"]]

        # both are allowed on K: one candidate; only Dicarbamidomethyl is allowed on H
        assert real == {
            "SLK[GG]EFHLR/2": "GG/Dicarbamidomethyl",
            "SLKEFH[Dicarbamidomethyl]LR/2": "Dicarbamidomethyl",
        }
        # no decoy site has the residue masses of a real candidate or of another decoy
        profiles = [handler._residue_mass_profile(Peptidoform(p)) for p in decoys]
        assert len(set(profiles)) == len(profiles)
        assert not any(p.startswith(("SLK[", "SLKEFH[")) for p in decoys)

    def test_flag_off_leaves_metadata_untouched(self):
        from psm_utils import PSM

        handler = PSMHandler(include_original_psm=True)
        pf = Peptidoform("ARTKQTARKSTGGKAPR/2")
        psm = PSM(
            peptidoform=pf,
            spectrum_id="1",
            precursor_mz=(pf.theoretical_mass + 79.9663 + 2 * 1.007276) / 2,
        )
        psms = handler.get_modified_peptidoforms_list(psm, include_original_psm=True)
        assert all("mumble_decoy_site" not in p["metadata"] for p in psms)


class TestIsotopeErrors:
    @staticmethod
    def _psm(shift):
        from psm_utils import PSM

        pf = Peptidoform("ARTKQTARKSTGGKAPR/2")
        return PSM(
            peptidoform=pf,
            spectrum_id="1",
            precursor_mz=(pf.theoretical_mass + shift + 2 * 1.007276) / 2,
        )

    def test_candidate_found_on_13c_peak(self):
        # Phospho measured on the first 13C peak: only reachable with isotope error 1.
        psm = self._psm(79.9663 + C13_SPACING)
        without = PSMHandler(include_original_psm=True).get_modified_peptidoforms_list(
            psm, include_original_psm=True
        )
        assert not any("Phospho" in str(p.peptidoform) for p in without)

        handler = PSMHandler(include_original_psm=True, isotope_errors=[0, 1])
        psms = handler.get_modified_peptidoforms_list(
            self._psm(79.9663 + C13_SPACING), include_original_psm=True
        )
        phospho = [p for p in psms if "Phospho" in str(p.peptidoform)]
        assert phospho
        assert all(p["metadata"]["isotope_error"] == "1" for p in phospho)
        assert psms[0]["metadata"]["isotope_error"] == "0"

    def test_original_labelled_with_matching_isotope_error(self):
        handler = PSMHandler(include_original_psm=True, isotope_errors=[0, 1])
        psms = handler.get_modified_peptidoforms_list(
            self._psm(C13_SPACING), include_original_psm=True
        )
        assert psms[0]["metadata"]["original_psm"] is True
        assert psms[0]["metadata"]["isotope_error"] == "1"


def test_candidate_type_and_unexplained_mass_shift_metadata(tmp_path):
    from psm_utils import PSM

    modification_file = tmp_path / "modifications.tsv"
    modification_file.write_text(
        "unimod_id\tname\tresidue\n34\tMethyl\tK\n571\tGly->Ala\tG\n544\tAla->Gly\tA\n"
    )
    handler = PSMHandler(include_original_psm=True, modification_file=str(modification_file))

    def run(shift):
        pf = Peptidoform("ARTKQTARKSTGGKAPR/2")
        psm = PSM(
            peptidoform=pf,
            spectrum_id="1",
            precursor_mz=(pf.theoretical_mass + shift) / 2 + PROTON_MASS,
        )
        psms = handler.get_modified_peptidoforms_list(psm, include_original_psm=True)
        return psms[0]["metadata"], {
            (p["metadata"]["candidate_type"], p["metadata"]["candidate_name"]) for p in psms[1:]
        }

    # Gly to Ala in the modification file is an amino acid substitution and is not used
    original, candidates = run(14.01565)
    assert original["candidate_type"] == "original"
    assert original["unexplained_mass_shift"] is False
    assert candidates == {("modification", "Methyl")}

    # No candidate and no isotope error explains the shift
    original, candidates = run(0.5)
    assert not candidates
    assert original["unexplained_mass_shift"] is True
    assert float(original["mass_shift"]) == pytest.approx(0.5, abs=1e-4)


def test_amino_acid_combination_matches_mass_shift(tmp_path):
    from psm_utils import PSM

    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">P1\nMKWPEPTIDEKR\n>P2\nAAAAK\n")
    handler = PSMHandler(aa_combinations=1, fasta_file=str(fasta), include_original_psm=True)
    pf = Peptidoform("PEPTIDEK/2")
    psm = PSM(
        peptidoform=pf,
        spectrum_id="1",
        protein_list=["P1"],
        precursor_mz=(pf.theoretical_mass + std_aa_mass["W"] + 2 * 1.007276) / 2,
    )
    psms = handler.get_modified_peptidoforms_list(psm, include_original_psm=True)
    extended = [p for p in psms if p.peptidoform.sequence == "WPEPTIDEK"]
    assert extended, [str(p.peptidoform) for p in psms]
    assert extended[0]["metadata"]["candidate_type"] == "extension"
    assert extended[0]["metadata"]["candidate_name"] == "+W"


def test_amino_acid_combination_with_a_single_entry_fasta(tmp_path):
    from psm_utils import PSM

    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">P1\nMKWPEPTIDEKR\n")
    handler = PSMHandler(aa_combinations=1, fasta_file=str(fasta), include_original_psm=True)
    pf = Peptidoform("PEPTIDEK/2")
    psm = PSM(
        peptidoform=pf,
        spectrum_id="1",
        protein_list=["P1"],
        precursor_mz=(pf.theoretical_mass + std_aa_mass["W"] + 2 * PROTON_MASS) / 2,
    )
    psms = handler.get_modified_peptidoforms_list(psm, include_original_psm=True)
    extended = [p for p in psms if p.peptidoform.sequence == "WPEPTIDEK"]
    assert extended, [str(p.peptidoform) for p in psms]
    assert extended[0]["metadata"]["candidate_type"] == "extension"


def test_amino_acid_combination_and_unimod_gg_both_generated(tmp_path):
    from psm_utils import PSM

    # GG extension and the GG ubiquitination remnant have the same mass and name.
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">P1\nMRGGPEPTIDEKR\n>P2\nAAAAK\n")
    handler = PSMHandler(aa_combinations=2, fasta_file=str(fasta))
    pf = Peptidoform("PEPTIDEK/2")
    psm = PSM(
        peptidoform=pf,
        spectrum_id="1",
        protein_list=["P1"],
        precursor_mz=(pf.theoretical_mass + 2 * std_aa_mass["G"]) / 2 + PROTON_MASS,
    )
    peptidoforms = {str(p.peptidoform) for p in handler.get_modified_peptidoforms_list(psm)}
    assert "GGPEPTIDEK/2" in peptidoforms
    assert "PEPTIDEK[GG]/2" in peptidoforms  # merged with its isobar Dicarbamidomethyl
    assert not any("+" in p for p in peptidoforms)


def test_amino_acid_combination_splits_proteins(tmp_path):
    from psm_utils import PSM

    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">P1\nMKWPEPTIDEKR\n>P2\nMGPEPTIDEKW\n>P3\nAAAAK\n")
    handler = PSMHandler(aa_combinations=1, fasta_file=str(fasta), include_original_psm=True)
    pf = Peptidoform("PEPTIDEK/2")
    psm = PSM(
        peptidoform=pf,
        spectrum_id="1",
        protein_list=["P1", "P2", "P3"],
        precursor_mz=(pf.theoretical_mass + std_aa_mass["W"] + 2 * 1.007276) / 2,
    )
    psms = handler.get_modified_peptidoforms_list(psm, include_original_psm=True)
    proteins = {p.peptidoform.sequence: p.protein_list for p in psms}
    assert proteins["PEPTIDEK"] == ["P1", "P2", "P3"]
    assert proteins["WPEPTIDEK"] == ["P1"]
    assert proteins["PEPTIDEKW"] == ["P2"]


def test_duplicate_candidates_of_a_spectrum_are_dropped(tmp_path):
    from psm_utils import PSM

    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">P1\nMAHTFEVTGQETVAQIKR\n>P2\nAAAAK\n")
    handler = PSMHandler(aa_combinations=1, fasta_file=str(fasta), include_original_psm=True)
    full = Peptidoform("HTFEVTGQETVAQIK/2")
    precursor_mz = (full.theoretical_mass + 2 * PROTON_MASS) / 2

    def psm(sequence, spectrum_id, rank):
        return PSM(
            peptidoform=Peptidoform(f"{sequence}/2"),
            spectrum_id=spectrum_id,
            run="run1",
            rank=rank,
            is_decoy=False,
            protein_list=["P1"],
            precursor_mz=precursor_mz,
        )

    # Spectrum 1: both truncated PSMs extend to the rank-1 PSM. Spectrum 2: they extend to the
    # same new candidate.
    psm_list = PSMList(
        psm_list=[
            psm("HTFEVTGQETVAQIK", "1", 1),
            psm("TFEVTGQETVAQIK", "1", 2),
            psm("HTFEVTGQETVAQI", "1", 3),
            psm("TFEVTGQETVAQIK", "2", 1),
            psm("HTFEVTGQETVAQI", "2", 2),
        ]
    )
    new = handler.add_modified_psms(psm_list, include_original_psm=True)
    full_rows = [
        p
        for p in new
        if p.peptidoform.sequence == "HTFEVTGQETVAQIK" and not p.peptidoform.is_modified
    ]
    assert [(p.spectrum_id, p["metadata"]["original_psm"]) for p in full_rows] == [
        ("1", True),
        ("2", False),
    ]
    assert full_rows[1].rank == 1
    assert len(new) == len({(p.spectrum_id, str(p.peptidoform)) for p in new})


def test_end_modification_with_the_mass_of_the_flanking_residue_is_dropped(tmp_path):
    from psm_utils import PSM

    # +57.021 Da is both Carbamidomethyl and Gly. P1 has Gly before the peptide, P2 has Lys.
    fasta = tmp_path / "proteins.fasta"
    fasta.write_text(">P1\nMAGHTFEVTGQETVAQIKR\n>P2\nMAKHTFEVTGQETVAQIKR\n")
    handler = PSMHandler(
        aa_combinations=1,
        fasta_file=str(fasta),
        include_original_psm=True,
        include_mumble_decoys=True,
    )
    precursor_mz = (Peptidoform("GHTFEVTGQETVAQIK/2").theoretical_mass + 2 * PROTON_MASS) / 2
    psm_list = PSMList(
        psm_list=[
            PSM(
                peptidoform=Peptidoform("HTFEVTGQETVAQIK/2"),
                spectrum_id=spectrum_id,
                run="run1",
                rank=1,
                is_decoy=False,
                protein_list=[protein],
                precursor_mz=precursor_mz,
            )
            for spectrum_id, protein in [("1", "P1"), ("2", "P2")]
        ]
    )
    new = handler.add_modified_psms(psm_list, include_original_psm=True)

    def candidates(spectrum_id, decoy_site):
        return {
            str(p.peptidoform)
            for p in new
            if p.spectrum_id == spectrum_id
            and not p["metadata"]["original_psm"]
            and p["metadata"]["mumble_decoy_site"] is decoy_site
        }

    n_terminal = {"[Carbamidomethyl]-HTFEVTGQETVAQIK/2", "H[Carbamidomethyl]TFEVTGQETVAQIK/2"}
    real_1, real_2 = candidates("1", False), candidates("2", False)
    assert "GHTFEVTGQETVAQIK/2" in real_1
    assert not n_terminal & real_1
    assert "HTFEVTGQETVAQIK[Carbamidomethyl]/2" in real_1
    assert n_terminal <= real_2
    # Decoy sites follow the number of real sites
    assert len(candidates("1", True)) == len(real_1 - {"GHTFEVTGQETVAQIK/2"})


def test_psm_without_decoy_label_gets_candidates(tmp_path):
    modification_file = tmp_path / "modifications.tsv"
    modification_file.write_text("unimod_id\tname\tresidue\n34\tMethyl\tK\n")
    handler = PSMHandler(modification_file=str(modification_file))
    pf = Peptidoform("ARTKQTARKSTGGKAPR/2")
    psm = PSM(
        peptidoform=pf,
        spectrum_id="1",
        precursor_mz=(pf.theoretical_mass + 14.01565) / 2 + PROTON_MASS,
    )
    assert psm.is_decoy is None

    new = handler.add_modified_psms(PSMList(psm_list=[psm]), include_original_psm=False)
    assert {p["metadata"]["candidate_name"] for p in new} == {"Methyl"}


def test_unreadable_or_outdated_cache_is_rebuilt(tmp_path, monkeypatch):
    import pickle

    monkeypatch.setattr(
        _ModificationCache, "_get_cache_dir", classmethod(lambda cls: str(tmp_path))
    )
    modification_file = tmp_path / "modifications.tsv"
    modification_file.write_text("unimod_id\tname\tresidue\n34\tMethyl\tK\n")

    def load():
        cache = _ModificationCache(modification_file=str(modification_file))
        cache.load_cache()
        with open(cache.cache_file, "rb") as f:
            return cache, pickle.load(f)

    cache_file = Path(_ModificationCache(modification_file=str(modification_file)).cache_file)
    for content in [b"truncated", pickle.dumps({"metadata": (1, "hash")})]:
        cache_file.write_bytes(content)
        cache, cache_data = load()
        assert ("Methyl",) in cache.modifications_names
        assert cache_data["metadata"][0] == __version__
    assert [f.name for f in tmp_path.iterdir() if f.suffix == ".tmp"] == []


def test_cache_in_use_is_kept_and_no_temporary_file_is_left(tmp_path, monkeypatch):
    import pickle

    import mumble.mumble

    monkeypatch.setattr(
        _ModificationCache, "_get_cache_dir", classmethod(lambda cls: str(tmp_path))
    )
    modification_file = tmp_path / "modifications.tsv"
    modification_file.write_text("unimod_id\tname\tresidue\n34\tMethyl\tK\n")
    cache = _ModificationCache(modification_file=str(modification_file))
    cache_file = Path(cache.cache_file)
    real_replace = os.replace

    cache.load_cache()
    with open(cache_file, "rb") as f:
        assert pickle.load(f)["metadata"] == cache._cache_metadata()

    # The cache file is in use: the run continues and the existing cache is kept
    cache_file.write_bytes(b"old")
    monkeypatch.setattr(os, "replace", MagicMock(side_effect=PermissionError("in use")))
    cache.load_cache(force_reload=True)
    assert ("Methyl",) in cache.modifications_names
    assert cache_file.read_bytes() == b"old"

    # Writing fails
    monkeypatch.setattr(os, "replace", real_replace)
    monkeypatch.setattr(mumble.mumble.pickle, "dump", MagicMock(side_effect=OSError("disk full")))
    with pytest.raises(OSError):
        cache.load_cache(force_reload=True)

    assert [f.name for f in tmp_path.iterdir() if f.suffix == ".tmp"] == []


def test_each_setup_has_its_own_cache_file(tmp_path, monkeypatch):
    monkeypatch.setattr(
        _ModificationCache, "_get_cache_dir", classmethod(lambda cls: str(tmp_path))
    )
    methyl = tmp_path / "methyl.tsv"
    methyl.write_text("unimod_id\tname\tresidue\n34\tMethyl\tK\n")
    acetyl = tmp_path / "acetyl.tsv"
    acetyl.write_text("unimod_id\tname\tresidue\n1\tAcetyl\tK\n")

    def cache_files():
        return sorted(f.name for f in tmp_path.glob("modifications_cache*.pkl"))

    setups = [
        _ModificationCache(modification_file=str(methyl)),
        _ModificationCache(modification_file=str(acetyl)),
        _ModificationCache(combination_length=2, modification_file=str(methyl)),
    ]
    for cache in setups:
        cache.load_cache()
    assert len(cache_files()) == 3

    # Loading a setup again reads its own file
    files_before = {f: os.path.getmtime(tmp_path / f) for f in cache_files()}
    again = _ModificationCache(modification_file=str(acetyl))
    again.load_cache()
    assert again.modifications_names == [("Acetyl",)]
    assert {f: os.path.getmtime(tmp_path / f) for f in cache_files()} == files_before

    _ModificationCache._remove_cache()
    assert cache_files() == []


if __name__ == "__main__":
    pytest.main()
