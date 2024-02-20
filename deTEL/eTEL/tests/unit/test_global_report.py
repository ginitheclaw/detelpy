from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from matplotlib.testing.compare import compare_images

from deTEL.eTEL import CsvFileOutputColumnNames
from deTEL.eTEL.workflow.global_report import (
    get_all_codon_count,
    get_substitution_counts,
    plot_detection_rate,
    plot_heatmap,
    plot_substitution_pos_hist,
    read_all_substitutions,
    read_codon_counts_as_dict,
    read_codon_proteome,
    read_substitutions_as_dict,
)


@pytest.mark.parametrize(
    "input_cds_file",
    [
        ("deTEL/tests/resources/s228c_orf_cds.fasta"),
    ],
)
def test_read_codon_proteome(tmp_path, input_cds_file):
    """Test 'read_codon_proteome()' method should succeed and read in sequences correctly."""
    # ... given
    # ... a temporary directory unique to the test invocation

    # when ... we call `read_codon_proteome()`
    actual = read_codon_proteome(filename=input_cds_file)
    # then ... the correct entries and codons should be returned
    assert len(actual) == 5907
    assert "YAL068C" in actual
    actual_values = actual["YAL068C"]
    assert type(actual_values) is list
    assert len(actual_values) == 121
    assert "ATG" in actual_values


@pytest.mark.parametrize(
    "substitutions_folder_p, expected_result",
    [
        (
            Path("deTEL/tests/fixtures/PXD018591/etel_output"),
            {
                CsvFileOutputColumnNames.PROTEIN: {
                    0: "YOR090C",
                    1: "YOR090C",
                    2: "YOR090C",
                    3: "YOR090C",
                    4: "YOR090C",
                    5: "YOR090C",
                    6: "YOR090C",
                    7: "YOR090C",
                    8: "YOR090C",
                    9: "YOR090C",
                    10: "YOR090C",
                },
                "destination": {
                    0: "T",
                    1: "D",
                    2: "D",
                    3: "D",
                    4: "D",
                    5: "T",
                    6: "D",
                    7: "D",
                    8: "D",
                    9: "T",
                    10: "D",
                },
                "origin": {
                    0: "R",
                    1: "H",
                    2: "H",
                    3: "H",
                    4: "H",
                    5: "M",
                    6: "H",
                    7: "H",
                    8: "H",
                    9: "M",
                    10: "M",
                },
                "codon": {
                    0: "AGA",
                    1: "CAT",
                    2: "CAT",
                    3: "CAT",
                    4: "CAT",
                    5: "ATG",
                    6: "CAT",
                    7: "CAT",
                    8: "CAT",
                    9: "ATG",
                    10: "ATG",
                },
                CsvFileOutputColumnNames.LOCALIZATION_IN_PROTEIN: {
                    0: 139,
                    1: 143,
                    2: 143,
                    3: 143,
                    4: 137,
                    5: 102,
                    6: 143,
                    7: 143,
                    8: 137,
                    9: 102,
                    10: 102,
                },
                "intensity_based_error_rate": {
                    0: 0.0,
                    1: 0.0,
                    2: 0.0,
                    3: 0.0,
                    4: 0.0,
                    5: 0.0,
                    6: 0.0632319788207839,
                    7: 0.004197304922727,
                    8: 0.0024526879969278,
                    9: 0.0,
                    10: 0.0,
                },
                "dataset": {
                    0: "PXD018591",
                    1: "PXD018591",
                    2: "PXD018591",
                    3: "PXD018591",
                    4: "PXD018591",
                    5: "PXD018591",
                    6: "PXD018591",
                    7: "PXD018591",
                    8: "PXD018591",
                    9: "PXD018591",
                    10: "PXD018591",
                },
                "length": {
                    0: 573,
                    1: 573,
                    2: 573,
                    3: 573,
                    4: 573,
                    5: 573,
                    6: 573,
                    7: 573,
                    8: 573,
                    9: 573,
                    10: 573,
                },
                "fractional_pos_in_prot": {
                    0: 24.25828970331588,
                    1: 24.956369982547994,
                    2: 24.956369982547994,
                    3: 24.956369982547994,
                    4: 23.909249563699824,
                    5: 17.801047120418847,
                    6: 24.956369982547994,
                    7: 24.956369982547994,
                    8: 23.909249563699824,
                    9: 17.801047120418847,
                    10: 17.801047120418847,
                },
                "log_intensity_based_error_rate": {
                    0: np.nan,
                    1: np.nan,
                    2: np.nan,
                    3: np.nan,
                    4: np.nan,
                    5: np.nan,
                    6: -1.1990632268930947,
                    7: -2.3770294793357047,
                    8: -2.610357694284723,
                    9: np.nan,
                    10: np.nan,
                },
            },
        ),
    ],
)
def test_read_all_substitutions(
    mock_codon_proteome, substitutions_folder_p, expected_result
):
    """Test 'read_all_substitutions()' method should succeed and read the expected DataFrame"""
    # ... given
    # ... a mocked codon proteome
    # ... a folder containing a XXX_substitution_errors.csv file

    # when ... we call `read_all_substitutions()`
    actual: pd.DataFrame = read_all_substitutions(
        folder=substitutions_folder_p, codon_proteome=mock_codon_proteome
    )
    # then ... the correct DataFrame should be returned
    pd.testing.assert_frame_equal(actual, pd.DataFrame.from_dict(expected_result))


@pytest.mark.parametrize(
    "substitutions_folder_p, expected_result",
    [
        (
            Path("deTEL/tests/fixtures/PXD018591/etel_output"),
            {
                "index": [
                    "GAT",
                    "AAG",
                    "TCT",
                    "GAA",
                    "GCA",
                    "CCC",
                    "AAA",
                    "GAG",
                    "GCT",
                    "GGC",
                    "ACC",
                    "AAC",
                    "ATC",
                    "TCG",
                    "TCC",
                    "TCA",
                    "ACA",
                    "CCG",
                    "CAA",
                    "ACT",
                    "AGT",
                    "CAG",
                    "AGA",
                    "CTA",
                    "CAT",
                    "AGC",
                    "TTT",
                    "GTT",
                    "CGT",
                    "GGT",
                    "AAT",
                    "GAC",
                    "TTG",
                    "TAC",
                    "ATT",
                    "GGG",
                    "CCA",
                    "GCC",
                    "ATG",
                    "TAT",
                    "GGA",
                    "GCG",
                    "CGG",
                    "CAC",
                    "CTT",
                    "GTC",
                    "AGG",
                    "TTA",
                    "ACG",
                    "TTC",
                    "ATA",
                    "CCT",
                    "TGG",
                    "GTG",
                    "CTC",
                    "GTA",
                    "CGA",
                    "CTG",
                    "CGC",
                    "TGT",
                ],
                "columns": [
                    CsvFileOutputColumnNames.BASE_COUNT,
                    CsvFileOutputColumnNames.ERROR_COUNT,
                    CsvFileOutputColumnNames.DETECTION_RATE,
                ],
                "data": [
                    [1056, 0, 0.0],
                    [456, 0, 0.0],
                    [1447, 0, 0.0],
                    [1090, 0, 0.0],
                    [148, 0, 0.0],
                    [65, 0, 0.0],
                    [789, 0, 0.0],
                    [390, 0, 0.0],
                    [1067, 0, 0.0],
                    [82, 0, 0.0],
                    [389, 0, 0.0],
                    [1015, 0, 0.0],
                    [841, 0, 0.0],
                    [30, 0, 0.0],
                    [347, 0, 0.0],
                    [235, 0, 0.0],
                    [272, 0, 0.0],
                    [91, 0, 0.0],
                    [820, 0, 0.0],
                    [498, 0, 0.0],
                    [203, 0, 0.0],
                    [393, 0, 0.0],
                    [587, 1, 0.0017035775127768],
                    [179, 0, 0.0],
                    [239, 7, 0.0292887029288702],
                    [154, 0, 0.0],
                    [246, 0, 0.0],
                    [916, 0, 0.0],
                    [227, 0, 0.0],
                    [1164, 0, 0.0],
                    [650, 0, 0.0],
                    [841, 0, 0.0],
                    [1010, 0, 0.0],
                    [297, 0, 0.0],
                    [729, 0, 0.0],
                    [29, 0, 0.0],
                    [568, 0, 0.0],
                    [443, 0, 0.0],
                    [184, 3, 0.0163043478260869],
                    [234, 0, 0.0],
                    [137, 0, 0.0],
                    [56, 0, 0.0],
                    [20, 0, 0.0],
                    [50, 0, 0.0],
                    [465, 0, 0.0],
                    [592, 0, 0.0],
                    [60, 0, 0.0],
                    [330, 0, 0.0],
                    [64, 0, 0.0],
                    [291, 0, 0.0],
                    [295, 0, 0.0],
                    [308, 0, 0.0],
                    [52, 0, 0.0],
                    [153, 0, 0.0],
                    [86, 0, 0.0],
                    [94, 0, 0.0],
                    [3, 0, 0.0],
                    [24, 0, 0.0],
                    [8, 0, 0.0],
                    [9, 0, 0.0],
                ],
                "index_names": [CsvFileOutputColumnNames.CODON],
                "column_names": [None],
            },
        )
    ],
)
def test_read_codon_counts_as_dict(substitutions_folder_p, expected_result):
    """Test 'read_codon_counts_as_dict()' method should succeed and the expected dictionary should be returned"""
    # ... given
    # ... a substitution `folder containing a XXX_codon_counts.csv file
    expected_result_d: dict = {
        "PXD018591": pd.DataFrame.from_dict(data=expected_result, orient="tight")
    }

    # when ... we call `read_codon_counts_as_dict()`
    actual: dict = read_codon_counts_as_dict(folder=substitutions_folder_p)
    # then ... the expected dictionary should be returned
    assert type(actual) == dict
    assert len(actual) == 1
    assert actual.keys() == expected_result_d.keys()
    pd.testing.assert_frame_equal(actual["PXD018591"], expected_result_d["PXD018591"])


@pytest.mark.parametrize(
    "substitutions_folder_p, expected_result",
    [
        (
            Path("deTEL/tests/fixtures/PXD018591/etel_output"),
            {
                "index": [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
                "columns": [
                    CsvFileOutputColumnNames.PROTEIN,
                    CsvFileOutputColumnNames.LOCALIZATION_IN_PROTEIN,
                    "codon",
                    "origin",
                    "destination",
                    "length",
                    "fractional_pos_in_prot",
                ],
                "data": [
                    ["YOR090C", 139, "AGA", "R", "T", 573, 24.25828970331588],
                    ["YOR090C", 143, "CAT", "H", "D", 573, 24.956369982547994],
                    ["YOR090C", 143, "CAT", "H", "D", 573, 24.956369982547994],
                    ["YOR090C", 143, "CAT", "H", "D", 573, 24.956369982547994],
                    ["YOR090C", 137, "CAT", "H", "D", 573, 23.909249563699824],
                    ["YOR090C", 102, "ATG", "M", "T", 573, 17.801047120418847],
                    ["YOR090C", 143, "CAT", "H", "D", 573, 24.956369982547994],
                    ["YOR090C", 143, "CAT", "H", "D", 573, 24.956369982547994],
                    ["YOR090C", 137, "CAT", "H", "D", 573, 23.909249563699824],
                    ["YOR090C", 102, "ATG", "M", "T", 573, 17.801047120418847],
                    ["YOR090C", 102, "ATG", "M", "D", 573, 17.801047120418847],
                ],
                "index_names": [None],
                "column_names": [None],
            },
        ),
    ],
)
def test_read_substitutions_as_dict(
    mock_codon_proteome, substitutions_folder_p, expected_result
):
    """Test 'read_substitutions_as_dict()' method should succeed and read the expected DataFrame"""
    # ... given
    # ... a mocked codon proteome
    # ... a folder containing a XXX_substitution_errors.csv file
    expected_result_d: dict = {
        "PXD018591": pd.DataFrame.from_dict(data=expected_result, orient="tight")
    }

    # when ... we call `read_substitutions_as_dict()`
    actual: dict = read_substitutions_as_dict(
        folder=substitutions_folder_p, codon_proteome=mock_codon_proteome
    )
    # then ... the expected dictionary should be returned
    assert type(actual) == dict
    assert len(actual) == 1
    assert actual.keys() == expected_result_d.keys()
    pd.testing.assert_frame_equal(actual["PXD018591"], expected_result_d["PXD018591"])


@pytest.mark.parametrize(
    "expected_image_file",
    ["deTEL/eTEL/tests/resources/expected_image_position_hist.png"],
)
def test_plot_substitution_pos_hist(
    tmp_path, mock_all_substitutions, expected_image_file
):
    """Test 'plot_substitution_pos_hist()' method should succeed and write image file correctly."""
    # ... given
    # ... a temporary directory unique to the test invocation
    d = tmp_path / "etel_output"
    d.mkdir()
    actual_image_file: Path = d / "substitution_position_histogram.png"

    # when ... we call `plot_hyperscore_distribution()`
    plot_substitution_pos_hist(
        all_substitutions=pd.DataFrame.from_dict(mock_all_substitutions),
        output_file_p=Path(f"{actual_image_file}"),
    )
    # then ... the correct image file should be created
    assert (
        compare_images(f"{actual_image_file}", f"{expected_image_file}", 0.001) is None
    )


@pytest.mark.parametrize(
    "expected_aa_sub_matrix, expected_codon_sub_matrix",
    [
        (
            {
                "index": [
                    "Ala",
                    "Cys",
                    "Asp",
                    "Glu",
                    "Phe",
                    "Gly",
                    "His",
                    "Ile",
                    "Lys",
                    "Leu",
                    "Met",
                    "Asn",
                    "Pro",
                    "Gln",
                    "Arg",
                    "Ser",
                    "Thr",
                    "Val",
                    "Trp",
                    "Tyr",
                ],
                "columns": [
                    "Ala",
                    "Cys",
                    "Asp",
                    "Glu",
                    "Phe",
                    "Gly",
                    "His",
                    "Ile",
                    "Lys",
                    "Leu",
                    "Met",
                    "Asn",
                    "Pro",
                    "Gln",
                    "Arg",
                    "Ser",
                    "Thr",
                    "Val",
                    "Trp",
                    "Tyr",
                ],
                "data": [
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 7, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                ],
                "index_names": [None],
                "column_names": [None],
            },
            {
                "index": [
                    "GCT",
                    "GCC",
                    "GCA",
                    "GCG",
                    "TGC",
                    "TGT",
                    "GAT",
                    "GAC",
                    "GAA",
                    "GAG",
                    "TTT",
                    "TTC",
                    "GGT",
                    "GGC",
                    "GGA",
                    "GGG",
                    "CAT",
                    "CAC",
                    "ATA",
                    "ATC",
                    "ATT",
                    "AAA",
                    "AAG",
                    "CTA",
                    "CTC",
                    "CTG",
                    "CTT",
                    "TTA",
                    "TTG",
                    "ATG",
                    "AAC",
                    "AAT",
                    "CCT",
                    "CCC",
                    "CCA",
                    "CCG",
                    "CAA",
                    "CAG",
                    "CGT",
                    "CGC",
                    "CGA",
                    "CGG",
                    "AGA",
                    "AGG",
                    "TCT",
                    "TCC",
                    "TCA",
                    "TCG",
                    "AGC",
                    "AGT",
                    "ACA",
                    "ACC",
                    "ACG",
                    "ACT",
                    "GTT",
                    "GTC",
                    "GTA",
                    "GTG",
                    "TGG",
                    "TAT",
                    "TAC",
                ],
                "columns": [
                    "Ala",
                    "Cys",
                    "Asp",
                    "Glu",
                    "Phe",
                    "Gly",
                    "His",
                    "Ile",
                    "Lys",
                    "Leu",
                    "Met",
                    "Asn",
                    "Pro",
                    "Gln",
                    "Arg",
                    "Ser",
                    "Thr",
                    "Val",
                    "Trp",
                    "Tyr",
                ],
                "data": [
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 7, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                ],
                "index_names": [None],
                "column_names": [None],
            },
        )
    ],
)
def test_get_substitution_counts(
    mock_all_substitutions, expected_aa_sub_matrix, expected_codon_sub_matrix
):
    """Test 'get_substitution_counts()' method should succeed and return expected dictionaries."""
    # ... given
    # ... mocked substitution errors DataFrame
    # ... expected result objects of DataFrame type
    # when ... we call `get_substitution_counts()`
    actual_aa_sub_matrix, actual_codon_sub_matrix = get_substitution_counts(
        subs_df=pd.DataFrame.from_dict(mock_all_substitutions)
    )
    # then ... the expected dictionary should be returned
    assert type(actual_aa_sub_matrix) == pd.DataFrame
    pd.testing.assert_frame_equal(
        actual_aa_sub_matrix,
        pd.DataFrame.from_dict(expected_aa_sub_matrix, orient="tight"),
    )
    pd.testing.assert_frame_equal(
        actual_codon_sub_matrix,
        pd.DataFrame.from_dict(expected_codon_sub_matrix, orient="tight"),
    )


@pytest.mark.parametrize(
    "expected_image_file, expected_codon_sub_matrix",
    [
        (
            "deTEL/eTEL/tests/resources/expected_image_heatmap.png",
            {
                "index": [
                    "GCT",
                    "GCC",
                    "GCA",
                    "GCG",
                    "TGC",
                    "TGT",
                    "GAT",
                    "GAC",
                    "GAA",
                    "GAG",
                    "TTT",
                    "TTC",
                    "GGT",
                    "GGC",
                    "GGA",
                    "GGG",
                    "CAT",
                    "CAC",
                    "ATA",
                    "ATC",
                    "ATT",
                    "AAA",
                    "AAG",
                    "CTA",
                    "CTC",
                    "CTG",
                    "CTT",
                    "TTA",
                    "TTG",
                    "ATG",
                    "AAC",
                    "AAT",
                    "CCT",
                    "CCC",
                    "CCA",
                    "CCG",
                    "CAA",
                    "CAG",
                    "CGT",
                    "CGC",
                    "CGA",
                    "CGG",
                    "AGA",
                    "AGG",
                    "TCT",
                    "TCC",
                    "TCA",
                    "TCG",
                    "AGC",
                    "AGT",
                    "ACA",
                    "ACC",
                    "ACG",
                    "ACT",
                    "GTT",
                    "GTC",
                    "GTA",
                    "GTG",
                    "TGG",
                    "TAT",
                    "TAC",
                ],
                "columns": [
                    "Ala",
                    "Cys",
                    "Asp",
                    "Glu",
                    "Phe",
                    "Gly",
                    "His",
                    "Ile",
                    "Lys",
                    "Leu",
                    "Met",
                    "Asn",
                    "Pro",
                    "Gln",
                    "Arg",
                    "Ser",
                    "Thr",
                    "Val",
                    "Trp",
                    "Tyr",
                ],
                "data": [
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 7, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                ],
                "index_names": [None],
                "column_names": [None],
            },
        )
    ],
)
def test_plot_heatmap(
    tmp_path, mock_aa_bounds, expected_image_file, expected_codon_sub_matrix
):
    """Test 'plot_heatmap()' method should succeed and write image file correctly."""
    # ... given
    # ... a temporary directory unique to the test invocation
    d = tmp_path / "etel_output"
    d.mkdir()
    actual_image_file: Path = d / "heatmap.png"

    # when ... we call `plot_heatmap()`
    plot_heatmap(
        count_array=pd.DataFrame.from_dict(expected_codon_sub_matrix, orient="tight"),
        output_file_p=actual_image_file,
        aabounds=mock_aa_bounds,
        colmap="Reds",
        log=True,
    )
    # then ... the correct image file should be created
    assert (
        compare_images(f"{actual_image_file}", f"{expected_image_file}", 0.001) is None
    )


@pytest.mark.parametrize(
    "expected_codon_counts",
    [
        {
            "index": ["AGA", "CAT", "ATG"],
            "columns": [
                CsvFileOutputColumnNames.TOTAL_COUNT,
                CsvFileOutputColumnNames.ERROR_COUNT,
                CsvFileOutputColumnNames.DETECTION_RATE,
                CsvFileOutputColumnNames.BASE_COUNT,
                "subs",
                "codon",
                "aa",
                "log_detection_rate",
            ],
            "data": [
                [
                    np.nan,
                    1,
                    0.0017035775127768,
                    587.0,
                    1.0,
                    "AGA",
                    "Arg",
                    -2.7686381012476224,
                ],
                [
                    np.nan,
                    7,
                    0.0292887029288702,
                    239.0,
                    7.0,
                    "CAT",
                    "His",
                    -1.5332998609338822,
                ],
                [
                    np.nan,
                    3,
                    0.0163043478260869,
                    184.0,
                    3.0,
                    "ATG",
                    "Met",
                    -1.7876965682898756,
                ],
            ],
            "index_names": [None],
            "column_names": [None],
        }
    ],
)
def test_get_all_codon_count(
    mock_codon_count_dict_df, mock_substitution_df, expected_codon_counts
):
    """Test 'get_all_codon_count()' method should succeed and return expected pandas DataFrame."""
    # ... given
    # ... expected codon count DataFrame
    # when ... we call `get_all_codon_count()`
    actual_all_codon_counts: pd.DataFrame = get_all_codon_count(
        cc_dict={
            "PXD018591": pd.DataFrame.from_dict(
                data=mock_codon_count_dict_df, orient="tight"
            )
        },
        subs_dict={
            "PXD018591": pd.DataFrame.from_dict(
                data=mock_substitution_df, orient="tight"
            )
        },
    )
    # then ... the expected DataFrame should be returned
    assert type(actual_all_codon_counts) == pd.DataFrame
    expected_all_codon_counts = pd.DataFrame.from_dict(
        data=expected_codon_counts, orient="tight"
    )
    pd.testing.assert_frame_equal(actual_all_codon_counts, expected_all_codon_counts)


@pytest.mark.parametrize(
    "expected_image_file",
    ["deTEL/eTEL/tests/resources/expected_image_detection_rate_plot.png"],
)
def test_plot_detection_rate(
    tmp_path,
    mock_all_codon_counts,
    mock_all_substitutions,
    mock_aa_bounds,
    expected_image_file,
):
    """Test 'plot_detection_rate()' method should succeed and write image file correctly."""
    # ... given
    # ... a temporary directory unique to the test invocation
    d = tmp_path / "etel_output"
    d.mkdir()
    actual_image_file: Path = d / "plot_detection_rate.png"

    # when ... we call `plot_detection_rate()`
    plot_detection_rate(
        output_file_p=actual_image_file,
        all_codon_counts=pd.DataFrame.from_dict(
            data=mock_all_codon_counts, orient="tight"
        ),
        all_substitutions=pd.DataFrame.from_dict(mock_all_substitutions),
        aabounds=mock_aa_bounds,
    )
    # then ... the correct image file should be created
    assert compare_images(f"{actual_image_file}", f"{expected_image_file}", 1.5) is None
