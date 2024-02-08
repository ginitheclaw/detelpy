from pathlib import Path
from unittest import mock

import pytest
from pandas import DataFrame as pd

from deTEL.eTEL.workflow.extract_peptides import extract_peptides


@pytest.mark.parametrize(
    "input_folder, expected_results",
    [
        (
            "deTEL/tests/resources/RAW/PXD018591",
            [
                {
                    "rawfile_name": "Th-St_Gelbande01",
                    "scan_number": 8114,
                    "precursor_mass": 1537.7385,
                    "precursor_charge": 3,
                    "retention_time": 826.4302,
                    "origin": "R",
                    "destination": "T",
                    "peptide": "LHDrEESHFVNR",
                    "mod_loc": 3,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande01",
                    "scan_number": 8296,
                    "precursor_mass": 1537.7385,
                    "precursor_charge": 3,
                    "retention_time": 844.7934,
                    "origin": "H",
                    "destination": "D",
                    "peptide": "LHDREEShFVNR",
                    "mod_loc": 7,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande01",
                    "scan_number": 8408,
                    "precursor_mass": 1537.7385,
                    "precursor_charge": 3,
                    "retention_time": 855.9284,
                    "origin": "H",
                    "destination": "D",
                    "peptide": "LHDREEShFVNR",
                    "mod_loc": 7,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande01",
                    "scan_number": 8923,
                    "precursor_mass": 1537.7385,
                    "precursor_charge": 3,
                    "retention_time": 907.5074,
                    "origin": "H",
                    "destination": "D",
                    "peptide": "LHDREEShFVNR",
                    "mod_loc": 7,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande01",
                    "scan_number": 10804,
                    "precursor_mass": 1537.7385,
                    "precursor_charge": 3,
                    "retention_time": 1095.5708,
                    "origin": "H",
                    "destination": "D",
                    "peptide": "LhDREESHFVNR",
                    "mod_loc": 1,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande01",
                    "scan_number": 11653,
                    "precursor_mass": 1935.8632,
                    "precursor_charge": 2,
                    "retention_time": 1180.3453,
                    "origin": "M",
                    "destination": "T",
                    "peptide": "DYSTNTSGNINmPSPNPK",
                    "mod_loc": 11,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande04",
                    "scan_number": 8462,
                    "precursor_mass": 1537.7385,
                    "precursor_charge": 3,
                    "retention_time": 861.4657,
                    "origin": "H",
                    "destination": "D",
                    "peptide": "LHDREEShFVNR",
                    "mod_loc": 7,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande04",
                    "scan_number": 9084,
                    "precursor_mass": 1537.7385,
                    "precursor_charge": 3,
                    "retention_time": 923.7051,
                    "origin": "H",
                    "destination": "D",
                    "peptide": "LHDREEShFVNR",
                    "mod_loc": 7,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande04",
                    "scan_number": 10791,
                    "precursor_mass": 1537.7385,
                    "precursor_charge": 3,
                    "retention_time": 1095.0421,
                    "origin": "H",
                    "destination": "D",
                    "peptide": "LhDREESHFVNR",
                    "mod_loc": 1,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande04",
                    "scan_number": 11663,
                    "precursor_mass": 1935.8632,
                    "precursor_charge": 2,
                    "retention_time": 1182.4124,
                    "origin": "M",
                    "destination": "T",
                    "peptide": "DYSTNTSGNINmPSPNPK",
                    "mod_loc": 11,
                    "peak_list": [],
                },
                {
                    "rawfile_name": "Th-St_Gelbande04",
                    "scan_number": 11871,
                    "precursor_mass": 1935.8632,
                    "precursor_charge": 2,
                    "retention_time": 1203.1458,
                    "origin": "M",
                    "destination": "D",
                    "peptide": "DYSTNTSGNINmPSPNPK",
                    "mod_loc": 11,
                    "peak_list": [],
                },
            ],
        ),
    ],
)
def test_extract_peptides(
    mock_logger_extract_peptides,
    mock_psm_sub_error_data,
    input_folder,
    expected_results,
):
    """Test 'extract_peptides()' method should succeed and write image file correctly."""
    # ... given

    # when ... we call `extract_peptides()`
    with mock.patch("ms_deisotope.MSFileLoader"):
        actual_results = extract_peptides(
            raw_file_folder_path=Path(input_folder),
            psm_subs=pd.from_dict(mock_psm_sub_error_data),
        )
    # then ... the correct image file should be created
    assert actual_results == expected_results
