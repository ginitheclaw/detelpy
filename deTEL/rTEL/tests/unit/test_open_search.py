from pathlib import Path, PosixPath
from unittest.mock import patch

import pytest

from deTEL.rTEL import SequenceType
from deTEL.rTEL.open_search import OpenSearchRunner, determine_sequence_type


@pytest.mark.parametrize(
    "system_paths, expected_result",
    [
        (
            "/philosopher/:/fragpipe/bin/:/usr/local/openjdk-11/bin:/usr/local/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin",
            "/fragpipe",
        ),
        (
            "/home/username/fragpipe/tools/philosopher/:/home/username/fragpipe/bin/:/usr/local/openjdk-11/bin:/usr/local/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin",
            "/home/username/fragpipe",
        ),
        (
            "/usr/local/openjdk-11/bin:/usr/local/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/home/username/detelpy/testing/binaries/fragpipe_21_1/bin",
            "/home/username/detelpy/testing/binaries/fragpipe_21_1",
        ),
    ],
)
@patch("pathlib.Path.iterdir")
@patch("pathlib.Path.exists")
def test_read_system_paths_should_return_single_fragpipe_path(mock_path_exists, mock_path_iterdir, system_paths, expected_result):
    """Test 'read_system_paths' method should succeed and return expected result."""
    # ... given
    # ... a system path
    # ... several calls mocked

    # when ... we call `read_system_paths()`
    mock_path_exists.return_value = True
    mock_path_iterdir.return_value = iter([Path("bin"), Path("lib"), Path("tools")])
    actual: Path = OpenSearchRunner().read_system_paths(system_paths)

    # then ... the correct result should be returned
    assert f"{actual}" == expected_result


@pytest.mark.parametrize(
    "system_paths",
    ["", "/usr/local/bin"],
)
def test_read_system_paths_should_exit(system_paths):
    """Test 'read_system_paths' method should exit if fragpipe install path not exists."""
    # ... given
    # ... a system path

    # when ... we call `read_system_paths()`
    # then ... a system exit should be raised
    with pytest.raises(SystemExit):
        OpenSearchRunner().read_system_paths(system_paths)


@pytest.mark.parametrize(
    "fragpipe_install_folder, expected_result",
    [
        (
            Path("deTEL/rTEL/tests/resources/binaries/fragpipe"),
            {
                "msfragger-dir": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/MSFragger-3.4"),
                "msfragger-jar": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/MSFragger-3.4/MSFragger-3.4.jar"),
                "javacpp": "deTEL/rTEL/tests/resources/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/javacpp-linux-x86_64.jar:deTEL/rTEL/tests/resources/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/javacpp-windows-x86_64.jar:deTEL/rTEL/tests/resources/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/javacpp.jar:deTEL/rTEL/tests/resources/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/openblas-linux-x86_64.jar:deTEL/rTEL/tests/resources/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/openblas-windows-x86_64.jar:deTEL/rTEL/tests/resources/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/openblas.jar",
                "ptmshepherd": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/ptmshepherd-1.2.6.jar"),
                "ionquant": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/ionquant-1.7.17.jar"),
                "crystalc": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/original-crystalc-1.4.2.jar"),
                "batmass-io": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/batmass-io-1.23.6.jar"),
                "grppr": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/grppr-0.3.23.jar"),
                "commons-math3": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/commons-math3-3.6.1.jar"),
                "smile-core": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/smile-core-2.6.0.jar"),
                "smile-math": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/tools/smile-math-2.6.0.jar"),
                "antlr4-runtime": PosixPath("deTEL/rTEL/tests/resources/binaries/fragpipe/lib/antlr4-runtime-4.7.2.jar")
            },
        ),
    ],
)
def test_determine_tool_paths(fragpipe_install_folder, expected_result):
    """Test 'inference_model_with_go_one' method should succeed and return expected results."""
    # ... given
    # ... the fragpipe_install_folder as Path object

    # when ... we call `read_system_paths()`
    actual: dict = OpenSearchRunner().determine_tool_paths(fragpipe_install_folder)

    # then ... the correct result should be returned
    assert actual == expected_result


@pytest.mark.parametrize(
    "fasta_input_file, expected_result",
    [
        (
            Path("deTEL/tests/resources/s228c_orf_aa_decoys.fasta"),
            SequenceType.PEPTIDE
        ),
(
            Path("deTEL/tests/resources/s228c_orf_cds.fasta"),
            SequenceType.NUCLEOTIDE
        ),
    ],
)
def test_determine_sequence_type(fasta_input_file, expected_result):
    actual = determine_sequence_type(fasta_input_file)
    assert actual == expected_result
