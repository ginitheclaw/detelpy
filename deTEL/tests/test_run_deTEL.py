import os
from unittest import mock
from unittest.mock import call, patch

import pytest

from ..eTEL.workflow.eTEL import ETelRunner
from ..mTEL import mTEL
from ..rTEL.open_search import OpenSearchRunner


@pytest.mark.parametrize(
    "fasta_database_file",
    ["deTEL/tests/resources/s228c_orf_cds.fasta"],
)
def test_etel_without_generate_report_option_should_succeed(
    tmp_path, mock_logger_etelpy, fasta_database_file
):
    """Test ETelRunner without report option should succeed and run from start to end."""
    # ... given
    # ... a temporary directory unique to the test invocation
    # ... a patched logger
    report_output_path = tmp_path / "etel_output"
    report_output_path.mkdir()
    runner_instance = ETelRunner()
    # when ... we call `ETelRunner.run()`
    runner_instance.run(
        [
            "-f",
            f"{fasta_database_file}",
            "-psm",
            "deTEL/tests/resources/psm.tsv",
            "-o",
            f"{report_output_path}",
            "-p",
            "PXD018591",
            "-s",
            "deTEL/tests/resources/results_ionquant2",
        ]
    )
    # then ... the correct logs should be written
    mock_logger_etelpy.info.assert_has_calls(
        [
            call("Running eTEL workflow..."),
            call(
                "----Setup-----------------------------------------------------------"
            ),
            call(f"FASTA database file: {fasta_database_file}"),
        ]
    )


@pytest.mark.parametrize(
    "fasta_database_file",
    ["deTEL/tests/resources/s228c_orf_cds.fasta"],
)
@patch("deTEL.eTEL.workflow.extract_peptides.init_logger")
@patch("deTEL.eTEL.workflow.extract_peptides.ms_deisotope.MSFileLoader")
@patch("deTEL.eTEL.workflow.substitution_report.init_logger")
@patch("deTEL.eTEL.workflow.global_report.init_logger")
@patch("deTEL.eTEL.workflow.substitution_report.iplot")
def test_etel_with_generate_report_option_should_succeed(
    mock_ep_logger,
    mock_ms_deisotope,
    mock_sr_logger,
    mock_gr_logger,
    mock_spectrum_utils_iplot,
    tmp_path,
    mock_logger_etelpy,
    fasta_database_file,
):
    """Test ETelRunner with report option should succeed and run from start to end."""
    # ... given
    # ... a temporary directory unique to the test invocation
    # ... a patched logger
    report_output_path = tmp_path / "etel_output"
    report_output_path.mkdir()
    runner_instance = ETelRunner()
    # when ... we call `ETelRunner.run()`
    runner_instance.run(
        [
            "-f",
            "deTEL/tests/resources/s228c_orf_cds.fasta",
            "-psm",
            "deTEL/tests/resources/psm.tsv",
            "-o",
            f"{report_output_path}",
            "-p",
            "PXD018591",
            "-s",
            "deTEL/tests/fixtures/PXD018591/rtel_output",
            "--generate-report",
            "-r",
            "deTEL/tests/fixtures/PXD018591",
        ]
    )
    # then ... the correct logs should be written
    mock_logger_etelpy.info.assert_has_calls(
        [
            call("Running eTEL workflow..."),
            call(
                "----Setup-----------------------------------------------------------"
            ),
            call(f"FASTA database file: {fasta_database_file}"),
        ]
    )


def test_mtel_should_succeed(tmp_path, mock_logger_mtelpy):
    """Test mTEL.run should succeed and run from start to end."""
    # ... given
    # ... a temporary directory unique to the test invocation
    # ... a patched logger
    mtel_output_path = tmp_path / "mtel_output"
    mtel_output_path.mkdir()
    # when ... we call `mtel.run()`
    mTEL.run(
        [
            "-f",
            "deTEL/tests/resources/results_ionquant2",
            "-r",
            "deTEL/tests/resources/tRNA_count/yeast_tRNA_count.csv",
            "-o",
            f"{mtel_output_path}",
            "-s",
            "250",
            "-p",
            "100",
            "-c",
            "4.2e-17",
            "-t",
            "10",
            "-b",
            "100",
            "-nb",
            "-1",
            "-a",
            "n",
        ]
    )
    # then ... the correct logs should be written
    mock_logger_mtelpy.info.assert_has_calls(
        [
            call("Running mTEL..."),
            call(
                "---Program settings start-------------------------------------------"
            ),
            call(
                "Folder with codon_count and error files: deTEL/tests/resources/results_ionquant2"
            ),
        ]
    )


def test_rtel_with_help_option():
    """Test rTEL mode with the help option given."""
    # ... given
    # ... the rTEL module

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        OpenSearchRunner().run(["--help"])
    # then ... a system exit should be raised with an exit code of zero
    assert err.value.code == 0


@mock.patch.dict(os.environ, {"PATH": ""})
def test_rtel_with_no_fragpip_installation_path_should_fail():
    """Test rTEL with no FragPip installed should fail."""
    # ... given
    # ... a SYSTEM PATH is set to an empty string

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        runner_instance = OpenSearchRunner()
        with patch.object(runner_instance, "logger") as mocked_instance_logger:
            runner_instance.run(
                [
                    "deTEL/tests/resources/s228c_orf_aa_decoys.fasta",
                    "deTEL/tests/resources/RAW",
                ]
            )
    # then ... a system exit should be raised with an exit code of one
    assert err.value.code == 1
    # and then ... the correct messages should be logged
    mocked_instance_logger.error.assert_called_with(
        "Could not find any fragpipe installation in your system PATH. Please make sure you have "
        "fragpipe installed correctly! Exiting program now."
    )


@mock.patch.dict(os.environ, {"PATH": ""})
def test_rtel_should_read_fragpipe_install_path_from_optional_argument_and_fail_with_does_not_exist_error():
    """Test rTEL should fail with FragPipe installation path does not exist."""
    # ... given
    # ... a SYSTEM PATH is set to an empty string
    # ... the fragpipe binary folder provided by optional argument --fragpipe_bin

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        runner_instance = OpenSearchRunner()
        with patch.object(runner_instance, "logger") as mocked_instance_logger:
            runner_instance.run(
                [
                    "deTEL/tests/resources/s228c_orf_aa_decoys.fasta",
                    "deTEL/tests/resources/RAW",
                    "--fragpipe_bin",
                    "blah",
                ]
            )
    # then ... a system exit should be raised with an exit code of one
    assert err.value.code == 1
    # and then ... the correct messages should be logged
    mocked_instance_logger.error.assert_called_with(
        "Provided or configured FragPipe binary folder does not exist: blah! Exiting program now."
    )


@pytest.mark.parametrize(
    "fragpipe_install_path, expected_error_msg",
    [
        (
            "deTEL/rTEL/tests/resources/binaries/fragpipe/bin",
            "Provided or configured FragPipe binary folder does not exist: deTEL/rTEL/tests/resources/binaries/fragpipe/bin! Exiting program now.",
        ),
        (
            "/home/user/detelpy/testing/binaries/fragpipe_20_0/bin",
            "Provided or configured FragPipe binary folder does not exist: /home/user/detelpy/testing/binaries/fragpipe_20_0/bin! Exiting program now.",
        ),
        (
            "C:\\Program Files (x86)\\fragpipe_20_0\\bin",
            "Provided or configured FragPipe binary folder does not exist: C:\\Program Files (x86)\\fragpipe_20_0\\bin! Exiting program now.",
        ),
    ],
)
@mock.patch.dict(os.environ, {"PATH": ""})
def test_rtel_should_read_fragpipe_install_path_from_optional_argument(
    fragpipe_install_path, expected_error_msg
):
    """Test rTEL should fail with tool path for philosopher not found."""
    # ... given
    # ... a SYSTEM PATH is set to an empty string
    # ... the fragpipe binary folder provided by optional argument --fragpipe_bin

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        runner_instance = OpenSearchRunner()
        with patch.object(runner_instance, "logger") as mocked_instance_logger:
            runner_instance.run(
                [
                    "deTEL/tests/resources/s228c_orf_aa_decoys.fasta",
                    "deTEL/tests/resources/RAW",
                    "--fragpipe_bin",
                    f"{fragpipe_install_path}",
                ]
            )
    # then ... a system exit should be raised with an exit code of one
    assert err.value.code == 1
    # and then ... the correct messages should be logged
    mocked_instance_logger.error.assert_called_with(expected_error_msg)


@mock.patch.dict(
    os.environ, {"PATH": "deTEL/rTEL/tests/resources/binaries/fragpipe/bin"}
)
def test_rtel_initial_check_should_fail():
    """Test rTEL should fail at the initial check phase."""
    # ... given
    # ... a SYSTEM PATH which contains a valid fragpipe path

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        runner_instance = OpenSearchRunner()
        with patch.object(runner_instance, "logger") as mocked_instance_logger:
            runner_instance.run(
                [
                    "deTEL/tests/resources/s228c_orf_aa_decoys.fasta",
                    "deTEL/tests/resources/RAW",
                ]
            )
    # then ... a system exit should be raised with an exit code of one
    assert err.value.code == 1
    # and then ... the correct messages should be logged
    mocked_instance_logger.info.assert_has_calls(
        [
            call("Running rTEL workflow..."),
            call("Step: Validating provided FragPipe installation folder..."),
        ]
    )
    mocked_instance_logger.error.assert_called_with(
        "Provided or configured FragPipe binary folder does not exist: deTEL/rTEL/tests/resources/binaries/fragpipe/bin! Exiting program now."
    )
