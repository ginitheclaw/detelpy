import os
from unittest import mock
from unittest.mock import patch, call

import pytest

from ..mTEL import mTEL
from ..eTEL.workflow import eTEL
from ..rTEL.open_search import OpenSearchRunner


# def test_eTEL():
#     eTEL.run(['-f', 'deTEL/tests/resources/s228c_orf_cds.fasta', '-psm', 'deTEL/tests/resources/psm.tsv', '-o', 'deTEL/tests/output', '-decoy', 'rev_', '-p', 'substitutions', '-tol', '0.005', '-TEST', '-1'])
#     assert True
#
#
# def test_mTEL():
#     mTEL.run(['-f', 'deTEL/tests/resources/results_ionquant2', '-r', 'deTEL/tests/resources/tRNA_count/yeast_tRNA_count.csv', '-o', 'deTEL/tests/output', '-s', '250', '-p', '100', '-c', '4.2e-17', '-t', '10', '-b', '100', '-nb', '-1', '-a', 'n'])
#     assert True


def test_rtel_with_help_option():
    """Run rTEL mode with the help option given."""
    # ... given
    # ... the rTEL module

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        OpenSearchRunner().run(['--help'])
    # then ... a system exit should be raised with an exit code of zero
    assert err.value.code == 0


@mock.patch.dict(os.environ, {'PATH': ''})
def test_rtel_with_no_fragpip_installation_path_should_fail():
    # ... given
    # ... a SYSTEM PATH is set to an empty string

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        runner_instance = OpenSearchRunner()
        with patch.object(runner_instance, 'logger') as mocked_instance_logger:
            runner_instance.run(['deTEL/tests/resources/s228c_orf_aa_decoys.fasta', 'deTEL/tests/resources/RAW'])
    # then ... a system exit should be raised with an exit code of one
    assert err.value.code == 1
    # and then ... the correct messages should be logged
    mocked_instance_logger.error.assert_called_with(
        "Could not find any fragpipe installation in your system PATH. Please make sure you have "
        "fragpipe installed correctly! Exiting program now."
    )


@mock.patch.dict(os.environ, {'PATH': ''})
def test_rtel_should_read_fragpipe_install_path_from_optional_argument_and_fail_with_does_not_exist_error():
    # ... given
    # ... a SYSTEM PATH is set to an empty string
    # ... the fragpipe binary folder provided by optional argument --fragpipe_bin

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        runner_instance = OpenSearchRunner()
        with patch.object(runner_instance, 'logger') as mocked_instance_logger:
            runner_instance.run(['deTEL/tests/resources/s228c_orf_aa_decoys.fasta', 'deTEL/tests/resources/RAW', '--fragpipe_bin', 'blah'])
    # then ... a system exit should be raised with an exit code of one
    assert err.value.code == 1
    # and then ... the correct messages should be logged
    mocked_instance_logger.error.assert_called_with(
        "Provided or configure fragpipe binary folder does not exist! Exiting program now."
    )


@mock.patch.dict(os.environ, {'PATH': ''})
def test_rtel_should_read_fragpipe_install_path_from_optional_argument():
    # ... given
    # ... a SYSTEM PATH is set to an empty string
    # ... the fragpipe binary folder provided by optional argument --fragpipe_bin

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        runner_instance = OpenSearchRunner()
        with patch.object(runner_instance, 'logger') as mocked_instance_logger:
            runner_instance.run(['deTEL/tests/resources/s228c_orf_aa_decoys.fasta', 'deTEL/tests/resources/RAW', '--fragpipe_bin', 'deTEL/rTEL/tests/resources/binaries/fragpipe/bin'])
    # then ... a system exit should be raised with an exit code of one
    assert err.value.code == 1
    # and then ... the correct messages should be logged
    mocked_instance_logger.error.assert_called_with(
        "Could not determine a valid tool path for tool philosopher!"
    )


@mock.patch.dict(os.environ, {'PATH': 'deTEL/rTEL/tests/resources/binaries/fragpipe'})
def test_rtel_initial_check_should_fail():
    # ... given
    # ... a SYSTEM PATH which contains a valid fragpipe path

    # when ... we call `OpenSearchRunner().run()`
    with pytest.raises(SystemExit) as err:
        runner_instance = OpenSearchRunner()
        with patch.object(runner_instance, 'logger') as mocked_instance_logger:
            runner_instance.run(['deTEL/tests/resources/s228c_orf_aa_decoys.fasta', 'deTEL/tests/resources/RAW'])
    # then ... a system exit should be raised with an exit code of one
    assert err.value.code == 1
    # and then ... the correct messages should be logged
    mocked_instance_logger.info.assert_has_calls(
        [
            call('Running rTEL workflow...'),
            call('Step: Running initial checks...')
        ]
    )
    mocked_instance_logger.error.assert_called_with(
        "Could not determine a valid tool path for tool philosopher!"
    )
