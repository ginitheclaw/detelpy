"""test fixtures."""
import pytest


@pytest.fixture
def mock_logger_mtelpy(mocker):  # noqa: D103
    return mocker.patch("deTEL.mTEL.mTEL.logger")


@pytest.fixture
def mock_logger_etelpy(mocker):  # noqa: D103
    return mocker.patch("deTEL.eTEL.workflow.eTEL.logger")
