from pathlib import Path

import pytest
from matplotlib.testing.compare import compare_images
from pandas import DataFrame as pd

from deTEL.eTEL.workflow.dataset_report import (
    plot_codon_counts,
    plot_hyperscore_distribution,
    plot_peptide_hist,
)


@pytest.mark.parametrize(
    "expected_image_file",
    ["deTEL/eTEL/tests/resources/expected_image_codon_counts.png"],
)
def test_plot_codon_counts(tmp_path, mock_codon_counts, expected_image_file):
    """Test 'plot_codon_counts()' method should succeed and write image file correctly."""
    # ... given
    # ... a temporary directory unique to the test invocation
    d = tmp_path / "etel_output"
    d.mkdir()
    actual_image_file: Path = d / "codon_counts.png"

    # when ... we call `plot_codon_counts()`
    plot_codon_counts(
        codon_counts=pd.from_dict(mock_codon_counts),
        output_file_path=Path(f"{actual_image_file}"),
    )
    # then ... the correct image file should be created
    assert (
        compare_images(f"{actual_image_file}", f"{expected_image_file}", 0.001) is None
    )


@pytest.mark.parametrize(
    "expected_image_file",
    ["deTEL/eTEL/tests/resources/expected_image_peptide_counts.png"],
)
def test_plot_peptide_hist(tmp_path, mock_peptide_counts, expected_image_file):
    """Test 'plot_peptide_hist()' method should succeed and write image file correctly."""
    # ... given
    # ... a temporary directory unique to the test invocation
    d = tmp_path / "etel_output"
    d.mkdir()
    actual_image_file: Path = d / "peptide_counts.png"

    # when ... we call `plot_peptide_hist()`
    plot_peptide_hist(
        peptide_counts=pd.from_dict(mock_peptide_counts),
        output_file_path=Path(f"{actual_image_file}"),
    )
    # then ... the correct image file should be created
    assert (
        compare_images(f"{actual_image_file}", f"{expected_image_file}", 0.001) is None
    )


@pytest.mark.parametrize(
    "expected_image_file",
    ["deTEL/eTEL/tests/resources/expected_image_hyperscore_distribution.png"],
)
def test_plot_hyperscore_distribution(tmp_path, mock_psm_data, expected_image_file):
    """Test 'plot_hyperscore_distribution()' method should succeed and write image file correctly."""
    # ... given
    # ... a temporary directory unique to the test invocation
    d = tmp_path / "etel_output"
    d.mkdir()
    actual_image_file: Path = d / "hyperscore_distribution.png"

    # when ... we call `plot_hyperscore_distribution()`
    plot_hyperscore_distribution(
        psm_data=pd.from_dict(mock_psm_data),
        output_file_path=Path(f"{actual_image_file}"),
    )
    # then ... the correct image file should be created
    assert (
        compare_images(f"{actual_image_file}", f"{expected_image_file}", 0.001) is None
    )
