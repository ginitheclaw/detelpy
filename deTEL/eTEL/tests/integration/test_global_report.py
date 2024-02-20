from pathlib import Path

import pytest
from matplotlib.testing.compare import compare_images

from deTEL.eTEL.workflow.global_report import generate_global_report


@pytest.mark.parametrize(
    "substitution_folder_p, input_cds_file, output_prefix, expected_heatmap_file, expected_boxplot_file, expected_histogram_file",
    [
        (
            Path("deTEL/tests/fixtures/PXD018591/etel_output"),
            "deTEL/tests/resources/s228c_orf_cds.fasta",
            "PXD018591",
            "deTEL/eTEL/tests/resources/expected_image_heatmap.png",
            "deTEL/eTEL/tests/resources/expected_image_detection_rate_plot.png",
            "deTEL/eTEL/tests/resources/expected_image_position_hist.png",
        ),
    ],
)
def test_generate_global_report(
    tmp_path,
    substitution_folder_p,
    input_cds_file,
    output_prefix,
    expected_heatmap_file,
    expected_boxplot_file,
    expected_histogram_file,
):
    """Test 'generate_global_report()' method should succeed and write image file correctly."""
    # ... given
    # ... a temporary directory unique to the test invocation
    # ... an output prefix, which is usually the PRIDE dataset access, e.g. PXD018591
    # ... a substitution output folder
    report_output_path = tmp_path / "etel_output"
    report_output_path.mkdir()

    # when ... we call `generate_global_report()`
    generate_global_report(
        substitution_input_folder_p=substitution_folder_p,
        report_output_folder_p=report_output_path,
        cds_file_path=input_cds_file,
        dataset_id=output_prefix,
    )
    # then ... the correct images file should be created
    actual_heatmap_file: Path = report_output_path / f"{output_prefix}_heatmap.png"
    assert (
        compare_images(f"{actual_heatmap_file}", f"{expected_heatmap_file}", 2.5)
        is None
    )
    actual_boxplot_file: Path = (
        report_output_path / f"{output_prefix}_detection_rate_plot.png"
    )
    assert (
        compare_images(f"{actual_boxplot_file}", f"{expected_boxplot_file}", 2.5)
        is None
    )
    actual_histogram_file: Path = (
        report_output_path / f"{output_prefix}_position_hist.png"
    )
    assert (
        compare_images(f"{actual_histogram_file}", f"{expected_histogram_file}", 2.5)
        is None
    )
