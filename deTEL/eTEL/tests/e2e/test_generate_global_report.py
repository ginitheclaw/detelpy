from pathlib import Path

import pytest
from matplotlib.testing.compare import compare_images

from deTEL.eTEL.workflow.global_report import main


def test_main_should_fail_with_argument_parser_error_and_raise_system_exit():
    """Test 'main' method should fail and raise error."""
    # when ... we call `main()` with NO arguments provided
    # then ... it should raise an exception
    with pytest.raises(SystemExit):
        main([])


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
def test_main(
    tmp_path,
    capsys,
    substitution_folder_p,
    input_cds_file,
    output_prefix,
    expected_heatmap_file,
    expected_boxplot_file,
    expected_histogram_file,
):
    """Test 'main' method should succeed and return expected results."""
    # ... given
    # ... a temporary directory unique to the test invocation
    output_folder = tmp_path / "report"
    output_folder.mkdir()

    # when ... we call `main()` the main function
    main(
        [
            "-b",
            "PXD018591",
            "-s",
            f"{substitution_folder_p}",
            "-f",
            f"{input_cds_file}",
            "-o",
            f"{output_folder}",
        ]
    )
    # then ... it should run fine and created the expected output files
    actual_image_files: list = list(output_folder.iterdir())
    assert len(actual_image_files) == 3
    for actual_image_file in actual_image_files:
        if "position_hist" in actual_image_file.name:
            expected_file = expected_histogram_file
        elif "heatmap" in actual_image_file.name:
            expected_file = expected_heatmap_file
        else:
            expected_file = expected_boxplot_file
        assert compare_images(f"{expected_file}", f"{actual_image_file}", 2.5) is None
