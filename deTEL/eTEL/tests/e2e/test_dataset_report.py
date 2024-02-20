import pytest
from matplotlib.testing.compare import compare_images

from deTEL.eTEL.workflow.dataset_report import main


def test_main_should_fail_with_argument_parser_error_and_raise_system_exit():
    """Test 'main' method should fail and raise error."""
    # when ... we call `main()` with NO arguments provided
    # then ... it should raise an exception
    with pytest.raises(SystemExit):
        main([])


@pytest.mark.parametrize(
    "expected_hyperscore_image_file, expected_code_counts_image_file, expected_peptide_counts_image_file",
    [
        (
            "deTEL/tests/fixtures/PXD018591/etel_output/PXD018591_hyperscore_distribution.png",
            "deTEL/tests/fixtures/PXD018591/etel_output/PXD018591_codon_counts.png",
            "deTEL/tests/fixtures/PXD018591/etel_output/PXD018591_peptide_counts.png",
        )
    ],
)
def test_main(
    tmp_path,
    capsys,
    expected_hyperscore_image_file,
    expected_code_counts_image_file,
    expected_peptide_counts_image_file,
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
            "-f",
            "deTEL/tests/fixtures/PXD018591",
            "-s",
            "deTEL/tests/fixtures/PXD018591/rtel_output",
            "-e",
            "deTEL/tests/fixtures/PXD018591/etel_output",
            "-o",
            f"{output_folder}",
        ]
    )
    # then ... it should run fine and created the expected output files
    actual_image_files: list = list(output_folder.iterdir())
    assert len(actual_image_files) == 3
    for actual_image_file in actual_image_files:
        if "codon_counts" in actual_image_file.name:
            expected_file = expected_code_counts_image_file
        elif "peptide_counts" in actual_image_file.name:
            expected_file = expected_peptide_counts_image_file
        else:
            expected_file = expected_hyperscore_image_file
        assert compare_images(f"{expected_file}", f"{actual_image_file}", 0.001) is None
    captured = capsys.readouterr()
    assert (
        captured.out
        == "Generating dataset report...\nbase_folder: PXD018591\nraw_file_folder_path: deTEL/tests/fixtures/PXD018591"
        "\netel_output_path: deTEL/tests/fixtures/PXD018591/etel_output"
        "\nopen_search_output_path: deTEL/tests/fixtures/PXD018591/rtel_output"
        f"\noutput_folder_p: {output_folder}"
        "\nFinished dataset report generation successfully.\n"
    )
