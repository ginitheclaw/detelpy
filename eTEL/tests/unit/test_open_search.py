from pathlib import Path, PosixPath

import pytest

from eTEL.open_search import OpenSearchRunner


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
    ],
)
def test_read_system_paths_should_return_single_fragpipe_path(system_paths, expected_result):
    """Test 'read_system_paths' method should succeed and return expected result."""
    # ... given
    # ... a system path

    # when ... we call `read_system_paths()`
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
            Path("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe"),
            {
                "msfragger-dir": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/MSFragger-3.4"),
                "msfragger-jar": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/MSFragger-3.4/MSFragger-3.4.jar"),
                "philosopher": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/philosopher_v5.0.0_linux_amd64"),
                "javacpp": "/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/javacpp-windows-x86_64.jar:/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/javacpp.jar:/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/javacpp-linux-x86_64.jar:/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/openblas-linux-x86_64.jar:/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/openblas-windows-x86_64.jar:/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/javacpp-presets-platform-1.5.6-bin/openblas.jar",
                "ptmshepherd": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/ptmshepherd-1.2.6.jar"),
                "ionquant": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/ionquant-1.7.17.jar"),
                "crystalc": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/original-crystalc-1.4.2.jar"),
                "batmass-io": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/batmass-io-1.23.6.jar"),
                "grppr": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/grppr-0.3.23.jar"),
                "commons-math3": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/commons-math3-3.6.1.jar"),
                "smile-core": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/smile-core-2.6.0.jar"),
                "smile-math": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/tools/smile-math-2.6.0.jar"),
                "antlr4-runtime": PosixPath("/Users/maxim/PycharmProjects/detelpy/eTEL/binaries/fragpipe/lib/antlr4-runtime-4.7.2.jar")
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
