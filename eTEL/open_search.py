"""Implementation of the open search workflow using Python core functionality."""
import argparse
import copy
import fileinput
import glob
import logging
import os.path
import subprocess
import sys
from inspect import getsourcefile
from os.path import abspath
from pathlib import Path
from typing import List

EXITING_MSG = "Exiting program now."

EXPECTED_TOOL_VERSIONS: dict[str, str] = {
    "msfragger-jar": "3.4",
    "philosopher": "4.4.0",
    "javacpp": "1.5.6",
    "ptmshepherd": "1.2.5",
    "ionquant": "1.7.16",
    "crystalc": "1.4.2",
    "batmass-io": "1.23.6",
    "grppr": "0.3.23",
    "commons-math3": "3.6.1",
    "smile-core": "2.6.0",
    "smile-math": "2.6.0",
    "antlr4-runtime": "4.7.2",
}


def parse_args():
    """Parse and retrieve input arguments."""
    parser = argparse.ArgumentParser()
    parser.add_argument(dest="fasta", help="search database as codon fasta file", metavar="FILE")
    parser.add_argument(dest="raw_file_location", help="Mass spec RAW file location", metavar="DIR")
    parser.add_argument(
        "-c",
        "--num_threads",
        required=False,
        help="The number of threads used for processing by FragPipe",
        metavar="N",
        type=int,
        default=4,
    )
    parser.add_argument(
        "-p",
        "--output_dir_name",
        required=False,
        help="output folder name (created within the input folder)",
        default="output",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        required=False,
        help="Turns on verbosity.",
        default=False,
        action=argparse.BooleanOptionalAction,
    )
    parser.add_argument(
        "-iq",
        "--ionquant",
        required=False,
        help="Turns on the switch to run the additional IonQuant step.",
        default=False,
        action=argparse.BooleanOptionalAction,
    )

    return parser.parse_args()


class OpenSearchRunner(object):
    def __init__(self):
        self.logger = logging.getLogger("detelpy.open_search")
        file_handler = logging.StreamHandler()
        formatter = logging.Formatter("%(asctime)s:%(name)s:%(levelname)s: %(message)s")
        file_handler.setFormatter(formatter)
        self.logger.addHandler(file_handler)

    def run(self):
        """Main function."""
        args = parse_args()
        if args.verbose:
            self.logger.setLevel(logging.DEBUG)
        else:
            self.logger.setLevel(logging.INFO)

        self.logger.info("Running open_search workflow...")
        fasta_input_file = args.fasta  # input sequence database (FASTA formatted)
        raw_file_location_folder = Path(args.raw_file_location)
        working_directory = copy.copy(raw_file_location_folder)
        num_threads = args.num_threads
        output_dir_name = args.output_dir_name
        is_ionquant = args.ionquant
        # use pathlib to make folder Paths work system independent, on MacOS, Linux and Windows
        output_folder = raw_file_location_folder / output_dir_name
        try:
            self.step_prepare_output_folder(output_folder)
            script_file_path = abspath(getsourcefile(lambda: 0))
            root_folder = Path(Path(script_file_path).resolve().parent)
            open_search_config_file_path = root_folder / "configs/open_search.params"
            crystalc_config_file_path = root_folder / "configs/crystal-c.params"
            shepherd_config_file_path = root_folder / "configs/shepherd.config"
            #
            fragpipe_install_folder: Path = self.read_system_paths(os.environ["PATH"])
            tool_paths: dict = self.determine_tool_paths(fragpipe_install_folder)
            self.initial_checks(fasta_input_file, raw_file_location_folder, tool_paths)
            #
            self.step_prepare_opensearch_config_file(open_search_config_file_path, fasta_input_file, num_threads)
            os.chdir(f"{working_directory}")  # Change current working directory

            philosopher_exec: Path = tool_paths.get("philosopher") / "philosopher"
            self.step_clean_up_workspace(philosopher_exec)
            self.step_init_workspace(philosopher_exec)

            raw_files = self.step_find_raw_files(raw_file_location_folder)
            msfragger_exec: Path = tool_paths["msfragger-jar"]
            self.step_run_msfragger(
                config_file_path=open_search_config_file_path, raw_files=raw_files, tool_path=msfragger_exec
            )

            msfragger_tsv_files, msfragger_pep_xml_files = self.step_find_msfragger_output_files(
                raw_file_location_folder
            )

            self.step_prepare_crystalc_config_file(
                config_file=crystalc_config_file_path,
                fasta_input_file=fasta_input_file,
                num_threads=num_threads,
                raw_file_location=raw_file_location_folder,
                output_location=working_directory,
            )
            self.step_run_crystalc(
                config_file_path=crystalc_config_file_path,
                pep_xml_files=msfragger_pep_xml_files,
                tool_paths=tool_paths,
            )

            crystalc_output_files = self.step_run_find_command(folder=working_directory, file_suffix="_c.pepXML")
            #
            self.step_run_peptideprophet(philosopher_exec, crystalc_output_files, fasta_input_file)

            interact_path = working_directory / "interact.pep.xml"
            self.step_rewrite_pepxml(interact_path, fragpipe_install_folder, tool_paths)

            self.step_run_protein_prophet(philosopher_exec, interact_path)

            self.step_run_db_annotate(philosopher_exec, fasta_input_file)

            combined_path = working_directory / "combined.prot.xml"
            self.step_run_filtering(philosopher_exec, working_directory, combined_path)

            self.step_run_report(philosopher_exec)

            self.step_clean_up_workspace(philosopher_exec)

            psm_file_path = working_directory / "psm.tsv"
            self.step_prepare_shepherd_config_file(
                config_file=shepherd_config_file_path,
                fasta_input_file=fasta_input_file,
                raw_file_location=raw_file_location_folder,
                psm_file_path=psm_file_path,
            )
            self.step_run_ptm_shepherd(shepherd_config_file_path, tool_paths)

            if is_ionquant:
                self.step_run_ion_quant(
                    raw_file_location_folder=raw_file_location_folder,
                    psm_file_path=psm_file_path,
                    num_threads=num_threads,
                    pep_xml_files_files=[f"{item}" for item in msfragger_pep_xml_files],
                    tool_paths=tool_paths,
                )
        except Exception as err:
            self.logger.error("An unexpected error occurred.")
            self.step_move_all_but_raw_files(source=raw_file_location_folder, dst=output_folder)
            raise err
        finally:
            self.step_move_all_but_raw_files(source=raw_file_location_folder, dst=output_folder)

    def step_prepare_opensearch_config_file(self, config_file: Path, fasta_input_file: str, num_threads: str) -> None:
        """Prepare open search configuration file. Set path to input database and number of threads.

        :param config_file: Path to the pre-existing configuration to edit
        :param fasta_input_file: Database input file FASTA formatted.
        :param num_threads: Number of threads to be used for MSFragger.
        """
        self.logger.info("Step: Preparing open search config file...")
        with fileinput.input(files=(config_file,), inplace=True) as f:
            for line in f:
                if line.startswith("database_name"):
                    new_line = f"database_name = {fasta_input_file}\n"
                elif line.startswith("num_threads"):
                    new_line = f"num_threads = {num_threads}\n"
                else:
                    new_line = line
                print(new_line, end="")  # noqa: T201

    def step_prepare_shepherd_config_file(
        self, config_file: Path, fasta_input_file: str, raw_file_location: Path, psm_file_path: Path
    ) -> None:
        """Prepare shepherd configuration file. Set path to input database, PSM formatted file and
        RAW file location.

        :param config_file: Path to the pre-existing configuration to edit
        :param fasta_input_file: Database input file FASTA formatted.
        :param raw_file_location: Folder containing the RAW files downloaded from PRIDE.
        :param psm_file_path: PSM input file path.
        """
        self.logger.info("Step: Preparing Shepherd config file...")
        with fileinput.input(files=(config_file,), inplace=True) as f:
            for line in f:
                if line.startswith("database"):
                    new_line = f"database = {fasta_input_file}\n"
                elif line.startswith("dataset"):
                    new_line = f"dataset = dataset01 {psm_file_path} {raw_file_location}\n"
                else:
                    new_line = line
                print(new_line, end="")  # noqa: T201

    def step_prepare_crystalc_config_file(
        self,
        config_file: Path,
        fasta_input_file: str,
        num_threads: str,
        raw_file_location: Path,
        output_location: Path,
    ) -> None:
        """Prepare CrystalC configuration file.

        :param config_file: Path to the pre-existing configuration to edit
        :param fasta_input_file: Database input file, FASTA formatted.
        :param raw_file_location: Folder containing the RAW files downloaded from PRIDE.
        :param output_location: Path to the output folder.
        """
        self.logger.info("Step: Preparing CrystalC config file...")
        with fileinput.input(files=(config_file,), inplace=True) as f:
            for line in f:
                if line.startswith("fasta"):
                    new_line = f"fasta = {fasta_input_file}\n"
                elif line.startswith("thread"):
                    new_line = f"thread = {num_threads}\n"
                elif line.startswith("raw_file_location"):
                    new_line = f"raw_file_location = {raw_file_location}\n"
                elif line.startswith("output_location"):
                    new_line = f"output_location = {output_location}\n"
                else:
                    new_line = line
                print(new_line, end="")  # noqa: T201

    def step_prepare_output_folder(self, output_folder: Path) -> None:
        """Make sure that the provided output folder does exist and create it if needed."""
        self.logger.info("Step: Preparing output folder...")
        if not output_folder.exists():
            output_folder.mkdir(exist_ok=True)

    def run_subprocess(self, args: List[str]):
        """Generic function for running command line tools using Python's subprocess module.

        :param args: Provided tool command.
        """
        command = " ".join(args)
        self.logger.debug(f"Running: {command}")
        process = subprocess.Popen(args=args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)

        while True:
            return_code = process.poll()
            if return_code is not None:
                # Process has finished, read rest of the output
                for output in process.stdout.readlines():
                    self.logger.debug(output.strip())
                if return_code != 0:
                    self.logger.error(f"RETURN CODE: {return_code}")
                    for output in process.stderr.readlines():
                        self.logger.error(output.strip())
                break

    def step_clean_up_workspace(self, tool_path: Path):
        """Clean up the Philosopher workspace.
        Command: philosopher workspace --clean --nocheck

        :param tool_path: Path to the Philosopher binary.
        """
        self.logger.info("Step: Cleaning up workspace ...")
        self.run_subprocess([f"{tool_path}", "workspace", "--clean", "--nocheck"])

    def step_init_workspace(self, tool_path: Path):
        """Initialise the Philosopher workspace.
        Command: philosopher workspace --init --nocheck

        :param tool_path: Path to the Philosopher binary.
        """
        self.logger.info("Step: Initialising workspace...")
        self.run_subprocess([f"{tool_path}", "workspace", "--init", "--nocheck"])

    def step_run_msfragger(self, config_file_path: Path, raw_files: List[str], tool_path: Path):
        """
        Command:
            java -jar -Dfile.encoding=UTF-8 -Xmx217G ${MSFRAGGER} ${configs_dir}open_search.params ${raw_files[@]}

        :param config_file_path: Relative path to config file
        :param raw_files: List of raw files
        :param tool_path: Path to the MSFragger binary.
        """
        self.logger.info("Step: Running MSFragger...")
        self.run_subprocess(
            ["java", "-jar", "-Dfile.encoding=UTF-8", "-Xmx217G", f"{tool_path}", f"{config_file_path}"] + raw_files
        )

    def step_find_raw_files(self, raw_file_location_folder: Path) -> List[str]:
        """Please note that Path like objects will be converted into strings.

        :param raw_file_location_folder: Folder containing the RAW files downloaded from PRIDE.
        :return: List of identified file paths - string formatted.
        """
        self.logger.info("Step: Identifying RAW files...")
        result = [
            f"{item}" for item in raw_file_location_folder.iterdir() if item.is_file() and item.name.endswith(".raw")
        ]
        self.logger.debug(f"Found the following RAW files: {result}")
        return result

    def step_move_files(self, dst: Path, source_files: List[Path]):
        """Move source files to the specified destination.

        :param dst: Destination, source files will be moved to
        :param source_files: Source files as Path objects.
        """
        self.logger.info(f"Moving files {source_files} into folder {dst}")
        for source_file in source_files:
            file_name = os.path.basename(source_file)
            destination = dst / file_name
            if not destination.exists():
                source_file.replace(destination)

    def step_move_all_but_raw_files(self, source: Path, dst: Path):
        """Move all result files expect the RAW files to the provided destination.

        :param source: Source directory to look at for output files.
        :param dst: Destination, source files will be moved to
        """
        source_files: List[Path] = [
            item for item in source.iterdir() if item.is_file() and not item.name.endswith(".raw")
        ]
        num_result_files = len(source_files)
        if num_result_files > 0:
            self.logger.info(f"Step: Moving all {len(source_files)} results files into folder {dst}")
            for source_file in source_files:
                file_name = os.path.basename(source_file)
                destination = dst / file_name
                if not destination.exists():
                    source_file.replace(destination)

    def step_run_crystalc(self, config_file_path: Path, pep_xml_files: List[Path], tool_paths: dict):
        """
        Command:
            for raw_file in "${raw_files[@]}"
                $dry || java -Dbatmass.io.libs.thermo.dir=${MSFRAGGER_DIR}ext/thermo -Xmx217G -cp ${CRYSTALC}:${BATMASS_IO}:${GRPPR} crystalc.Run $crystalc_in $crystalc_out
            done

        :param config_file_path: Relative path to config file.
        :param pep_xml_files: List of pep_xml formatted files.
        :param tool_paths: Tool path dictionary.
        """
        self.logger.info("Step: Running CrystalC...")
        msfragger_dir: Path = tool_paths["msfragger-dir"]
        crystalc_jar: Path = tool_paths["crystalc"]
        batmass_io_jar: Path = tool_paths["batmass-io"]
        grppr_jar: Path = tool_paths["grppr"]
        for pep_xml_file in pep_xml_files:
            self.run_subprocess(
                [
                    "java",
                    f"-Dbatmass.io.libs.thermo.dir={msfragger_dir}/ext/thermo",
                    "-Dfile.encoding=UTF-8",
                    "-Xmx217G",
                    "-cp",
                    f"{crystalc_jar}:{batmass_io_jar}:{grppr_jar}",
                    "crystalc.Run",
                    f"{config_file_path}",
                    f"{pep_xml_file}",
                ]
            )

    def step_run_find_command(self, folder: Path, file_suffix: str) -> List[Path]:
        """Generic function for finding files with a specific suffix within the provided folder."""
        return [item for item in folder.iterdir() if item.is_file() and item.name.endswith(file_suffix)]

    def step_run_find_by_pattern(self, folder: Path, pattern: str) -> List[Path]:
        """Find files by pattern in the provided folder.
        Here is an example: glob.glob('/app/test_data/PXD018591/*[0-9].pepXML')

        Please note that the glob() function expects a string and not a Path object.

        :return: List of files found with the specific pattern.
        :rtype: Path
        """
        result_files = glob.glob(str(folder / pattern))
        return [Path(item) for item in result_files]

    def step_find_msfragger_output_files(self, raw_file_location_folder: Path):
        """Find MSFragger output files.

        :return: 2 lists of files (TSV and pepXML formatted).
        :rtype: List, List
        """
        msfragger_tsv_files = self.step_run_find_command(folder=raw_file_location_folder, file_suffix=".tsv")
        msfragger_pep_xml_files = self.step_run_find_by_pattern(
            folder=raw_file_location_folder, pattern="*[0-9].pepXML"
        )
        return msfragger_tsv_files, msfragger_pep_xml_files

    def step_run_peptideprophet(self, tool_path: Path, input_files: List[Path], fasta_input_file: str):
        """
        Command: philosopher peptideprophet --nonparam --expectscore --decoyprobs --masswidth 1000.0 --clevel -2 --decoy rev_ --database $database_name --combine

        :param tool_path: Path to the Philosopher binary file.
        :param input_files: List of CrystalC output files.
        :param fasta_input_file: Database input file, FASTA formatted.
        """
        self.logger.info("Step: Running PeptideProphet...")
        self.run_subprocess(
            [
                f"{tool_path}",
                "peptideprophet",
                "--nonparam",
                "--expectscore",
                "--decoyprobs",
                "--masswidth",
                "1000.0",
                "--clevel",
                "2",
                "--decoy",
                "rev_",
                "--database",
                f"{fasta_input_file}",
                "--combine",
            ]
            + [f"{item}" for item in input_files]
        )

    def step_rewrite_pepxml(self, interact_path: Path, fragpipe_dir: Path, tool_paths: dict):
        """
        Command: java -cp ${fragpipe_dir}lib/antlr4-runtime-4.7.2.jar:${fragpipe_dir}lib/* com.dmtavt.fragpipe.util.RewritePepxml $interact_path

        :param interact_path: Interact file path.
        :param fragpipe_dir: fragpipe installation folder.
        :param tool_paths: Tool paths dictionary for looking up individual binary paths.
        """
        self.logger.info("Step: Running RewritePepxml...")
        antlr4_jar = tool_paths["antlr4-runtime"]
        self.run_subprocess(
            [
                "java",
                "-cp",
                f"{antlr4_jar}:{fragpipe_dir}/lib/*",
                "com.dmtavt.fragpipe.util.RewritePepxml",
                f"{interact_path}",
            ]
        )

    def step_run_protein_prophet(self, tool_path: Path, interact_path: Path):
        """
        Command: philosopher proteinprophet --maxppmdiff 2000000 --output combined $interact_path

        :param tool_path: Path to the Philosopher binary file.
        :param interact_path: Interact file path.
        """
        self.logger.info("Step: Running ProteinProphet...")
        self.run_subprocess(
            [
                f"{tool_path}",
                "proteinprophet",
                "--maxppmdiff",
                "2000000",
                "--output",
                "combined",
                f"{interact_path}",
            ]
        )

    def step_run_db_annotate(self, tool_path: Path, fasta_input_file: str):
        """
        Command: philosopher database --annotate $database_name --prefix rev_

        :param tool_path: Path to the Philosopher binary file.
        :param fasta_input_file: Database input file, FASTA formatted.
        """
        self.logger.info("Step: Running DBannotate...")
        self.run_subprocess(
            [
                f"{tool_path}",
                "database",
                "--annotate",
                f"{fasta_input_file}",
                "--prefix",
                "rev_",
            ]
        )

    def step_run_filtering(self, tool_path: Path, output_folder: Path, combined_path: Path):
        """
        Command: philosopher filter --sequential --razor --prot 0.01 --mapmods --tag rev_ --pepxml $output_dir --protxml $combined_path

        :param tool_path: Path to the Philosopher binary file.
        :param output_folder: Path to the output folder.
        :param combined_path: Path to the combined file path (XML file).
        """
        self.logger.info("Step: Running PhilosopherFilter...")
        self.run_subprocess(
            [
                f"{tool_path}",
                "filter",
                "--sequential",
                "--razor",
                "--prot",
                "0.01",
                "--mapmods",
                "--tag",
                "rev_",
                "--pepxml",
                f"{output_folder}",
                "--protxml",
                f"{combined_path}",
            ]
        )

    def step_run_report(self, tool_path: Path):
        """
        Command: philosopher report --decoys
        Please note that PhilosopherReport does not require any file specification.

        :param tool_path: Path to the Philosopher binary file.
        """
        self.logger.info("Step: Generating report...")
        self.run_subprocess([f"{tool_path}", "report", "--decoys"])

    def read_system_paths(self, system_paths_raw: str, keyword: str = "fragpipe") -> Path:
        """Parse fragpipe install path from system PATHS and return root install folder as a string.

        :param system_paths_raw: System PATH to parse.
        :param keyword: Defines the binary name to find in the system PATH.
        :return: fragpipe installation path
        """
        separated_system_paths: list[str] = system_paths_raw.split(sep=":")
        fragpipe_install_paths: list[str] = [item for item in separated_system_paths if keyword in item]
        if len(fragpipe_install_paths) == 0:
            self.logger.error(
                f"Could not find any fragpipe installation in your system PATH. Please make sure you have "
                f"fragpipe installed correctly! {EXITING_MSG}"
            )
            sys.exit(1)
        install_path: str = fragpipe_install_paths[0]
        pos = install_path.find(keyword)
        install_path_root: str = install_path[0 : pos + len(keyword)]
        return Path(install_path_root)

    def determine_tool_paths(self, fragpipe_install_folder: Path) -> dict:
        """Determine all required tool paths, relative to the fragpipe install folder.

        :param fragpipe_install_folder: Fragpipe install folder.
        :return: A dictionary of tool names mapped to their absolute binary paths.
        """
        tools: dict = {}
        tools_folder: Path = fragpipe_install_folder / "tools"
        for item in tools_folder.iterdir():
            item_name: str = item.name.lower()
            if item.is_dir():
                if "msfragger" in item_name:
                    tools["msfragger-dir"] = item
                    tools["msfragger-jar"] = item / f"{item.name}.jar"
                elif "philosopher" in item_name:
                    tools["philosopher"] = item
                elif "javacpp-presets-platform" in item_name:
                    result = ""
                    for javacpp_item in item.iterdir():
                        if len(result) > 0:
                            result += f":{javacpp_item}"
                        else:
                            result += f"{javacpp_item}"
                    tools["javacpp"] = result
                else:
                    pass
            elif item.is_file():
                if "crystalc" in item_name:
                    tools["crystalc"] = item
                elif "batmass-io" in item_name:
                    tools["batmass-io"] = item
                elif "grppr" in item_name:
                    tools["grppr"] = item
                elif "ptmshepherd" in item_name:
                    tools["ptmshepherd"] = item
                elif "commons-math3" in item_name:
                    tools["commons-math3"] = item
                elif "ionquant" in item_name:
                    tools["ionquant"] = item
                elif "smile-core" in item_name:
                    tools["smile-core"] = item
                elif "smile-math" in item_name:
                    tools["smile-math"] = item
                else:
                    pass
        lib_folder: Path = fragpipe_install_folder / "lib"
        for item in lib_folder.iterdir():
            if item.is_file():
                if "antlr4-runtime" in item.name:
                    tools["antlr4-runtime"] = item
        return tools

    def tool_version_updated(self, tool_paths: dict) -> bool:
        """Check if tool versions have been updated."""
        is_version_updated: bool = False
        for tool_name, expected_ver in EXPECTED_TOOL_VERSIONS.items():
            tool_path = tool_paths.get(tool_name)
            if expected_ver not in f"{tool_path}":
                self.logger.warning(f"The version of the {tool_name} tool has been updated!")
                is_version_updated = True
        return is_version_updated

    def initial_checks(self, fasta_input_file: str, raw_file_location_folder: Path, tool_paths: dict):
        """Perform some initial checks of the provided input parameters. Exit the program if any of the
        essential checks fail.
        E.g. check the existence of the input database and the RAW file folder and
        the expected tool versions.

        :param fasta_input_file: Database input file, FASTA formatted.
        :param raw_file_location_folder: Folder containing the RAW files downloaded from PRIDE.
        :param tool_paths: Dictionary holding all fragpipe tool paths.
        """
        self.logger.info("Running initial checks...")
        if not Path(fasta_input_file).exists():
            self.logger.error(
                f"Provided input database file does not exist! Please provide correct path. {EXITING_MSG}"
            )
            sys.exit(1)
        elif not Path(fasta_input_file).is_file():
            self.logger.error(f"Provided input database file is NOT a file object! {EXITING_MSG}")
            sys.exit(1)
        elif not raw_file_location_folder.exists():
            self.logger.error(
                f"Provided RAW file location folder does not exist! Please provide correct path. {EXITING_MSG}"
            )
            sys.exit(1)
        elif not raw_file_location_folder.is_dir():
            self.logger.error(f"Provided RAW file location folder is NOT a directory object! {EXITING_MSG}")
            sys.exit(1)
        elif self.tool_version_updated(tool_paths):
            self.logger.warning(
                "Your fragpipe installation contains upgraded tool versions, which have NOT been tested by us!"
                "The program will still continue with the analysis, but without any warranty."
            )
        else:
            self.logger.info("All initial checks passed successfully!")

    def step_run_ptm_shepherd(self, config_file_path, tool_paths: dict):
        """
        Command: java -Dbatmass.io.libs.thermo.dir=${MSFRAGGER_DIR}ext/thermo -cp ${PTMSHEPHERD}:${BATMASS_IO}:${COMMONS_MATH} edu.umich.andykong.ptmshepherd.PTMShepherd ${configs_dir}shepherd.config

        :param config_file_path: Relative path to config file.
        :param tool_paths: Tool path dictionary.
        """
        self.logger.info("Step: Running PTMShepherd...")
        msfragger_dir: Path = tool_paths["msfragger-dir"]
        ptmshepherd_jar: Path = tool_paths["ptmshepherd"]
        batmass_io_jar: Path = tool_paths["batmass-io"]
        commons_math3_jar: Path = tool_paths["commons-math3"]
        self.run_subprocess(
            [
                "java",
                f"-Dbatmass.io.libs.thermo.dir={msfragger_dir}/ext/thermo",
                "-cp",
                f"{ptmshepherd_jar}:{batmass_io_jar}:{commons_math3_jar}",
                "edu.umich.andykong.ptmshepherd.PTMShepherd",
                f"{config_file_path}",
            ]
        )

    def step_run_ion_quant(
        self,
        raw_file_location_folder: Path,
        psm_file_path: Path,
        num_threads: int,
        pep_xml_files_files: List[str],
        tool_paths: dict,
    ):
        """
        Command: java -Xmx217G -Dlibs.bruker.dir=${MSFRAGGER_DIR}ext/bruker
        -Dlibs.thermo.dir=${MSFRAGGER_DIR}ext/thermo -cp ${IONQUANT}:${SMILE_CORE}:
        {SMILE_MATH}:${JAVACPP}:${BATMASS_IO} ionquant.IonQuant --threads $cores --ionmobility 0 --mbr 0
        --maxlfq 1 --requantify 1 --mztol 10 --imtol 0.05 --rttol 0.4 --mbrmincorr 0 --mbrrttol 1 --mbrimtol 0.05
        --mbrtoprun 100000 --ionfdr 0.01 --proteinfdr 1 --peptidefdr 1 --normalization 1 --minisotopes 2
        --minscans 3 --writeindex 0 --tp 3 --minfreq 0.5 --minions 2 --minexps 1 --locprob 0.75
        --psm $output_dir/psm.tsv --specdir $raw_folder ${pepXML_array[@]}

        :param raw_file_location_folder: Folder containing the RAW files downloaded from PRIDE.
        :param psm_file_path: PSM input file path.
        :param num_threads: Number of threads.
        :param pep_xml_files_files: List of PEP XML formatted input file paths.
        :param tool_paths: Dictionary holding all fragpipe tool paths.
        """
        self.logger.info("Step: Running IonQuant...")
        msfragger_dir: Path = tool_paths["msfragger-dir"]
        ionquant_jar: Path = tool_paths["ionquant"]
        smile_core_jar: Path = tool_paths["smile-core"]
        smile_math_jar: Path = tool_paths["smile-math"]
        javacpp: Path = tool_paths["javacpp"]
        batmass_io_jar: Path = tool_paths["batmass-io"]
        self.run_subprocess(
            [
                "java",
                "-Xmx217G",
                f"-Dlibs.bruker.dir={msfragger_dir}/ext/bruker",
                f"-Dlibs.thermo.dir={msfragger_dir}/ext/thermo",
                "-cp",
                f"{ionquant_jar}:{smile_core_jar}:{smile_math_jar}:{javacpp}:{batmass_io_jar}",
                "ionquant.IonQuant",
                "--threads",
                f"{num_threads}",
                "--ionmobility",
                "0",
                "--mbr",
                "0",
                "--maxlfq",
                "1",
                "--requantify",
                "1",
                "--mztol",
                "10",
                "--imtol",
                "0.05",
                "--rttol",
                "0.4",
                "--mbrmincorr",
                "0",
                "--mbrrttol",
                "1",
                "--mbrimtol",
                "0.05",
                "--mbrtoprun",
                "100000",
                "--ionfdr",
                "0.01",
                "--proteinfdr",
                "1",
                "--peptidefdr",
                "1",
                "--normalization",
                "1",
                "--minisotopes",
                "2",
                "--minscans",
                "3",
                "--writeindex",
                "0",
                "--tp",
                "3",
                "--minfreq",
                "0.5",
                "--minions",
                "2",
                "--minexps",
                "1",
                "--locprob",
                "0.75",
                "--psm",
                f"{psm_file_path}",
                "--specdir",
                f"{raw_file_location_folder}",
            ]
            + pep_xml_files_files
        )


if __name__ == "__main__":
    instance = OpenSearchRunner()
    instance.run()
