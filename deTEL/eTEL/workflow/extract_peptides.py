import logging
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use('Agg')

import pandas as pd
import argparse

import ms_deisotope


def extract_peptides(logger, raw_file_folder_path: Path, etel_output_folder: Path, prefix: str) -> list:
    logger.info("Extracting peptides...")
    tic = time.perf_counter()
    logger.debug(f"RAW file folder: {raw_file_folder_path}")
    logger.debug(f"eTEL output folder: {etel_output_folder}")
    logger.debug(f"prefix: {prefix}")

    peptides = []
    substitution_error_file: Path = etel_output_folder / f"{prefix}_substitution_errors.csv"
    psm = pd.read_csv(substitution_error_file)

    raw_file_paths: list[Path] = [item for item in raw_file_folder_path.iterdir() if item.is_file() and ".raw" in item.name]
    raw_file_paths_d: dict = {raw_file_path.name: raw_file_path for raw_file_path in raw_file_paths}
    grouped_by_raw_file = psm.groupby("Rawfile")
    for name, group in grouped_by_raw_file:
        raw_file_name: str = f"{name}.raw"
        raw_file_path: str = raw_file_paths_d.get(raw_file_name)
        logger.info(f"Reading RAW file {raw_file_path}...")
        reader = ms_deisotope.MSFileLoader(f"{raw_file_path}")
        logger.info(f"Finished raw file reading.")

        for index, row in group.iterrows():
            spectrum: str = row.Spectrum
            scan_num: str = spectrum.split('.')[1]
            pep = {
                'rawfile_name': f'{name}',
                'scan_number': int(scan_num),
                'precursor_mass': row.Calculated_Peptide_Mass,
                'precursor_charge': row.Charge,
                'retention_time': row.Retention,
                'origin': row.origin,
                'destination': row.destination,
                'peptide': row.Modified_Peptide,
                'mod_loc': int(row.Localization_in_Protein) - int(row.Protein_Start)
            }
            scan = reader.get_scan_by_id(scan_num)
            scan.pick_peaks()
            peak_list = []
            for peak in scan.peak_set.peaks:
                peak_list.append([peak.mz, peak.intensity])
            pep['peak_list'] = peak_list
            peptides.append(pep)
    toc = time.perf_counter()
    logger.info(f"Finished peptides extraction in {toc - tic:0.4f} seconds.")
    return peptides

def parse_args(args):
    """Parse and retrieve input arguments."""
    parser = argparse.ArgumentParser()
    parser.add_argument("-b", dest="base_folder", required=True,
                        help="base folder name", metavar="FILE")
    parser.add_argument("-f", dest="rawfile_folder", required=True,
                        help="rawfile folder name", metavar="FILE")
    parser.add_argument("-o", dest="output_folder", required=True,
                        help="Output folder", metavar="FILE")

    return parser.parse_args(args), parser


def init_logger(log_level):
    logger = logging.getLogger("detelpy.eTEL")
    file_handler = logging.StreamHandler()
    formatter = logging.Formatter("%(asctime)s:%(name)s:%(levelname)s: %(message)s")
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    logger.setLevel(log_level)
    return logger


def main(args):
    logger = init_logger(logging.INFO)
    args, parser = parse_args(args)
    extract_peptides(
        logger,
        args.base_folder,
        args.rawfile_folder,
        args.output_folder
    )

if __name__ == "__main__":
    main(sys.argv[1:])
