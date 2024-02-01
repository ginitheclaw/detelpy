import sys
from pathlib import Path

import matplotlib
from pandas import DataFrame

from . import CODON_COUNTS_TABLE_COLUMN_NAMES_LIST

matplotlib.use('Agg')

import matplotlib.pyplot as plt

import pandas as pd
import numpy as np
import os
import re
import argparse

FDR = 0.01


def plot_codon_counts(codon_counts: DataFrame, output_file_path: Path):
    """Plots codon counts"""
    fig, ax1 = plt.subplots(1, 1, figsize=(10, 6))
    ax1.bar(codon_counts.index, codon_counts[CODON_COUNTS_TABLE_COLUMN_NAMES_LIST[1]])
    ax1.set_ylabel('Codon count', fontweight='bold')
    ax1.set_xlabel('Codons', fontweight='bold')
    ax1.set_xticklabels(codon_counts.index, rotation=90)
    ax2 = ax1.twinx()
    ax2.plot(
        codon_counts.index,
        codon_counts[CODON_COUNTS_TABLE_COLUMN_NAMES_LIST[2]] / codon_counts[CODON_COUNTS_TABLE_COLUMN_NAMES_LIST[1]],
        color='k',
        linestyle='dashed'
    )
    ax2.plot(
        codon_counts.index,
        codon_counts[CODON_COUNTS_TABLE_COLUMN_NAMES_LIST[2]] / codon_counts[CODON_COUNTS_TABLE_COLUMN_NAMES_LIST[1]],
        color='k',
        marker='o'
    )
    ax2.set_ylabel('Error rate', fontweight='bold')
    plt.tight_layout()
    plt.savefig(f"{output_file_path}", format='png')


def plot_peptide_hist(peptide_counts: DataFrame, output_file_path: Path):
    fig, ax1 = plt.subplots(1, 1, figsize=(7, 5))
    ax1.hist((peptide_counts['Total'] - peptide_counts['Erroneous']), bins=100, histtype="stepfilled", alpha=0.8)
    ax1.set_xlabel('Error free peptides per protein', fontweight='bold')
    ax1.set_ylabel('Frequency', fontweight='bold')
    plt.tight_layout()
    plt.savefig(f"{output_file_path}", format='png')


def plot_hyperscore_distribution(psm_data: DataFrame, output_file_path: Path):
    psm_data.sort_values('hyperscore', ascending=False, inplace=True)
    psm_data = psm_data.assign(is_decoy=psm_data['protein'].map(lambda x: re.search(r'rev_', x) is not None))
    ratio = np.array([i / float(j) for i, j in zip(psm_data['is_decoy'].cumsum(), range(1, len(psm_data.index) + 1))])

    if np.min(ratio) < FDR:
        cut_off = np.max(np.where(ratio < FDR))
        hyperscore_th = np.array(psm_data['hyperscore'])[cut_off]

    psm_real = psm_data.query('is_decoy == False')
    psm_decoy = psm_data.query('is_decoy == True')

    fig, ax1 = plt.subplots(1, 1, figsize=(7, 5))
    x = ax1.hist(psm_real['hyperscore'], bins=100, histtype="stepfilled", alpha=0.8, density=False, label='Identified')
    ax1.hist(psm_decoy['hyperscore'], bins=x[1], histtype="stepfilled", alpha=0.8, density=False, label='Decoys')
    ax1.set_xlabel('Hyperscore', fontweight='bold')
    ax1.set_ylabel('Density', fontweight='bold')
    if np.min(ratio) < FDR:
        ax1.axvline(hyperscore_th, color='k', linestyle='dashed')
    ax1.legend(frameon=False)
    plt.tight_layout()
    plt.savefig(f"{output_file_path}", format='png')


def parse_args(args):
    """Parse and retrieve input arguments."""
    parser = argparse.ArgumentParser()
    parser.add_argument("-f", dest="rawfile_folder", required=True,
                        help="rawfile folder name", metavar="FILE")
    parser.add_argument("-b", dest="base_folder", required=True,
                        help="base folder name", metavar="FILE")
    parser.add_argument("-s", dest="search_res_dir", required=True,
                        help="search result dir", metavar="FILE")
    parser.add_argument("-o", dest="output_folder", required=True,
                        help="Output folder", metavar="FILE")

    return parser.parse_args(args), parser

def main(args):
    args, parser = parse_args(args)
    print("\n\n\n")
    print("--------------------------------------------------------------------")
    print(f"base_folder: {args.base_folder}")
    print(f"rawfile_folder: {args.rawfile_folder}")
    print(f"search_res_dir_folder: {args.search_res_dir}")
    print(f"Output folder: {args.output_folder}")

    #### FILENAMES AND STUFF
    # 'yeast_results_ionquant/PXD014119'

    infolder = os.path.join(args.output_folder, args.rawfile_folder)
    cf = '_'.join([infolder, 'codon_counts.csv'])
    pf = '_'.join([infolder, 'peptide_counts.csv'])

    tsv_folder = os.path.join(args.base_folder, args.rawfile_folder, args.search_res_dir)
    out_folder = os.path.join(args.output_folder, 'report', args.rawfile_folder)

    image_out_folder = os.path.join(args.output_folder, 'report/images', args.rawfile_folder)

    os.makedirs(image_out_folder, exist_ok=True)

    print(f"infolder: {infolder}")
    print(f"cf: {cf}")
    print(f"pf: {pf}")
    print(f"tsv_folder: {tsv_folder}")

    print("--------------------------------------------------------------------")

    # after detection of substitution
    codon_counts = pd.read_csv(cf, sep=',', header=0, index_col=0)
    plot_codon_counts(codon_counts, image_out_folder)

    peptide_counts = pd.read_csv(pf, sep=',', header=0, index_col=0)
    plot_peptide_hist(peptide_counts, image_out_folder)

    tsv_files = [os.path.join(tsv_folder, f) for f in os.listdir(tsv_folder) if
                 os.path.isfile(os.path.join(tsv_folder, f)) and ('.tsv' in f) and ('Gelbande' in f)]
    psm_data = pd.DataFrame()
    for tsvf in tsv_files:
        tmp_base = pd.read_csv(tsvf, sep='\t', header=0, usecols=['protein', 'retention_time', 'hyperscore'])
        psm_data = pd.concat([psm_data, tmp_base])
    plot_hyperscore_distribution(psm_data, image_out_folder)


if __name__ == "__main__":
    main(sys.argv[1:])
