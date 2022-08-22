import numpy as np
import xml.etree.ElementTree as ET
import collections as clt
import pandas as pd

from pathlib import Path
from Bio import SeqIO

import argparse
import time
import sys
import os
import re

import toolbox as tb


def is_valid_file(p, arg):
    if not os.path.exists(arg):
        p.error("The file %s does not exist!" % arg)
    else:
        return arg


def prep_folder(arg):
    if not os.path.exists(arg):
        os.mkdir(arg)

    return arg


def readPEPXML(filename):
    tree = ET.parse(filename)
    root = tree.getroot()[0]

    data = pd.DataFrame(None, index=range(1, len(root)), columns=['SCAN_NUM', "REJECTED"])
    for i, spectrum_query in enumerate(root):
        child = spectrum_query[0]
        if re.search(r'search_result', child.tag) is not None:
            search_hit = child[0]
            data.at[i, 'SCAN_NUM'] = int(spectrum_query.get("start_scan"))
            data.at[i, 'REJECTED'] = bool(int(search_hit.get("is_rejected")))
    data = data.dropna()
    # remove any peptides rejected by Crystal-C
    data = data[data['REJECTED'].map(lambda x: not x)]
    data.set_index("SCAN_NUM", inplace=True)
    return data


def get_base_peptides(filename, cds, dm_mass_tol=0.01):
    psm = pd.read_csv(filename, sep='\t', index_col=0, low_memory=False)
    psm.query("`Delta Mass` < {:f} and `Delta Mass` > {:f}".format(dm_mass_tol, -dm_mass_tol), inplace=True)
    psm.query('`Is Unique`', inplace=True)
    psm = psm[['Peptide', 'Peptide Length', 'Retention', 'Calibrated Observed Mass', 'Delta Mass', 'Expectation',
               'Hyperscore', 'PeptideProphet Probability', 'Is Unique', 'Protein', 'Intensity']].copy()
    psm['is_decoy'] = psm['Protein'].map(lambda x: re.search(r'rev_', x) is not None)
    psm['is_contaminant'] = psm['Protein'].map(lambda x: x not in cds.keys())
    psm['Raw_file'] = [label.split('.')[0] for label in psm.index]
    peptide_startpos_dict = clt.defaultdict(str)

    def pep_start_pos(row):
        position = -1
        prot = row.Protein
        peptide = row.Peptide
        if peptide + prot in peptide_startpos_dict.keys():
            position = peptide_startpos_dict[peptide + prot]
        else:
            if prot in cds.keys():
                sequence = cds[prot]
                position = str(sequence.translate().seq).find(peptide)
                peptide_startpos_dict[peptide + prot] = position
        return position

    psm['peptideStartPos'] = psm.apply(pep_start_pos, axis=1)
    psm.columns = ['peptide', 'peptideLength', 'retention', 'calibratedObservedMass', 'massdiff', 'expectscore',
                   'hyperscore', 'peptideProphetProbability', 'is_unique', 'protein', 'intensity', 'is_decoy',
                   'is_contaminant', 'Raw_file', 'peptideStartPos']

    return psm


def read_and_filter_tsv(data, filename, dm_mass_tol=0.01, quant_file=None, only_unique=False):
    spectral_name = filename.split('/')[-1].split('.')[0]
    #psm_subset = psm[psm.index.map(lambda x: spectral_name in x)]
    #psm_subset_peptide = np.array(psm_subset.peptide)

    # read tsv file with the information we need
    data2 = pd.read_csv(filename, sep='\t', index_col=0)
    # convert retention time from minutes to seconds like it is used everywhere else
    if quant_file is not None:
        quant_data = pd.read_csv(quant_file, sep=',', index_col=0)
        quant_data = quant_data[['retention_time', 'intensity']]
        quant_data.columns = ['retention_time_seconds', 'intensity']
        data2 = data2.join(quant_data, how='inner')

    # Join crystal-c filtered data with msfragger open search output as we need information from tsv that is no longer
    # in the filtered pepXML file from  crystal-c.
    # Merge to only retain peptides that have not been rejected
    complete_data = data.join(data2, how="inner")
    # Remove peptides that we can not safely identify as substitutions
    complete_data = complete_data.query('alternative_proteins != alternative_proteins')
    complete_data = complete_data.assign(Raw_file=spectral_name)
    complete_data = complete_data.assign(is_decoy=complete_data['protein'].map(
        lambda x: re.search(r'rev_', x) is not None))
    complete_data = complete_data.assign(is_contaminant=complete_data['protein'].map(
        lambda x: x not in cds_dict.keys() and re.search(r'rev_', x) is None))
    complete_data['peptideStartPos'] = complete_data.apply(find_peptide_start_in_protein, axis=1)
    complete_data['peptideLength'] = complete_data['peptide'].map(len)

    # Get base peptides and filter them for contaminants and decoys
    base_peptides = complete_data.query("massdiff < {:f} and massdiff > {:f}".format(dm_mass_tol, -dm_mass_tol)).copy()
    n_base_peps = len(base_peptides.index)
    # apply FDR to make sure we keep only base peptides with enough quality
    base_peptides.sort_values('hyperscore', ascending=True, inplace=True)
    ratio = np.array([i / float(j) for i, j in zip(base_peptides['is_decoy'].cumsum(), range(1,  n_base_peps + 1))])

    # return empty df if no base peptide pass fdr
    if np.min(ratio) > fdr:
        return pd.DataFrame(), pd.DataFrame()

    cut_off = np.max(np.where(ratio < fdr))
    base_peptides = base_peptides.iloc[:cut_off + 1]
    psm_subset_peptide = np.array(base_peptides.peptide)

    # Get modified peptides and process them
    modified_peptides = complete_data.query("massdiff > {:f} or massdiff < {:f}".format(dm_mass_tol, -dm_mass_tol))
    modified_peptides = modified_peptides[modified_peptides["best_locs"].map(lambda x: not(x != x))]
    modified_peptides['is_prot_nterm'] = modified_peptides['peptide_prev_aa'].map(lambda x: x == '-')
    modified_peptides['is_prot_cterm'] = modified_peptides['peptide_next_aa'].map(lambda x: x == '-')
    modified_peptides['mod_loc'] = modified_peptides["best_locs"].map(
        lambda x: [i for i, c in enumerate(str(x)) if c.islower()])
    modified_peptides['mod_AA'] = modified_peptides["best_locs"].map(
        lambda x: [c.upper() for c in str(x) if c.islower()])
    modified_peptides['BP_Exists'] = modified_peptides['peptide'].map(lambda x: x in psm_subset_peptide)

    modified_peptides.query('BP_Exists', inplace=True)
    if only_unique:
        modified_peptides = modified_peptides[modified_peptides["mod_loc"].map(lambda x: len(x) == 1)]
        if modified_peptides.shape[0] > 0:
            modified_peptides = modified_peptides.assign(mod_loc=modified_peptides["mod_loc"].map(lambda x: x[0]))
            modified_peptides = modified_peptides.assign(mod_AA=modified_peptides['mod_AA'].map(lambda x: x[0]))
            modified_peptides = modified_peptides.assign(is_peptide_nterm=modified_peptides['mod_loc'].map(
                lambda x: x == 0))
            modified_peptides = modified_peptides.assign(is_peptide_cterm=modified_peptides.apply(
                lambda row: row['mod_loc'] == (len(row['peptide'])-1), axis=1))

    return base_peptides, modified_peptides


def find_peptide_start_in_protein(row):
    position = -1
    if not row.is_contaminant and not row.is_decoy:
        prot = row.protein
#        if prot in cds_dict.keys():
        sequence = cds_dict[prot]
        position = str(sequence.translate().seq).find(row.peptide)
        #position = re.search(row.peptide, str(sequence.translate().seq)).start()
    return int(position)


def count_observed_codons(dp, cds_dict):
    codon_counts = clt.Counter()
    proteinID = np.array(dp.protein, dtype=str)
    isDecoy = np.array(dp.is_decoy, dtype=bool)
    peptideStartPos = np.array(dp.peptideStartPos, dtype=int)
    peptideLength = np.array(dp.peptideLength, dtype=int)
    peptideEndPos = peptideStartPos+peptideLength
    for i in range(0, len(proteinID)):
        if ~isDecoy[i]:
            if proteinID[i] in cds_dict.keys():
                sequence = cds_dict[proteinID[i]]
                codon_seq = codonify(sequence.seq)

                codon_peptide = codon_seq[peptideStartPos[i]:peptideEndPos[i]]
                codon_counts.update(clt.Counter(codon_peptide))

    return codon_counts


def count_peptides_per_protein(dp, cds_dict):
    protein_counts = dp.groupby('protein').count()
    psm_protein_counts = pd.DataFrame()
    psm_protein_counts['protein'] = list(protein_counts.index)
    psm_protein_counts['peptide'] = list(protein_counts['peptide'])
    psm_protein_counts['in_genome'] = psm_protein_counts['protein'].map(lambda x: x in cds_dict.keys())
    psm_protein_counts = psm_protein_counts[psm_protein_counts['in_genome']]
    psm_protein_counts.index = list(psm_protein_counts['protein'])
    return psm_protein_counts


def mark_danger_mods(dp, dm, mass_tol=0.005, nterm_prob=0.05, cterm_prob=0.05):
    aas = list('ACDEFGHIKLMNPQRSTVWY')

    dp['danger'] = False
    for mod in dm.iterrows():
        mod = mod[1]
        position = mod['position']
        site = mod['site']
        delta_m = mod['delta_m']

        mass_filter = (delta_m - (2 * mass_tol) < dp.massdiff) & (dp.massdiff < delta_m + (2 * mass_tol))

        site_filter = True
        if site in aas:
            site_filter = dp.mod_AA.str.contains(site)

        term_filter = True
        if position == 'Protein N-term':
            term_filter = (dp.is_peptide_nterm > nterm_prob) & dp.is_prot_nterm
        elif position == 'Protein C-term':
            term_filter = (dp.is_peptide_cterm > cterm_prob) & dp.is_prot_cterm
        elif position == 'Any N-term':
            term_filter = dp.is_peptide_nterm > nterm_prob
        elif position == 'Any C-term':
            term_filter = dp.is_peptide_cterm > cterm_prob

        dp.loc[site_filter & term_filter & mass_filter, 'danger'] = True

    return dp


def codonify(seq):
    """
    input: a nucleotide sequence (not necessarily a string)
    output: a list of codons
    """
    seq = str(seq).upper()
    l = len(seq)
    return [seq[i:i + 3] for i in range(0, l, 3)]


def get_codons():
    bases = 'TCAG'
    return [a + b + c for a in bases for b in bases for c in bases]


def mark_substitutions(peptide_df, mass_diff_dict, tolerance):
    peptide_df['substitution'] = False
    for i in sorted(mass_diff_dict.keys()):
        delta_m = mass_diff_dict[i]
        original_aa = i[0]
        peptide_df.loc[(peptide_df.massdiff > delta_m - tolerance) & (peptide_df.massdiff < delta_m + tolerance) &
                       (peptide_df['mod_AA'] == original_aa) & ~peptide_df['danger'], 'substitution'] = i
    return peptide_df


def fetch_substituted_codon(row, cds_dict):
    pep_start = row.peptideStartPos
    mod_loc = row.mod_loc
    prot = row.protein

    codon = 'NaN'
    if (not row.is_decoy) & (prot in cds_dict.keys()):
        sequence = cds_dict[prot]
        codon_seq = codonify(sequence.seq)
        codon = codon_seq[pep_start + mod_loc]
    return codon


def process_substitutions(peptide_df, cds_dict, mask, fdr):
    subs = peptide_df[(peptide_df['substitution'] != False) | (peptide_df['srt'] != False)].copy()
    subs = subs[pd.notnull(subs['protein'])]
    subs['codon'] = subs.apply(lambda row: fetch_substituted_codon(row, cds_dict), axis=1)
    subs['destination'] = subs['substitution'].map(lambda x: x[-1] if x else False)
    subs['origin'] = subs['substitution'].map(lambda x: x[0] if x else False)
    subs['mispairing'] = subs.apply(lambda row: tb.is_mispairing(row['codon'], row['destination'], mask), axis=1)
    subs['position_in_protein'] = subs.apply(lambda row: row.peptideStartPos + row.mod_loc, axis=1)

    subs['modified_peptide'] = subs.apply(lambda row: row.peptide[:row.mod_loc] + row.destination +
                                                      row.peptide[row.mod_loc+1:], axis=1)
    subs['found_elsewhere'] = subs['modified_peptide'].map(lambda x: peptide_in_proteome(x, cds_dict))
    subs = subs[~subs['found_elsewhere']]

    subs.sort_values('hyperscore', ascending=True, inplace=True)
    ratio = np.array([i / float(j) for i, j in zip(subs['is_decoy'].cumsum(), range(1, len(subs) + 1))])
    print(f"\tMinimum cutoff: {np.min(ratio)}")
    cut_off = np.max(np.where(ratio < fdr))
    subs = subs.iloc[:cut_off + 1]

    subs = subs[~subs.is_decoy]
    subs = subs[~subs.is_contaminant]
    subs.drop(['REJECTED', 'modification_info', 'score_without_delta_mass', 'best_score_with_delta_mass',
               'second_best_score_with_delta_mass', 'delta_score', 'alternative_proteins', 'mod_AA',
               'BP_Exists', 'danger', 'is_peptide_nterm', 'is_peptide_cterm', 'is_prot_nterm', 'is_prot_cterm',
               'nextscore', 'expectscore', 'num_tol_term', 'hit_rank'], axis=1, inplace=True)
    return subs


def peptide_in_proteome(peptide, proteome):
    return any([id for id, seq in proteome.items() if peptide in str(seq.seq)])


def get_base_intensities(data, psm):
    nrows = data.shape[0]
    base_intensity = [0] * nrows
    base_retention = [0] * nrows
    for i in range(nrows):
        psm_subset = psm.query(f'peptide == "{data.peptide.iloc[i]}" and '
                               f'Raw_file == "{data.Raw_file.iloc[i]}"')

        base_intensity[i] = np.median(psm_subset.intensity)
        base_retention[i] = np.median(psm_subset.retention_time)

    data['base_peptide_intensity'] = base_intensity
    data['base_peptide_retention'] = base_retention

    return data


def intensity_error_rate(row):
    error_rate = np.nan
    if abs(row['base_peptide_retention'] - row['retention_time']) <= rt_diff:
        if row['base_peptide_intensity'] > 0:
            error_rate = row['intensity'] / row['base_peptide_intensity']
    return error_rate


def fill_in_error_rates(subs, psm):
    nsubs = subs.shape[0]
    if nsubs > 0:
        error_rate = [0.0] * nsubs
        for i in range(nsubs):
            psm_subset = psm.query(f'peptideStartPos <= {subs.position_in_protein.iloc[i]} and '
                                   f'peptideStartPos + peptideLength > {subs.position_in_protein.iloc[i]} and '
                                   f'Raw_file == "{subs.Raw_file.iloc[i]}" and '
                                   f'protein == "{subs.protein.iloc[i]}"')
            # the correct peptide automatically contains the correct codon
            n_observed_correct_peptide = psm_subset.shape[0]
            subs_subset = subs.query(f'peptideStartPos <= {subs.position_in_protein.iloc[i]} and '
                                     f'peptideStartPos + peptideLength > {subs.position_in_protein.iloc[i]} and '
                                     f'Raw_file == "{subs.Raw_file.iloc[i]}" and '
                                     f'protein == "{subs.protein.iloc[i]}"')
            n_total_observed_codon = n_observed_correct_peptide + subs_subset.shape[0]
            erroneous_codon = subs.query(f'protein == "{subs.protein.iloc[i]}" and '
                                         f'position_in_protein == {subs.position_in_protein.iloc[i]} and '
                                         f'Raw_file == "{subs.Raw_file.iloc[i]}"').shape[0]
            error_rate[i] = erroneous_codon / n_total_observed_codon

        subs['count_error_rate'] = error_rate
        if 'retention_time_seconds' in subs.columns:
            subs['intensity_error_rate'] = subs.apply(intensity_error_rate, axis=1)
    else:
        print('No substitutions found!!!!')

    return subs


def check_amino_acid_class_and_retention_time(subs, reten_time_diff=120):
    amino_acid_classes = {'A': ['A', 'G', 'V', 'P'], 'G': ['A', 'G', 'V', 'P'], 'V': ['A', 'G', 'V', 'P'],
                          'P': ['A', 'G', 'V', 'P'],
                          'C': ['C', 'T'], 'T': ['C', 'T'],
                          'S': ['S', 'N', 'D', 'P'], 'N': ['S', 'N', 'D', 'P'], 'D': ['S', 'N', 'D', 'P'],
                          'P': ['S', 'N', 'D', 'P'],
                          'E': ['E', 'Q', 'R'], 'Q': ['E', 'Q', 'R'], 'R': ['E', 'Q', 'R'],
                          'H': ['H', 'K', 'Y'], 'K': ['H', 'K', 'Y'], 'Y': ['H', 'K', 'Y'],
                          'F': ['F', 'M', 'L', 'I'], 'M': ['F', 'M', 'L', 'I'], 'L': ['F', 'M', 'L', 'I'],
                          'I': ['F', 'M', 'L', 'I']}

    same_aa_class = subs.apply(lambda row: row.destination in amino_acid_classes[row.origin], axis=1)
    retention_time_within_range = abs(subs['base_peptide_retention'] - subs['retention_time']) < reten_time_diff
    subs['intensities_comparable'] = same_aa_class & retention_time_within_range
    return subs


print("Setup")
tic_total = time.perf_counter()

parser = argparse.ArgumentParser()
parser.add_argument("-f", dest="fasta", required=True,
                    help="search database as codon fasta file", metavar="FILE",
                    type=lambda x: is_valid_file(parser, x))
parser.add_argument("-pep", dest="pepXML", required=True,
                    help="folder with CrystalC pepXML files", metavar="FILE")
parser.add_argument("-tsv", dest="tsv", required=True,
                    help="folder with MSFragger tsv files", metavar="FILE")
parser.add_argument("-o", dest="output_folder", required=True,
                    help="Output folder", metavar="FILE",
                    type=lambda x: prep_folder(x))
parser.add_argument("-quant", dest="quant", required=False,
                    help="folder with IonQuant csv files", metavar="FILE")
parser.add_argument("-p", dest="prefix", required=False,
                    help="prefix for experiment naming", default='substitutions')
parser.add_argument("-tol", dest="tol", required=False,
                    help="m/z tolerance, used to filter DP–BP couples that resemble substitutions "
                         "and exclude pairs that resemble known PTM", default=0.005)
parser.add_argument("-np", dest="n_term_prob_cutoff", required=False,
                    help="control the filtering of n-term modifications", default=0.05)
parser.add_argument("-cp", dest="c_term_prob_cutoff", required=False,
                    help="control the filtering of c-term modifications", default=0.05)
parser.add_argument("-pp", dest="positional_probability_cutoff", required=False,
                    help="defines the minimal threshold localisation probability (unused)", default=0.95)
parser.add_argument("-fdr", dest="fdr", required=False,
                    help="FDR for the final target-decoy FDR procedure", default=0.01)
parser.add_argument("-rt", dest="rt", required=False,
                    help="Allowed difference in retention time (minutes) between 'base' peptide and modified peptide",
                    default=2)
parser.add_argument("-TEST", dest="test", required=False,
                    help="For testing only: use only <X> files", default=-1)
args = parser.parse_args()

ntest_files = int(args.test)
TESTING = ntest_files > -1

print("\n\n\n")
print("--------------------------------------------------------------------")
print(f"fasta database file: {args.fasta}")
print(f"pepXML folder: {args.pepXML}")
print(f"tsv folder: {args.tsv}")
if args.quant is not None:
    print(f"quant folder: {args.quant}")
print(f"Output folder: {args.output_folder}")
print(f"Output file prefix: {args.prefix}")
print(f"M/Z tolerance: {args.tol}")
print(f"N-terminal modification cutoff: {args.n_term_prob_cutoff}")
print(f"C-terminal modification cutoff: {args.c_term_prob_cutoff}")
#print(f"Position probability cutoff: {args.positional_probability_cutoff}")
print(f"False discovery rate: {args.fdr}")
print(f"Allowed retention time (seconds) difference: {args.rt}")
print("--------------------------------------------------------------------")
# to be set via command line arguments
delta_mass_tolerance = args.tol #0.005
n_term_prob_cutoff = args.n_term_prob_cutoff #0.05
c_term_prob_cutoff = args.c_term_prob_cutoff #0.05
fdr = args.fdr #0.01
rt_diff = args.rt
cds_file = args.fasta #'fasta/s228c_orf_coding_p3p.fasta'
pepxml_folder = args.pepXML #'input/PXD025934_fragpipe/pepXML'
tsv_folder = args.tsv #'input/PXD025934_fragpipe/tsv'
output_folder = args.output_folder #'output/PXD025934_fragpipe/'
output_prefix = args.prefix

quant_folder = None
if args.quant is not None:
    quant_folder = args.quant

ms_diff_dict = tb.get_mass_substitution_dict()
codons = tb.get_codons()
amino_acids = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'  # corresponds to codons
codon_table = dict(zip(codons, amino_acids))
inverted_codon_table = tb.invert_codon_table(codon_table)
inverted_codon_table['L'] = inverted_codon_table['L'] + inverted_codon_table['I']

pepXML_files = [os.path.join(pepxml_folder, f) for f in os.listdir(pepxml_folder) if
                os.path.isfile(os.path.join(pepxml_folder, f)) and ('.pepXML' in f)]
tsv_files = [os.path.join(tsv_folder, f) for f in os.listdir(tsv_folder) if
             os.path.isfile(os.path.join(tsv_folder, f)) and ('.tsv' in f)]
if quant_folder is not None:
    quant_files = [os.path.join(quant_folder, f) for f in os.listdir(quant_folder) if
                   os.path.isfile(os.path.join(quant_folder, f)) and ('.csv' in f)]
    quants = [os.path.basename(quant).split('.')[0] for quant in quant_files]

peps = [os.path.basename(pep).split('_c.')[0] for pep in pepXML_files]
tsvs = [os.path.basename(tsv).split('.')[0] for tsv in tsv_files]

# make sure every tsv file has a corresponding pepXML; Also ensures files are in the same order
basenames = sorted(list(set(peps).intersection(set(tsvs))))
pepXML_files = [os.path.join(pepxml_folder, f + '_c.pepXML') for f in basenames]
tsv_files = [os.path.join(tsv_folder, f + '.tsv') for f in basenames]
if quant_folder is not None:
    quant_files = [os.path.join(quant_folder, f + '_quant.csv') for f in basenames]

if TESTING:
    pepXML_files = pepXML_files[0:ntest_files]
    tsv_files = tsv_files[0:ntest_files]
    if quant_folder is not None:
        quant_files = quant_files[0:ntest_files]


print("Reading sequences")
tic = time.perf_counter()
cds_dict = SeqIO.to_dict(SeqIO.parse(cds_file, 'fasta'))
toc = time.perf_counter()
print(f"\tfinished in {toc - tic:0.4f} seconds")
print(f"\t# of sequences in database: {len(cds_dict)}")

print('Reading open search files and counting codons')
tic = time.perf_counter()
filtered_data = pd.DataFrame()
psm = pd.DataFrame()
if quant_folder is None:
    for pepf, tsvf in zip(pepXML_files, tsv_files):
        print(f"\treading {tsvf.split('/')[-1].split('.')[0]}")
        data = readPEPXML(pepf)
        tmp_base, tmp_mod = read_and_filter_tsv(data, tsvf, delta_mass_tolerance, only_unique=True)
        filtered_data = pd.concat([filtered_data, tmp_mod])
        psm = pd.concat([psm, tmp_base])
else:
    for pepf, tsvf, quantf in zip(pepXML_files, tsv_files, quant_files):
        print(f"\treading {tsvf.split('/')[-1].split('.')[0]}")
        data = readPEPXML(pepf)
        tmp_base, tmp_mod = read_and_filter_tsv(data, tsvf, delta_mass_tolerance, quant_file=quantf, only_unique=True)
        filtered_data = pd.concat([filtered_data, tmp_mod])
        psm = pd.concat([psm, tmp_base])

if len(psm.index) == 0:
    print("No base peptides have passed FDR control, ending run here")
    sys.exit()

print(f"\tCounting base peptides per protein")
psm_pc = count_peptides_per_protein(psm, cds_dict)
print(f"\tCounting base peptide codons")
psm_cc = count_observed_codons(psm, cds_dict)
filtered_data = get_base_intensities(filtered_data, psm)
print(f"\t# of base peptides: {len(psm.index)}")
print(f"\t# of candidate peptides: {len(filtered_data.index)}")
toc = time.perf_counter()
print(f"\tfinished in {toc - tic:0.4f} seconds")

print("Detect substitutions")
print("\tMark dangerous PTMs")
tic = time.perf_counter()
p = Path(__file__).with_name('danger_mods.csv')
danger_mods = pd.read_csv(p)
filtered_data = mark_danger_mods(filtered_data, danger_mods, mass_tol=delta_mass_tolerance,
                                 nterm_prob=n_term_prob_cutoff, cterm_prob=c_term_prob_cutoff)

print("\tMark substitutions")
filtered_data = mark_substitutions(filtered_data, ms_diff_dict, delta_mass_tolerance)
print("\tdetecting stop codon readthrough")
# TODO Add srt check based on starting position and peptide length
filtered_data['srt'] = False

print(f"\tFinalizing substitution processing, and applying FDR")
mispairing_mask = tb.define_mispairing_mask(codons, amino_acids, inverted_codon_table)
subs_df = process_substitutions(filtered_data, cds_dict, mispairing_mask, fdr)
print(f"\tCalculating error rates from codon count and LFQ intensities")
subs_df = fill_in_error_rates(subs_df, psm)
if (quant_folder is not None) and (subs_df.shape[0] > 0):
    subs_df = check_amino_acid_class_and_retention_time(subs_df, reten_time_diff=rt_diff)

print(f"\tCalculating protein error rates from peptide counts")
open_search_pc = count_peptides_per_protein(subs_df, cds_dict)
pc = pd.merge(open_search_pc, psm_pc, how='outer', on='protein')
pc.fillna(0, inplace=True)
pc['peptide_total'] = pc['peptide_x'] + pc['peptide_y']
pc = pc.astype({'in_genome_x': bool, 'in_genome_y': bool})
pc.query("in_genome_x or in_genome_y", inplace=True)
pc.drop(['in_genome_x', 'in_genome_y'], axis=1, inplace=True)
pc['protein_error_detection_rate'] = pc['peptide_x'] / pc['peptide_total']
pc.columns = ['protein', 'error_peptide', 'errorfree_peptide', 'total_peptide', 'protein_error_detection_rate']
pc = pc.astype({'protein': str, 'error_peptide': int, 'errorfree_peptide': int, 'total_peptide': int,
                'protein_error_detection_rate': float})

open_search_cc = count_observed_codons(subs_df, cds_dict)
cc = pd.DataFrame.from_dict(open_search_cc + psm_cc, orient='index').reset_index()
cc.columns = ['Codon', 'total_count']
tmp = pd.DataFrame.from_dict(clt.Counter(subs_df.codon), orient='index').reset_index()
tmp.columns = ['Codon', 'error_count']
cc = pd.merge(cc, tmp, on='Codon', how='outer')
cc.fillna(0, inplace=True)
cc['detection_rate'] = cc.error_count/cc.total_count
toc = time.perf_counter()
print(f"\tfinished in {toc - tic:0.4f} seconds")

subs_df.to_csv(os.path.join(output_folder, output_prefix + '_substitution_errors.csv'))
cc.to_csv(os.path.join(output_folder, output_prefix + '_codon_counts.csv'))
pc.to_csv(os.path.join(output_folder, output_prefix + '_peptide_counts.csv'))

toc_total = time.perf_counter()
print(f"Analysis finished in {toc_total - tic_total:0.4f} seconds")
