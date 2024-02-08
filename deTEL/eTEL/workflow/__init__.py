"""workflow module"""
CODON_COUNTS_TABLE_COLUMN_NAMES_DICT = {
    'Codon': str,
    'Base_count': int,
    'Error_count': int,
    'Detection_rate': float
}

CODON_COUNTS_TABLE_COLUMN_NAMES_LIST = [item for item in CODON_COUNTS_TABLE_COLUMN_NAMES_DICT]

SUBSTITUTION_ERROR_FILE_NAME_SUFFIX = "substitution_errors.csv"
