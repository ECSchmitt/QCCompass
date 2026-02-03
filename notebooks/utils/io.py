"""Data loading utilities for proteomics data formats.

Supports:
- DIA-NN parquet output
- MaxQuant txt files (proteinGroups, evidence, Phospho(STY)Sites, GlyGly(K)Sites)
- Generic CSV/TSV files
"""

import pandas as pd
import numpy as np
from pathlib import Path
from typing import Optional, Union, Tuple, List


def load_diann_parquet(
    filepath: Union[str, Path],
    intensity_column: str = "PG.MaxLFQ",
    protein_column: str = "Protein.Group",
    sample_column: str = "Run"
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load DIA-NN parquet output and pivot to matrix format.

    Parameters
    ----------
    filepath : str or Path
        Path to DIA-NN parquet file
    intensity_column : str
        Column containing intensity values (default: PG.MaxLFQ)
    protein_column : str
        Column containing protein identifiers (default: Protein.Group)
    sample_column : str
        Column containing sample/run identifiers (default: Run)

    Returns
    -------
    matrix : pd.DataFrame
        Intensity matrix (proteins × samples)
    metadata : pd.DataFrame
        Long-form data with additional columns
    """
    df = pd.read_parquet(filepath)

    # Pivot to matrix format
    matrix = df.pivot_table(
        index=protein_column,
        columns=sample_column,
        values=intensity_column,
        aggfunc='first'
    )

    return matrix, df


def load_maxquant_protein_groups(
    filepath: Union[str, Path],
    intensity_prefix: str = "LFQ intensity ",
    remove_contaminants: bool = True,
    remove_reverse: bool = True,
    remove_only_by_site: bool = True
) -> pd.DataFrame:
    """Load MaxQuant proteinGroups.txt file.

    Parameters
    ----------
    filepath : str or Path
        Path to proteinGroups.txt
    intensity_prefix : str
        Prefix for intensity columns (default: "LFQ intensity ")
    remove_contaminants : bool
        Remove potential contaminants (default: True)
    remove_reverse : bool
        Remove reverse sequences (default: True)
    remove_only_by_site : bool
        Remove proteins identified only by site (default: True)

    Returns
    -------
    pd.DataFrame
        Intensity matrix (proteins × samples)
    """
    df = pd.read_csv(filepath, sep='\t', low_memory=False)

    # Apply filters
    if remove_contaminants and 'Potential contaminant' in df.columns:
        df = df[df['Potential contaminant'] != '+']
    if remove_reverse and 'Reverse' in df.columns:
        df = df[df['Reverse'] != '+']
    if remove_only_by_site and 'Only identified by site' in df.columns:
        df = df[df['Only identified by site'] != '+']

    # Extract intensity columns
    intensity_cols = [c for c in df.columns if c.startswith(intensity_prefix)]

    if not intensity_cols:
        raise ValueError(f"No columns found with prefix '{intensity_prefix}'")

    # Create matrix
    matrix = df[['Protein IDs', 'Majority protein IDs', 'Gene names'] + intensity_cols].copy()
    matrix = matrix.set_index('Majority protein IDs')

    # Clean column names (remove prefix)
    matrix.columns = [c.replace(intensity_prefix, '') if c.startswith(intensity_prefix) else c
                      for c in matrix.columns]

    # Keep only intensity columns
    sample_cols = [c for c in matrix.columns if c not in ['Protein IDs', 'Gene names']]

    return matrix[sample_cols]


def load_maxquant_evidence(
    filepath: Union[str, Path],
    intensity_column: str = "Intensity"
) -> pd.DataFrame:
    """Load MaxQuant evidence.txt file.

    Parameters
    ----------
    filepath : str or Path
        Path to evidence.txt
    intensity_column : str
        Column to use for intensity values

    Returns
    -------
    pd.DataFrame
        Evidence data frame
    """
    df = pd.read_csv(filepath, sep='\t', low_memory=False)

    # Remove contaminants and reverse
    if 'Potential contaminant' in df.columns:
        df = df[df['Potential contaminant'] != '+']
    if 'Reverse' in df.columns:
        df = df[df['Reverse'] != '+']

    return df


def load_maxquant_phospho(
    filepath: Union[str, Path],
    intensity_prefix: str = "Intensity ",
    localization_column: str = "Localization prob"
) -> pd.DataFrame:
    """Load MaxQuant Phospho(STY)Sites.txt file.

    Parameters
    ----------
    filepath : str or Path
        Path to Phospho(STY)Sites.txt
    intensity_prefix : str
        Prefix for intensity columns
    localization_column : str
        Column containing localization probability

    Returns
    -------
    pd.DataFrame
        Phosphosite data with intensity matrix and metadata
    """
    df = pd.read_csv(filepath, sep='\t', low_memory=False)

    # Remove contaminants and reverse
    if 'Potential contaminant' in df.columns:
        df = df[df['Potential contaminant'] != '+']
    if 'Reverse' in df.columns:
        df = df[df['Reverse'] != '+']

    # Extract intensity columns
    intensity_cols = [c for c in df.columns if c.startswith(intensity_prefix)]

    # Keep key metadata columns
    metadata_cols = ['Proteins', 'Positions within proteins', 'Amino acid',
                     'Sequence window', localization_column, 'Score']
    metadata_cols = [c for c in metadata_cols if c in df.columns]

    result = df[metadata_cols + intensity_cols].copy()

    # Rename intensity columns
    result.columns = [c.replace(intensity_prefix, '') if c.startswith(intensity_prefix)
                      else c for c in result.columns]

    return result


def load_maxquant_glygy(
    filepath: Union[str, Path],
    intensity_prefix: str = "Intensity "
) -> pd.DataFrame:
    """Load MaxQuant GlyGly(K)Sites.txt file for ubiquitination data.

    Parameters
    ----------
    filepath : str or Path
        Path to GlyGly(K)Sites.txt
    intensity_prefix : str
        Prefix for intensity columns

    Returns
    -------
    pd.DataFrame
        GlyGly site data with intensity matrix and metadata
    """
    df = pd.read_csv(filepath, sep='\t', low_memory=False)

    # Remove contaminants and reverse
    if 'Potential contaminant' in df.columns:
        df = df[df['Potential contaminant'] != '+']
    if 'Reverse' in df.columns:
        df = df[df['Reverse'] != '+']

    # Extract intensity columns
    intensity_cols = [c for c in df.columns if c.startswith(intensity_prefix)]

    # Keep key metadata columns
    metadata_cols = ['Proteins', 'Positions within proteins', 'Amino acid',
                     'Sequence window', 'Score', 'Localization prob']
    metadata_cols = [c for c in metadata_cols if c in df.columns]

    result = df[metadata_cols + intensity_cols].copy()

    # Rename intensity columns
    result.columns = [c.replace(intensity_prefix, '') if c.startswith(intensity_prefix)
                      else c for c in result.columns]

    return result


def load_csv_matrix(
    filepath: Union[str, Path],
    index_col: Union[int, str] = 0,
    sep: str = ','
) -> pd.DataFrame:
    """Load a generic CSV/TSV intensity matrix.

    Parameters
    ----------
    filepath : str or Path
        Path to CSV/TSV file
    index_col : int or str
        Column to use as index (default: 0)
    sep : str
        Column separator (default: ',')

    Returns
    -------
    pd.DataFrame
        Intensity matrix
    """
    return pd.read_csv(filepath, index_col=index_col, sep=sep)


def load_sample_metadata(
    filepath: Union[str, Path],
    sample_id_col: str = "sample_id"
) -> pd.DataFrame:
    """Load sample metadata file.

    Parameters
    ----------
    filepath : str or Path
        Path to metadata CSV
    sample_id_col : str
        Column containing sample identifiers

    Returns
    -------
    pd.DataFrame
        Sample metadata indexed by sample_id
    """
    df = pd.read_csv(filepath)

    if sample_id_col not in df.columns:
        raise ValueError(f"Column '{sample_id_col}' not found in metadata file")

    return df.set_index(sample_id_col)


def validate_alignment(
    matrix: pd.DataFrame,
    metadata: pd.DataFrame,
    raise_error: bool = True
) -> Tuple[bool, List[str], List[str]]:
    """Validate that matrix columns align with metadata index.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    metadata : pd.DataFrame
        Sample metadata (samples × attributes)
    raise_error : bool
        Whether to raise an error on mismatch (default: True)

    Returns
    -------
    aligned : bool
        Whether matrix and metadata are aligned
    missing_in_metadata : list
        Samples in matrix but not in metadata
    missing_in_matrix : list
        Samples in metadata but not in matrix
    """
    matrix_samples = set(matrix.columns)
    metadata_samples = set(metadata.index)

    missing_in_metadata = list(matrix_samples - metadata_samples)
    missing_in_matrix = list(metadata_samples - matrix_samples)

    aligned = len(missing_in_metadata) == 0 and len(missing_in_matrix) == 0

    if raise_error and not aligned:
        msg = []
        if missing_in_metadata:
            msg.append(f"Samples in matrix but not metadata: {missing_in_metadata}")
        if missing_in_matrix:
            msg.append(f"Samples in metadata but not matrix: {missing_in_matrix}")
        raise ValueError("\n".join(msg))

    return aligned, missing_in_metadata, missing_in_matrix


def align_matrix_to_metadata(
    matrix: pd.DataFrame,
    metadata: pd.DataFrame
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Align matrix columns to metadata index, keeping only shared samples.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    metadata : pd.DataFrame
        Sample metadata (samples × attributes)

    Returns
    -------
    matrix_aligned : pd.DataFrame
        Matrix with only shared samples
    metadata_aligned : pd.DataFrame
        Metadata with only shared samples
    """
    shared_samples = list(set(matrix.columns) & set(metadata.index))
    shared_samples.sort()

    return matrix[shared_samples], metadata.loc[shared_samples]


def replace_zeros_with_nan(matrix: pd.DataFrame) -> pd.DataFrame:
    """Replace zero values with NaN (common for missing values in proteomics).

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix

    Returns
    -------
    pd.DataFrame
        Matrix with zeros replaced by NaN
    """
    return matrix.replace(0, np.nan)


def log2_transform(
    matrix: pd.DataFrame,
    pseudocount: float = 0
) -> pd.DataFrame:
    """Apply log2 transformation to intensity matrix.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (linear scale)
    pseudocount : float
        Value to add before log transform (default: 0)

    Returns
    -------
    pd.DataFrame
        Log2-transformed matrix
    """
    return np.log2(matrix + pseudocount)
