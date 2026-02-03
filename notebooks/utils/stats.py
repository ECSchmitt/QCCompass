"""Statistical and normalization utilities for proteomics data."""

import pandas as pd
import numpy as np
from scipy import stats
from typing import Optional, Tuple, Union


def median_normalization(matrix: pd.DataFrame) -> pd.DataFrame:
    """Apply median normalization (center each sample to global median).

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples), log-transformed

    Returns
    -------
    pd.DataFrame
        Median-normalized matrix
    """
    global_median = matrix.median().median()
    sample_medians = matrix.median()

    normalized = matrix - sample_medians + global_median

    return normalized


def quantile_normalization(matrix: pd.DataFrame) -> pd.DataFrame:
    """Apply quantile normalization.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples), log-transformed

    Returns
    -------
    pd.DataFrame
        Quantile-normalized matrix
    """
    # Rank each column
    ranked = matrix.rank(method='average')

    # Sort each column and take mean across sorted values
    sorted_means = np.sort(matrix.values, axis=0).mean(axis=1)

    # Map ranks to sorted means
    normalized = ranked.apply(
        lambda col: np.interp(col, np.arange(1, len(col) + 1), sorted_means)
    )

    return normalized


def vsn_like_normalization(
    matrix: pd.DataFrame,
    reference_sample: Optional[str] = None
) -> pd.DataFrame:
    """Apply VSN-like normalization using robust linear model.

    This is a simplified version that applies a linear correction
    based on robust regression to a reference sample.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples), log-transformed
    reference_sample : str, optional
        Reference sample to normalize against. If None, uses the
        sample with median total intensity.

    Returns
    -------
    pd.DataFrame
        Normalized matrix
    """
    if reference_sample is None:
        # Use sample closest to median total intensity
        total_intensity = matrix.sum()
        median_intensity = total_intensity.median()
        reference_sample = (total_intensity - median_intensity).abs().idxmin()

    reference = matrix[reference_sample]
    normalized = matrix.copy()

    for col in matrix.columns:
        if col == reference_sample:
            continue

        # Get complete pairs
        mask = matrix[col].notna() & reference.notna()
        x = reference[mask]
        y = matrix.loc[mask, col]

        # Robust linear fit (using median-based approach)
        slope = (y - y.median()).median() / (x - x.median()).median() \
            if (x - x.median()).median() != 0 else 1
        intercept = y.median() - slope * x.median()

        # Apply correction
        normalized[col] = (matrix[col] - intercept) / slope

    return normalized


def normalize_ptm_to_proteome(
    ptm_matrix: pd.DataFrame,
    proteome_matrix: pd.DataFrame,
    mapping: pd.Series,
    method: str = 'ratio'
) -> pd.DataFrame:
    """Normalize PTM site intensities to protein abundance.

    This corrects for changes in protein abundance that would otherwise
    appear as changes in PTM levels.

    Parameters
    ----------
    ptm_matrix : pd.DataFrame
        PTM site intensity matrix (sites × samples)
    proteome_matrix : pd.DataFrame
        Protein intensity matrix (proteins × samples)
    mapping : pd.Series
        Mapping from PTM site IDs (index) to protein IDs (values)
    method : str
        'ratio' - divide site by protein intensity
        'subtract' - subtract protein intensity (for log-transformed data)

    Returns
    -------
    pd.DataFrame
        Normalized PTM matrix

    Examples
    --------
    >>> # mapping: Series where index is site ID, value is protein ID
    >>> mapping = pd.Series({'SITEA_S123': 'PROTEIN_A', 'SITEB_T456': 'PROTEIN_B'})
    >>> normalized = normalize_ptm_to_proteome(phospho_matrix, proteome_matrix, mapping)
    """
    # Ensure common samples
    common_samples = list(set(ptm_matrix.columns) & set(proteome_matrix.columns))
    ptm = ptm_matrix[common_samples]
    proteome = proteome_matrix[common_samples]

    # Create result matrix
    normalized = ptm.copy()

    for site in ptm.index:
        if site not in mapping.index:
            continue

        protein = mapping[site]

        if protein not in proteome.index:
            continue

        protein_values = proteome.loc[protein]

        if method == 'ratio':
            normalized.loc[site] = ptm.loc[site] / protein_values
        elif method == 'subtract':
            normalized.loc[site] = ptm.loc[site] - protein_values
        else:
            raise ValueError(f"Unknown method: {method}")

    return normalized


def create_site_to_protein_mapping(
    site_ids: pd.Index,
    protein_column: str = 'Proteins',
    delimiter: str = ';'
) -> pd.Series:
    """Create mapping from site IDs to protein IDs.

    Parameters
    ----------
    site_ids : pd.Index
        Site identifiers (often contain protein information)
    protein_column : str
        If sites have protein info embedded, extract it
    delimiter : str
        Delimiter for multiple proteins

    Returns
    -------
    pd.Series
        Mapping from site to first/primary protein
    """
    # Try to extract protein from site ID
    # Common pattern: "PROTEIN_S123" or "PROTEIN;PROTEIN2_S123"

    def extract_protein(site_id):
        if pd.isna(site_id):
            return None
        site_str = str(site_id)
        # Take first protein if multiple
        if delimiter in site_str:
            return site_str.split(delimiter)[0].rsplit('_', 1)[0]
        elif '_' in site_str:
            return site_str.rsplit('_', 1)[0]
        return site_str

    return pd.Series({site: extract_protein(site) for site in site_ids})


def impute_missing(
    matrix: pd.DataFrame,
    method: str = 'min',
    shift: float = 1.8,
    width: float = 0.3
) -> pd.DataFrame:
    """Impute missing values.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix with missing values
    method : str
        'min' - impute with minimum value per sample
        'global_min' - impute with global minimum
        'normal' - impute from downshifted normal distribution
        'knn' - k-nearest neighbors (requires sklearn)
    shift : float
        For 'normal' method, shift factor (in standard deviations)
    width : float
        For 'normal' method, width of imputation distribution

    Returns
    -------
    pd.DataFrame
        Imputed matrix
    """
    imputed = matrix.copy()

    if method == 'min':
        for col in imputed.columns:
            min_val = imputed[col].min()
            imputed[col] = imputed[col].fillna(min_val)

    elif method == 'global_min':
        global_min = imputed.min().min()
        imputed = imputed.fillna(global_min)

    elif method == 'normal':
        for col in imputed.columns:
            col_data = imputed[col]
            col_mean = col_data.mean()
            col_std = col_data.std()

            # Downshifted distribution
            impute_mean = col_mean - shift * col_std
            impute_std = col_std * width

            n_missing = col_data.isna().sum()
            if n_missing > 0:
                impute_values = np.random.normal(impute_mean, impute_std, n_missing)
                imputed.loc[col_data.isna(), col] = impute_values

    elif method == 'knn':
        from sklearn.impute import KNNImputer
        imputer = KNNImputer(n_neighbors=5)
        imputed_values = imputer.fit_transform(imputed.T).T
        imputed = pd.DataFrame(imputed_values, index=imputed.index, columns=imputed.columns)

    else:
        raise ValueError(f"Unknown imputation method: {method}")

    return imputed


def calculate_fold_change(
    matrix: pd.DataFrame,
    group1_samples: list,
    group2_samples: list,
    log_transformed: bool = True
) -> pd.Series:
    """Calculate fold change between two groups.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    group1_samples : list
        Sample names for group 1 (numerator)
    group2_samples : list
        Sample names for group 2 (denominator)
    log_transformed : bool
        Whether data is log-transformed (affects calculation)

    Returns
    -------
    pd.Series
        Log2 fold change per feature
    """
    group1_mean = matrix[group1_samples].mean(axis=1)
    group2_mean = matrix[group2_samples].mean(axis=1)

    if log_transformed:
        # Already log scale, so subtract
        log2fc = group1_mean - group2_mean
    else:
        # Linear scale, divide then log
        log2fc = np.log2(group1_mean / group2_mean)

    return log2fc


def calculate_pvalue(
    matrix: pd.DataFrame,
    group1_samples: list,
    group2_samples: list,
    test: str = 'ttest'
) -> pd.Series:
    """Calculate p-values for differential abundance.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    group1_samples : list
        Sample names for group 1
    group2_samples : list
        Sample names for group 2
    test : str
        Statistical test ('ttest', 'welch', 'mannwhitney')

    Returns
    -------
    pd.Series
        P-values per feature
    """
    pvalues = []

    for feature in matrix.index:
        g1 = matrix.loc[feature, group1_samples].dropna()
        g2 = matrix.loc[feature, group2_samples].dropna()

        if len(g1) < 2 or len(g2) < 2:
            pvalues.append(np.nan)
            continue

        if test == 'ttest':
            _, p = stats.ttest_ind(g1, g2)
        elif test == 'welch':
            _, p = stats.ttest_ind(g1, g2, equal_var=False)
        elif test == 'mannwhitney':
            _, p = stats.mannwhitneyu(g1, g2, alternative='two-sided')
        else:
            raise ValueError(f"Unknown test: {test}")

        pvalues.append(p)

    return pd.Series(pvalues, index=matrix.index)


def adjust_pvalues(pvalues: pd.Series, method: str = 'fdr_bh') -> pd.Series:
    """Adjust p-values for multiple testing.

    Parameters
    ----------
    pvalues : pd.Series
        Raw p-values
    method : str
        Correction method ('fdr_bh', 'bonferroni', 'holm')

    Returns
    -------
    pd.Series
        Adjusted p-values
    """
    from scipy.stats import false_discovery_control

    valid_mask = pvalues.notna()
    valid_pvals = pvalues[valid_mask]

    if method == 'fdr_bh':
        # Benjamini-Hochberg
        adjusted = np.zeros(len(valid_pvals))
        n = len(valid_pvals)
        sorted_idx = np.argsort(valid_pvals)
        sorted_pvals = valid_pvals.iloc[sorted_idx].values

        for i, idx in enumerate(sorted_idx):
            adjusted[idx] = sorted_pvals[i] * n / (i + 1)

        # Ensure monotonicity
        adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
        adjusted = np.minimum(adjusted, 1.0)

        result = pd.Series(adjusted, index=valid_pvals.index)

    elif method == 'bonferroni':
        result = valid_pvals * len(valid_pvals)
        result = result.clip(upper=1.0)

    elif method == 'holm':
        n = len(valid_pvals)
        sorted_idx = np.argsort(valid_pvals)
        adjusted = np.zeros(n)

        for rank, idx in enumerate(sorted_idx):
            adjusted[idx] = valid_pvals.iloc[idx] * (n - rank)

        adjusted = np.maximum.accumulate(adjusted[sorted_idx])[np.argsort(sorted_idx)]
        adjusted = np.minimum(adjusted, 1.0)
        result = pd.Series(adjusted, index=valid_pvals.index)

    else:
        raise ValueError(f"Unknown method: {method}")

    # Put NaN back
    full_result = pd.Series(np.nan, index=pvalues.index)
    full_result.loc[result.index] = result

    return full_result
