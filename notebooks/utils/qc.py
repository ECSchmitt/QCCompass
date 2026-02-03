"""Quality control metrics and flagging utilities."""

import pandas as pd
import numpy as np
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from typing import Dict, List, Tuple, Optional, Union


def calculate_missingness(
    matrix: pd.DataFrame,
    axis: int = 0
) -> pd.Series:
    """Calculate fraction of missing values.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix
    axis : int
        0 for per-sample (column), 1 for per-feature (row)

    Returns
    -------
    pd.Series
        Fraction of missing values
    """
    return matrix.isna().mean(axis=axis)


def calculate_intensity_stats(matrix: pd.DataFrame) -> pd.DataFrame:
    """Calculate intensity statistics per sample.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)

    Returns
    -------
    pd.DataFrame
        Statistics per sample (mean, median, std, min, max, n_detected)
    """
    stats_df = pd.DataFrame({
        'mean': matrix.mean(),
        'median': matrix.median(),
        'std': matrix.std(),
        'min': matrix.min(),
        'max': matrix.max(),
        'n_detected': matrix.notna().sum(),
        'n_total': len(matrix),
        'detection_rate': matrix.notna().mean()
    })
    return stats_df


def calculate_sample_correlations(
    matrix: pd.DataFrame,
    method: str = 'pearson'
) -> pd.DataFrame:
    """Calculate pairwise sample correlations.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    method : str
        Correlation method ('pearson', 'spearman', 'kendall')

    Returns
    -------
    pd.DataFrame
        Correlation matrix (samples × samples)
    """
    return matrix.corr(method=method)


def calculate_median_correlation(corr_matrix: pd.DataFrame) -> pd.Series:
    """Calculate median correlation for each sample (excluding self).

    Parameters
    ----------
    corr_matrix : pd.DataFrame
        Correlation matrix

    Returns
    -------
    pd.Series
        Median correlation per sample
    """
    # Set diagonal to NaN to exclude self-correlation
    corr_no_diag = corr_matrix.copy()
    np.fill_diagonal(corr_no_diag.values, np.nan)

    return corr_no_diag.median()


def run_pca(
    matrix: pd.DataFrame,
    n_components: int = 2,
    scale: bool = True
) -> Tuple[pd.DataFrame, np.ndarray, PCA]:
    """Run PCA on samples (columns).

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    n_components : int
        Number of components (default: 2)
    scale : bool
        Whether to scale features to unit variance (default: True)

    Returns
    -------
    pca_df : pd.DataFrame
        PCA scores for each sample
    explained_variance : np.ndarray
        Explained variance ratio per component
    pca_obj : PCA
        Fitted PCA object
    """
    # Transpose so samples are rows
    data = matrix.T.dropna(axis=1)  # Remove features with any NaN

    if scale:
        scaler = StandardScaler()
        data_scaled = scaler.fit_transform(data)
    else:
        data_scaled = data.values

    pca = PCA(n_components=n_components)
    scores = pca.fit_transform(data_scaled)

    pca_df = pd.DataFrame(
        scores,
        index=data.index,
        columns=[f'PC{i+1}' for i in range(n_components)]
    )

    return pca_df, pca.explained_variance_ratio_, pca


def calculate_pca_outlier_scores(
    pca_df: pd.DataFrame,
    method: str = 'zscore'
) -> pd.Series:
    """Calculate outlier scores based on PCA coordinates.

    Parameters
    ----------
    pca_df : pd.DataFrame
        PCA scores (samples × components)
    method : str
        'zscore' for Z-score distance, 'mahalanobis' for Mahalanobis distance

    Returns
    -------
    pd.Series
        Outlier scores per sample
    """
    if method == 'zscore':
        # Calculate Euclidean distance from centroid in z-score space
        z_scores = (pca_df - pca_df.mean()) / pca_df.std()
        distances = np.sqrt((z_scores ** 2).sum(axis=1))
        return distances

    elif method == 'mahalanobis':
        # Mahalanobis distance
        from scipy.spatial.distance import mahalanobis
        mean = pca_df.mean().values
        cov = pca_df.cov().values
        cov_inv = np.linalg.inv(cov)

        distances = pca_df.apply(
            lambda row: mahalanobis(row.values, mean, cov_inv),
            axis=1
        )
        return distances

    else:
        raise ValueError(f"Unknown method: {method}")


def flag_low_quality_samples(
    matrix: pd.DataFrame,
    max_missingness: float = 0.3,
    min_correlation: float = 0.8,
    max_pca_zscore: float = 3.0,
    correlation_method: str = 'pearson'
) -> pd.DataFrame:
    """Flag samples based on QC criteria.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    max_missingness : float
        Maximum allowed fraction of missing values (default: 0.3)
    min_correlation : float
        Minimum median correlation with other samples (default: 0.8)
    max_pca_zscore : float
        Maximum PCA outlier z-score (default: 3.0)
    correlation_method : str
        Method for correlation calculation

    Returns
    -------
    pd.DataFrame
        QC flags and metrics per sample
    """
    # Calculate metrics
    missingness = calculate_missingness(matrix, axis=0)

    corr_matrix = calculate_sample_correlations(matrix, method=correlation_method)
    median_corr = calculate_median_correlation(corr_matrix)

    pca_df, _, _ = run_pca(matrix, n_components=2)
    pca_outlier = calculate_pca_outlier_scores(pca_df)

    # Create flags
    flags = pd.DataFrame({
        'missingness': missingness,
        'flag_missingness': missingness > max_missingness,
        'median_correlation': median_corr,
        'flag_correlation': median_corr < min_correlation,
        'pca_outlier_score': pca_outlier,
        'flag_pca_outlier': pca_outlier > max_pca_zscore,
    })

    # Overall flag
    flags['flagged'] = (
        flags['flag_missingness'] |
        flags['flag_correlation'] |
        flags['flag_pca_outlier']
    )

    return flags


def flag_low_quality_features(
    matrix: pd.DataFrame,
    max_missingness: float = 0.5,
    min_samples_detected: Optional[int] = None
) -> pd.DataFrame:
    """Flag features (proteins/peptides) based on QC criteria.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    max_missingness : float
        Maximum allowed fraction of missing values (default: 0.5)
    min_samples_detected : int, optional
        Minimum number of samples where feature must be detected

    Returns
    -------
    pd.DataFrame
        QC flags and metrics per feature
    """
    missingness = calculate_missingness(matrix, axis=1)
    n_detected = matrix.notna().sum(axis=1)

    flags = pd.DataFrame({
        'missingness': missingness,
        'n_detected': n_detected,
        'flag_missingness': missingness > max_missingness,
    })

    if min_samples_detected is not None:
        flags['flag_detection'] = n_detected < min_samples_detected
        flags['flagged'] = flags['flag_missingness'] | flags['flag_detection']
    else:
        flags['flagged'] = flags['flag_missingness']

    return flags


def assess_batch_effect(
    matrix: pd.DataFrame,
    batch_labels: pd.Series
) -> Dict[str, float]:
    """Assess batch effects using ANOVA on PC1 and PC2.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    batch_labels : pd.Series
        Batch assignment for each sample (indexed by sample name)

    Returns
    -------
    dict
        p-values for batch effect on PC1 and PC2
    """
    pca_df, explained_var, _ = run_pca(matrix, n_components=2)

    # Align batch labels with PCA samples
    common = pca_df.index.intersection(batch_labels.index)
    pca_aligned = pca_df.loc[common]
    batch_aligned = batch_labels.loc[common]

    results = {}

    for pc in ['PC1', 'PC2']:
        groups = [pca_aligned.loc[batch_aligned == b, pc].values
                  for b in batch_aligned.unique()]
        _, p_value = stats.f_oneway(*groups)
        results[f'{pc}_batch_pvalue'] = p_value

    results['PC1_variance_explained'] = explained_var[0]
    results['PC2_variance_explained'] = explained_var[1]

    return results


def calculate_cv(matrix: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    """Calculate coefficient of variation within groups.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    groups : pd.Series
        Group assignment per sample

    Returns
    -------
    pd.DataFrame
        CV per feature per group
    """
    cv_results = {}

    for group in groups.unique():
        group_samples = groups[groups == group].index
        group_data = matrix[group_samples]
        cv = group_data.std(axis=1) / group_data.mean(axis=1)
        cv_results[group] = cv

    return pd.DataFrame(cv_results)


def summarize_qc(
    matrix: pd.DataFrame,
    sample_flags: pd.DataFrame,
    feature_flags: Optional[pd.DataFrame] = None
) -> Dict[str, Union[int, float]]:
    """Generate QC summary statistics.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix
    sample_flags : pd.DataFrame
        Sample QC flags from flag_low_quality_samples
    feature_flags : pd.DataFrame, optional
        Feature QC flags from flag_low_quality_features

    Returns
    -------
    dict
        Summary statistics
    """
    summary = {
        'n_samples': len(matrix.columns),
        'n_features': len(matrix),
        'overall_missingness': matrix.isna().mean().mean(),
        'n_samples_flagged': sample_flags['flagged'].sum(),
        'n_samples_flag_missingness': sample_flags['flag_missingness'].sum(),
        'n_samples_flag_correlation': sample_flags['flag_correlation'].sum(),
        'n_samples_flag_pca': sample_flags['flag_pca_outlier'].sum(),
        'median_correlation_overall': sample_flags['median_correlation'].median(),
    }

    if feature_flags is not None:
        summary['n_features_flagged'] = feature_flags['flagged'].sum()
        summary['n_features_flag_missingness'] = feature_flags['flag_missingness'].sum()

    return summary


def apply_qc_thresholds(
    matrix: pd.DataFrame,
    max_sample_missingness: float = 0.3,
    min_sample_correlation: float = 0.8,
    max_pca_zscore: float = 3.0,
    max_feature_missingness: float = 0.5
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Apply QC thresholds and return filtered data with flags.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    max_sample_missingness : float
        Maximum sample missingness threshold
    min_sample_correlation : float
        Minimum sample correlation threshold
    max_pca_zscore : float
        Maximum PCA outlier z-score threshold
    max_feature_missingness : float
        Maximum feature missingness threshold

    Returns
    -------
    filtered_matrix : pd.DataFrame
        Matrix after removing flagged samples/features
    sample_flags : pd.DataFrame
        Sample-level QC flags
    feature_flags : pd.DataFrame
        Feature-level QC flags
    """
    # Flag samples
    sample_flags = flag_low_quality_samples(
        matrix,
        max_missingness=max_sample_missingness,
        min_correlation=min_sample_correlation,
        max_pca_zscore=max_pca_zscore
    )

    # Flag features
    feature_flags = flag_low_quality_features(
        matrix,
        max_missingness=max_feature_missingness
    )

    # Filter
    good_samples = sample_flags[~sample_flags['flagged']].index
    good_features = feature_flags[~feature_flags['flagged']].index

    filtered_matrix = matrix.loc[good_features, good_samples]

    return filtered_matrix, sample_flags, feature_flags
