"""Visualization utilities for proteomics QC."""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from typing import Optional, List, Tuple, Union


def plot_intensity_distributions(
    matrix: pd.DataFrame,
    log_scale: bool = True,
    figsize: Tuple[int, int] = (12, 6),
    color_by: Optional[pd.Series] = None,
    title: str = "Intensity Distributions",
    ax: Optional[plt.Axes] = None
) -> plt.Figure:
    """Plot intensity distributions per sample.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    log_scale : bool
        Whether data is already log-transformed (affects axis label)
    figsize : tuple
        Figure size
    color_by : pd.Series, optional
        Categorical variable to color samples by
    title : str
        Plot title
    ax : plt.Axes, optional
        Axes to plot on

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    # Melt data for seaborn
    melted = matrix.melt(var_name='Sample', value_name='Intensity')

    if color_by is not None:
        melted['Group'] = melted['Sample'].map(color_by)
        sns.boxplot(data=melted, x='Sample', y='Intensity', hue='Group', ax=ax)
    else:
        sns.boxplot(data=melted, x='Sample', y='Intensity', ax=ax)

    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha='right')
    ax.set_ylabel('Log2 Intensity' if log_scale else 'Intensity')
    ax.set_title(title)

    plt.tight_layout()
    return fig


def plot_missingness_bars(
    matrix: pd.DataFrame,
    figsize: Tuple[int, int] = (12, 5),
    threshold: Optional[float] = None,
    color_by: Optional[pd.Series] = None,
    title: str = "Sample Missingness",
    ax: Optional[plt.Axes] = None
) -> plt.Figure:
    """Plot missingness per sample as bar chart.

    Parameters
    ----------
    matrix : pd.DataFrame
        Intensity matrix (features × samples)
    figsize : tuple
        Figure size
    threshold : float, optional
        Draw horizontal line at threshold
    color_by : pd.Series, optional
        Categorical variable to color bars by
    title : str
        Plot title
    ax : plt.Axes, optional
        Axes to plot on

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    missingness = matrix.isna().mean()

    if color_by is not None:
        colors = [plt.cm.tab10(i % 10) for i in
                  pd.Categorical(color_by.reindex(missingness.index)).codes]
    else:
        colors = 'steelblue'

    bars = ax.bar(range(len(missingness)), missingness.values, color=colors)
    ax.set_xticks(range(len(missingness)))
    ax.set_xticklabels(missingness.index, rotation=45, ha='right')
    ax.set_ylabel('Fraction Missing')
    ax.set_xlabel('Sample')
    ax.set_title(title)

    if threshold is not None:
        ax.axhline(y=threshold, color='red', linestyle='--',
                   label=f'Threshold ({threshold})')
        ax.legend()

    plt.tight_layout()
    return fig


def plot_correlation_heatmap(
    corr_matrix: pd.DataFrame,
    figsize: Tuple[int, int] = (10, 8),
    cmap: str = 'RdYlBu_r',
    vmin: float = 0.5,
    vmax: float = 1.0,
    title: str = "Sample Correlations",
    ax: Optional[plt.Axes] = None
) -> plt.Figure:
    """Plot correlation heatmap.

    Parameters
    ----------
    corr_matrix : pd.DataFrame
        Correlation matrix
    figsize : tuple
        Figure size
    cmap : str
        Colormap name
    vmin, vmax : float
        Color scale limits
    title : str
        Plot title
    ax : plt.Axes, optional
        Axes to plot on

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    sns.heatmap(corr_matrix, cmap=cmap, vmin=vmin, vmax=vmax,
                annot=len(corr_matrix) <= 15, fmt='.2f',
                square=True, ax=ax)
    ax.set_title(title)

    plt.tight_layout()
    return fig


def plot_pca_scatter(
    pca_df: pd.DataFrame,
    explained_variance: np.ndarray,
    color_by: Optional[pd.Series] = None,
    highlight_samples: Optional[List[str]] = None,
    figsize: Tuple[int, int] = (8, 6),
    title: str = "PCA",
    ax: Optional[plt.Axes] = None
) -> plt.Figure:
    """Plot PCA scatter plot.

    Parameters
    ----------
    pca_df : pd.DataFrame
        PCA scores (samples × components)
    explained_variance : np.ndarray
        Explained variance ratio per component
    color_by : pd.Series, optional
        Categorical variable to color points by
    highlight_samples : list, optional
        Sample names to highlight with larger markers
    figsize : tuple
        Figure size
    title : str
        Plot title
    ax : plt.Axes, optional
        Axes to plot on

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    if color_by is not None:
        color_aligned = color_by.reindex(pca_df.index)
        scatter = ax.scatter(pca_df['PC1'], pca_df['PC2'],
                             c=pd.Categorical(color_aligned).codes,
                             cmap='tab10', s=80, alpha=0.7)

        # Add legend
        categories = color_aligned.unique()
        handles = [plt.scatter([], [], c=plt.cm.tab10(i), label=cat, s=80)
                   for i, cat in enumerate(categories)]
        ax.legend(handles=handles, title=color_by.name if hasattr(color_by, 'name') else 'Group')
    else:
        ax.scatter(pca_df['PC1'], pca_df['PC2'], s=80, alpha=0.7)

    if highlight_samples:
        highlighted = pca_df.loc[pca_df.index.isin(highlight_samples)]
        ax.scatter(highlighted['PC1'], highlighted['PC2'],
                   s=200, facecolors='none', edgecolors='red', linewidths=2)

    # Add sample labels
    for sample in pca_df.index:
        ax.annotate(sample, (pca_df.loc[sample, 'PC1'], pca_df.loc[sample, 'PC2']),
                    fontsize=8, alpha=0.7)

    ax.set_xlabel(f"PC1 ({explained_variance[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({explained_variance[1]*100:.1f}%)")
    ax.set_title(title)

    plt.tight_layout()
    return fig


def plot_volcano(
    log2fc: pd.Series,
    pvalues: pd.Series,
    fc_threshold: float = 1.0,
    pvalue_threshold: float = 0.05,
    figsize: Tuple[int, int] = (8, 6),
    highlight: Optional[List[str]] = None,
    title: str = "Volcano Plot",
    ax: Optional[plt.Axes] = None
) -> plt.Figure:
    """Plot volcano plot.

    Parameters
    ----------
    log2fc : pd.Series
        Log2 fold changes
    pvalues : pd.Series
        P-values (not -log10 transformed)
    fc_threshold : float
        Fold change threshold for significance
    pvalue_threshold : float
        P-value threshold for significance
    figsize : tuple
        Figure size
    highlight : list, optional
        Feature names to highlight
    title : str
        Plot title
    ax : plt.Axes, optional
        Axes to plot on

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize)
    else:
        fig = ax.figure

    neg_log_p = -np.log10(pvalues)

    # Determine significance
    significant = (abs(log2fc) > fc_threshold) & (pvalues < pvalue_threshold)

    # Plot non-significant
    ax.scatter(log2fc[~significant], neg_log_p[~significant],
               c='gray', alpha=0.5, s=20)

    # Plot significant
    ax.scatter(log2fc[significant], neg_log_p[significant],
               c='red', alpha=0.7, s=30)

    # Highlight specific features
    if highlight:
        highlight_mask = log2fc.index.isin(highlight)
        ax.scatter(log2fc[highlight_mask], neg_log_p[highlight_mask],
                   s=100, facecolors='none', edgecolors='blue', linewidths=2)

    # Add threshold lines
    ax.axhline(y=-np.log10(pvalue_threshold), color='gray', linestyle='--', alpha=0.5)
    ax.axvline(x=fc_threshold, color='gray', linestyle='--', alpha=0.5)
    ax.axvline(x=-fc_threshold, color='gray', linestyle='--', alpha=0.5)

    ax.set_xlabel('Log2 Fold Change')
    ax.set_ylabel('-Log10 P-value')
    ax.set_title(title)

    plt.tight_layout()
    return fig


def plot_qc_summary(
    sample_flags: pd.DataFrame,
    figsize: Tuple[int, int] = (14, 5)
) -> plt.Figure:
    """Plot QC summary with multiple metrics.

    Parameters
    ----------
    sample_flags : pd.DataFrame
        Sample QC flags from qc.flag_low_quality_samples
    figsize : tuple
        Figure size

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    fig, axes = plt.subplots(1, 3, figsize=figsize)

    # Missingness
    colors = ['red' if f else 'steelblue' for f in sample_flags['flag_missingness']]
    axes[0].bar(range(len(sample_flags)), sample_flags['missingness'], color=colors)
    axes[0].set_xticks(range(len(sample_flags)))
    axes[0].set_xticklabels(sample_flags.index, rotation=45, ha='right')
    axes[0].set_ylabel('Fraction Missing')
    axes[0].set_title('Sample Missingness')

    # Median correlation
    colors = ['red' if f else 'steelblue' for f in sample_flags['flag_correlation']]
    axes[1].bar(range(len(sample_flags)), sample_flags['median_correlation'], color=colors)
    axes[1].set_xticks(range(len(sample_flags)))
    axes[1].set_xticklabels(sample_flags.index, rotation=45, ha='right')
    axes[1].set_ylabel('Median Correlation')
    axes[1].set_title('Sample Correlations')

    # PCA outlier score
    colors = ['red' if f else 'steelblue' for f in sample_flags['flag_pca_outlier']]
    axes[2].bar(range(len(sample_flags)), sample_flags['pca_outlier_score'], color=colors)
    axes[2].set_xticks(range(len(sample_flags)))
    axes[2].set_xticklabels(sample_flags.index, rotation=45, ha='right')
    axes[2].set_ylabel('PCA Outlier Score')
    axes[2].set_title('PCA Outliers')

    plt.tight_layout()
    return fig


def plot_normalization_comparison(
    original: pd.DataFrame,
    normalized: pd.DataFrame,
    method_name: str = "Normalized",
    figsize: Tuple[int, int] = (14, 5)
) -> plt.Figure:
    """Compare distributions before and after normalization.

    Parameters
    ----------
    original : pd.DataFrame
        Original intensity matrix
    normalized : pd.DataFrame
        Normalized intensity matrix
    method_name : str
        Name of normalization method
    figsize : tuple
        Figure size

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    fig, axes = plt.subplots(1, 2, figsize=figsize)

    # Original
    original.melt(var_name='Sample', value_name='Intensity').pipe(
        lambda df: sns.boxplot(data=df, x='Sample', y='Intensity', ax=axes[0])
    )
    axes[0].set_xticklabels(axes[0].get_xticklabels(), rotation=45, ha='right')
    axes[0].set_title('Before Normalization')
    axes[0].set_ylabel('Log2 Intensity')

    # Normalized
    normalized.melt(var_name='Sample', value_name='Intensity').pipe(
        lambda df: sns.boxplot(data=df, x='Sample', y='Intensity', ax=axes[1])
    )
    axes[1].set_xticklabels(axes[1].get_xticklabels(), rotation=45, ha='right')
    axes[1].set_title(f'After {method_name}')
    axes[1].set_ylabel('Log2 Intensity')

    plt.tight_layout()
    return fig


def plot_localization_distribution(
    localization_probs: pd.Series,
    thresholds: List[float] = [0.75, 0.9],
    figsize: Tuple[int, int] = (8, 5),
    title: str = "Localization Probability Distribution"
) -> plt.Figure:
    """Plot distribution of localization probabilities with thresholds.

    Parameters
    ----------
    localization_probs : pd.Series
        Localization probabilities
    thresholds : list
        Threshold values to show
    figsize : tuple
        Figure size
    title : str
        Plot title

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    fig, ax = plt.subplots(figsize=figsize)

    ax.hist(localization_probs.dropna(), bins=50, edgecolor='black', alpha=0.7)

    colors = ['orange', 'red', 'darkred']
    for i, thresh in enumerate(thresholds):
        ax.axvline(x=thresh, color=colors[i % len(colors)], linestyle='--',
                   label=f'Threshold = {thresh}')
        n_pass = (localization_probs >= thresh).sum()
        pct_pass = n_pass / len(localization_probs) * 100
        ax.text(thresh + 0.01, ax.get_ylim()[1] * 0.9,
                f'{pct_pass:.1f}%\npass', fontsize=9)

    ax.set_xlabel('Localization Probability')
    ax.set_ylabel('Count')
    ax.set_title(title)
    ax.legend()

    plt.tight_layout()
    return fig


def plot_enrichment_efficiency(
    enriched_counts: pd.Series,
    total_counts: pd.Series,
    figsize: Tuple[int, int] = (10, 5),
    title: str = "Enrichment Efficiency"
) -> plt.Figure:
    """Plot enrichment efficiency across samples.

    Parameters
    ----------
    enriched_counts : pd.Series
        Number of enriched/modified features per sample
    total_counts : pd.Series
        Total number of features per sample
    figsize : tuple
        Figure size
    title : str
        Plot title

    Returns
    -------
    plt.Figure
        Matplotlib figure
    """
    fig, axes = plt.subplots(1, 2, figsize=figsize)

    # Absolute counts
    x = range(len(enriched_counts))
    axes[0].bar(x, total_counts, label='Total', alpha=0.7)
    axes[0].bar(x, enriched_counts, label='Enriched', alpha=0.7)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(enriched_counts.index, rotation=45, ha='right')
    axes[0].set_ylabel('Count')
    axes[0].set_title('Feature Counts')
    axes[0].legend()

    # Efficiency
    efficiency = enriched_counts / total_counts * 100
    axes[1].bar(x, efficiency)
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(enriched_counts.index, rotation=45, ha='right')
    axes[1].set_ylabel('Enrichment Efficiency (%)')
    axes[1].set_title('Enrichment Efficiency')

    fig.suptitle(title)
    plt.tight_layout()
    return fig
