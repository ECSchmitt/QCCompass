"""Report generation utilities for QC decision logs."""

import pandas as pd
import numpy as np
from datetime import datetime
from typing import Dict, List, Optional, Union
from pathlib import Path


class QCDecisionLog:
    """Track and document QC decisions throughout an analysis."""

    def __init__(self, dataset_name: str = "Unnamed Dataset"):
        """Initialize a QC decision log.

        Parameters
        ----------
        dataset_name : str
            Name of the dataset being analyzed
        """
        self.dataset_name = dataset_name
        self.decisions = []
        self.start_time = datetime.now()

    def log_decision(
        self,
        category: str,
        decision: str,
        rationale: str,
        metrics: Optional[Dict] = None,
        samples_affected: Optional[List[str]] = None,
        features_affected: Optional[int] = None
    ):
        """Log a QC decision.

        Parameters
        ----------
        category : str
            Category of decision (e.g., 'sample_qc', 'normalization', 'filtering')
        decision : str
            The decision made (e.g., 'Remove sample X', 'Apply median normalization')
        rationale : str
            Justification for the decision
        metrics : dict, optional
            Relevant metrics that informed the decision
        samples_affected : list, optional
            Sample IDs affected by this decision
        features_affected : int, optional
            Number of features affected
        """
        entry = {
            'timestamp': datetime.now().isoformat(),
            'category': category,
            'decision': decision,
            'rationale': rationale,
            'metrics': metrics or {},
            'samples_affected': samples_affected or [],
            'features_affected': features_affected
        }
        self.decisions.append(entry)

    def log_threshold_choice(
        self,
        parameter: str,
        value: Union[int, float],
        default_value: Union[int, float],
        rationale: str,
        impact: str
    ):
        """Log a threshold parameter choice.

        Parameters
        ----------
        parameter : str
            Name of the threshold parameter
        value : int or float
            Chosen value
        default_value : int or float
            Default/typical value
        rationale : str
            Why this value was chosen
        impact : str
            What effect this choice has on the data
        """
        entry = {
            'timestamp': datetime.now().isoformat(),
            'category': 'threshold_choice',
            'decision': f"Set {parameter} = {value} (default: {default_value})",
            'rationale': rationale,
            'metrics': {
                'parameter': parameter,
                'value': value,
                'default': default_value
            },
            'impact': impact,
            'samples_affected': [],
            'features_affected': None
        }
        self.decisions.append(entry)

    def log_go_nogo(
        self,
        decision: str,
        confidence: str,
        key_factors: List[str],
        caveats: Optional[List[str]] = None
    ):
        """Log a final go/no-go decision.

        Parameters
        ----------
        decision : str
            'GO', 'NO-GO', or 'CONDITIONAL'
        confidence : str
            'high', 'medium', or 'low'
        key_factors : list
            Main factors supporting the decision
        caveats : list, optional
            Any caveats or conditions on the decision
        """
        entry = {
            'timestamp': datetime.now().isoformat(),
            'category': 'go_nogo',
            'decision': decision,
            'rationale': f"Confidence: {confidence}",
            'metrics': {
                'confidence': confidence,
                'key_factors': key_factors,
                'caveats': caveats or []
            },
            'samples_affected': [],
            'features_affected': None
        }
        self.decisions.append(entry)

    def to_markdown(self) -> str:
        """Generate markdown report of all decisions.

        Returns
        -------
        str
            Markdown-formatted decision log
        """
        lines = [
            f"# QC Decision Log: {self.dataset_name}",
            "",
            f"**Analysis started:** {self.start_time.strftime('%Y-%m-%d %H:%M')}",
            f"**Report generated:** {datetime.now().strftime('%Y-%m-%d %H:%M')}",
            "",
            "---",
            ""
        ]

        # Group by category
        categories = {}
        for d in self.decisions:
            cat = d['category']
            if cat not in categories:
                categories[cat] = []
            categories[cat].append(d)

        # Format each category
        for category, entries in categories.items():
            lines.append(f"## {category.replace('_', ' ').title()}")
            lines.append("")

            for entry in entries:
                lines.append(f"### {entry['decision']}")
                lines.append("")
                lines.append(f"**Rationale:** {entry['rationale']}")
                lines.append("")

                if entry['metrics']:
                    lines.append("**Metrics:**")
                    for key, value in entry['metrics'].items():
                        if isinstance(value, list):
                            lines.append(f"- {key}:")
                            for item in value:
                                lines.append(f"  - {item}")
                        else:
                            lines.append(f"- {key}: {value}")
                    lines.append("")

                if entry['samples_affected']:
                    lines.append(f"**Samples affected:** {', '.join(entry['samples_affected'])}")
                    lines.append("")

                if entry['features_affected'] is not None:
                    lines.append(f"**Features affected:** {entry['features_affected']}")
                    lines.append("")

                lines.append("---")
                lines.append("")

        return "\n".join(lines)

    def to_dataframe(self) -> pd.DataFrame:
        """Convert decisions to DataFrame.

        Returns
        -------
        pd.DataFrame
            Decision log as tabular data
        """
        return pd.DataFrame(self.decisions)

    def save(self, filepath: Union[str, Path], format: str = 'markdown'):
        """Save decision log to file.

        Parameters
        ----------
        filepath : str or Path
            Output file path
        format : str
            'markdown' or 'csv'
        """
        filepath = Path(filepath)

        if format == 'markdown':
            filepath.write_text(self.to_markdown())
        elif format == 'csv':
            self.to_dataframe().to_csv(filepath, index=False)
        else:
            raise ValueError(f"Unknown format: {format}")


def generate_qc_summary_table(
    sample_flags: pd.DataFrame,
    feature_flags: Optional[pd.DataFrame] = None
) -> str:
    """Generate a markdown summary table of QC results.

    Parameters
    ----------
    sample_flags : pd.DataFrame
        Sample QC flags from qc.flag_low_quality_samples
    feature_flags : pd.DataFrame, optional
        Feature QC flags from qc.flag_low_quality_features

    Returns
    -------
    str
        Markdown table
    """
    lines = ["## QC Summary", ""]

    # Sample summary
    lines.append("### Sample QC")
    lines.append("")
    lines.append("| Metric | Value |")
    lines.append("|--------|-------|")
    lines.append(f"| Total samples | {len(sample_flags)} |")
    lines.append(f"| Samples flagged | {sample_flags['flagged'].sum()} |")
    lines.append(f"| - High missingness | {sample_flags['flag_missingness'].sum()} |")
    lines.append(f"| - Low correlation | {sample_flags['flag_correlation'].sum()} |")
    lines.append(f"| - PCA outlier | {sample_flags['flag_pca_outlier'].sum()} |")
    lines.append(f"| Median correlation | {sample_flags['median_correlation'].median():.3f} |")
    lines.append("")

    if sample_flags['flagged'].any():
        flagged_samples = sample_flags[sample_flags['flagged']].index.tolist()
        lines.append(f"**Flagged samples:** {', '.join(flagged_samples)}")
        lines.append("")

    # Feature summary
    if feature_flags is not None:
        lines.append("### Feature QC")
        lines.append("")
        lines.append("| Metric | Value |")
        lines.append("|--------|-------|")
        lines.append(f"| Total features | {len(feature_flags)} |")
        lines.append(f"| Features flagged | {feature_flags['flagged'].sum()} |")
        lines.append(f"| - High missingness | {feature_flags['flag_missingness'].sum()} |")
        lines.append("")

    return "\n".join(lines)


def generate_threshold_exploration_report(
    matrix: pd.DataFrame,
    threshold_results: Dict[str, pd.DataFrame]
) -> str:
    """Generate report comparing different threshold settings.

    Parameters
    ----------
    matrix : pd.DataFrame
        Original intensity matrix
    threshold_results : dict
        Dictionary mapping threshold description to resulting flags

    Returns
    -------
    str
        Markdown report
    """
    lines = [
        "## Threshold Exploration",
        "",
        "Comparison of different QC threshold settings:",
        "",
        "| Threshold Setting | Samples Flagged | Features Remaining |",
        "|-------------------|-----------------|-------------------|"
    ]

    for desc, (sample_flags, feature_flags) in threshold_results.items():
        n_flagged = sample_flags['flagged'].sum()
        n_remaining = (~feature_flags['flagged']).sum()
        lines.append(f"| {desc} | {n_flagged} | {n_remaining} |")

    lines.append("")
    lines.append("Consider the trade-off between data quality and data quantity when choosing thresholds.")
    lines.append("")

    return "\n".join(lines)


def checkpoint_assert(
    condition: bool,
    message: str,
    decision_log: Optional[QCDecisionLog] = None
):
    """Assert a checkpoint condition and optionally log it.

    Parameters
    ----------
    condition : bool
        Condition to check
    message : str
        Description of the checkpoint
    decision_log : QCDecisionLog, optional
        Decision log to record checkpoint

    Raises
    ------
    AssertionError
        If condition is False
    """
    if decision_log is not None:
        status = "PASSED" if condition else "FAILED"
        decision_log.log_decision(
            category='checkpoint',
            decision=f"Checkpoint {status}: {message}",
            rationale="Automated checkpoint verification",
            metrics={'passed': condition}
        )

    assert condition, f"Checkpoint failed: {message}"


def format_decision_box(
    title: str,
    content: str,
    box_type: str = 'info'
) -> str:
    """Format a decision box for display.

    Parameters
    ----------
    title : str
        Box title
    content : str
        Box content
    box_type : str
        'info', 'warning', 'danger', or 'success'

    Returns
    -------
    str
        Formatted markdown/HTML
    """
    return f"""
::: {{.callout-{box_type}}}
## {title}

{content}
:::
"""


def create_go_nogo_badge(decision: str) -> str:
    """Create a visual badge for go/no-go decision.

    Parameters
    ----------
    decision : str
        'GO', 'NO-GO', or 'CONDITIONAL'

    Returns
    -------
    str
        Markdown/HTML badge
    """
    colors = {
        'GO': 'success',
        'NO-GO': 'danger',
        'CONDITIONAL': 'warning'
    }

    color = colors.get(decision.upper(), 'secondary')

    return f"""
::: {{.callout-{color}}}
## Decision: {decision.upper()}
:::
"""
