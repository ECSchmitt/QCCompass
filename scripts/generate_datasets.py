"""Generate synthetic datasets with planted QC issues for QC Compass.

Run this script to create all training datasets:
    python scripts/generate_datasets.py
"""

import numpy as np
import pandas as pd
from pathlib import Path

np.random.seed(42)

DATA_DIR = Path(__file__).parent.parent / "data"


def generate_base_proteome(n_proteins=2000, n_samples=12, mean_intensity=22, std_intensity=3):
    """Generate base proteome intensity matrix."""
    # Protein means (some high, some low abundance)
    protein_means = np.random.normal(mean_intensity, std_intensity, n_proteins)
    protein_means = np.clip(protein_means, 15, 30)

    # Generate intensities with sample-specific variation
    intensities = np.zeros((n_proteins, n_samples))
    for i in range(n_proteins):
        sample_noise = np.random.normal(0, 0.5, n_samples)
        intensities[i, :] = protein_means[i] + sample_noise

    return intensities


def add_missingness(matrix, overall_rate=0.15, sample_specific=None):
    """Add missing values to matrix."""
    result = matrix.copy()

    # Overall random missingness
    mask = np.random.random(matrix.shape) < overall_rate
    result[mask] = np.nan

    # Sample-specific missingness
    if sample_specific:
        for sample_idx, rate in sample_specific.items():
            additional_mask = np.random.random(matrix.shape[0]) < rate
            result[additional_mask, sample_idx] = np.nan

    return result


def add_batch_effect(matrix, batch_labels, effect_size=0.5):
    """Add batch effect to matrix."""
    result = matrix.copy()
    batches = np.unique(batch_labels)

    for batch in batches:
        batch_mask = np.array(batch_labels) == batch
        batch_shift = np.random.normal(0, effect_size)
        result[:, batch_mask] += batch_shift

    return result


def generate_core_qc_dataset():
    """Generate core QC dataset with:
    - 1 low-quality replicate
    - Mild batch effect
    """
    print("Generating core-qc dataset...")

    n_proteins = 1500
    n_samples = 12
    conditions = ['A', 'A', 'A', 'A', 'B', 'B', 'B', 'B', 'C', 'C', 'C', 'C']
    batches = [1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2]
    sample_names = [f'sample_{i+1:02d}' for i in range(n_samples)]
    protein_names = [f'PROT_{i+1:05d}' for i in range(n_proteins)]

    # Generate base data
    matrix = generate_base_proteome(n_proteins, n_samples)

    # Add condition effects
    for i, cond in enumerate(conditions):
        if cond == 'B':
            # 200 proteins up in B
            matrix[:200, i] += np.random.normal(1.5, 0.3, 200)
        elif cond == 'C':
            # 150 proteins up, 150 down in C
            matrix[:150, i] += np.random.normal(2.0, 0.3, 150)
            matrix[150:300, i] -= np.random.normal(1.5, 0.3, 150)

    # Add mild batch effect
    matrix = add_batch_effect(matrix, batches, effect_size=0.3)

    # Add missingness (higher in sample 7)
    matrix = add_missingness(matrix, overall_rate=0.12, sample_specific={6: 0.25})

    # Make sample 7 slightly lower correlation (add noise)
    matrix[:, 6] += np.random.normal(0, 0.8, n_proteins)

    # Create DataFrames
    intensity_df = pd.DataFrame(matrix, index=protein_names, columns=sample_names)
    metadata_df = pd.DataFrame({
        'sample_id': sample_names,
        'condition': conditions,
        'batch': batches
    })

    # Save
    output_dir = DATA_DIR / 'core-qc'
    output_dir.mkdir(parents=True, exist_ok=True)
    intensity_df.to_csv(output_dir / 'intensity_matrix.csv')
    metadata_df.to_csv(output_dir / 'sample_metadata.csv', index=False)

    print(f"  Saved to {output_dir}")


def generate_proteome_dataset():
    """Generate global proteome dataset with:
    - Contaminants
    - Missingness pattern
    - 1 outlier
    """
    print("Generating proteome dataset...")

    n_proteins = 2500
    n_contaminants = 15
    n_samples = 12
    conditions = ['ctrl', 'ctrl', 'ctrl', 'ctrl', 'treat1', 'treat1', 'treat1', 'treat1',
                  'treat2', 'treat2', 'treat2', 'treat2']
    sample_names = [f'{c}_rep{i+1}' for i, c in enumerate(conditions)]

    # Protein names (including contaminants)
    protein_names = [f'P{i+1:05d}' for i in range(n_proteins - n_contaminants)]
    contaminant_names = [f'CON__keratin_{i+1}' for i in range(n_contaminants)]
    all_proteins = protein_names + contaminant_names

    # Generate base data
    matrix = generate_base_proteome(n_proteins, n_samples)

    # Add treatment effects
    for i, cond in enumerate(conditions):
        if cond == 'treat1':
            matrix[:300, i] += np.random.normal(1.2, 0.2, 300)
            matrix[300:500, i] -= np.random.normal(0.8, 0.2, 200)
        elif cond == 'treat2':
            matrix[:400, i] += np.random.normal(2.0, 0.3, 400)
            matrix[400:700, i] -= np.random.normal(1.5, 0.3, 300)

    # Add missingness
    matrix = add_missingness(matrix, overall_rate=0.15)

    # Make sample 3 an outlier
    matrix[:, 2] += np.random.normal(0, 1.5, n_proteins)

    # Contaminants: high in all samples, variable
    matrix[-n_contaminants:, :] = np.random.normal(26, 1, (n_contaminants, n_samples))

    # Create DataFrames
    intensity_df = pd.DataFrame(matrix, index=all_proteins, columns=sample_names)
    metadata_df = pd.DataFrame({
        'sample_id': sample_names,
        'condition': conditions
    })

    # Save
    output_dir = DATA_DIR / 'proteome'
    output_dir.mkdir(parents=True, exist_ok=True)
    intensity_df.to_csv(output_dir / 'intensity_matrix.csv')
    metadata_df.to_csv(output_dir / 'sample_metadata.csv', index=False)

    print(f"  Saved to {output_dir}")


def generate_phospho_dataset():
    """Generate phosphoproteome dataset with:
    - Poor localization subset
    - Matched proteome data
    - Proteins with abundance changes
    """
    print("Generating phospho dataset...")

    n_sites = 3000
    n_proteins = 1800
    n_samples = 8
    conditions = ['ctrl', 'ctrl', 'ctrl', 'ctrl', 'treat', 'treat', 'treat', 'treat']
    sample_names = [f'{c}_{i+1}' for i, c in enumerate(conditions)]

    # Site names with protein mapping
    site_names = []
    protein_mapping = []
    proteins_for_sites = np.random.choice(n_proteins, n_sites)
    for i, prot_idx in enumerate(proteins_for_sites):
        prot_name = f'PROT{prot_idx+1:05d}'
        site_name = f'{prot_name}_S{np.random.randint(1, 500)}'
        site_names.append(site_name)
        protein_mapping.append(prot_name)

    # Generate localization probabilities
    loc_probs = np.concatenate([
        np.random.beta(20, 2, int(n_sites * 0.7)),   # High confidence (70%)
        np.random.beta(5, 3, int(n_sites * 0.15)),   # Medium confidence (15%)
        np.random.beta(2, 5, int(n_sites * 0.15))    # Low confidence (15%)
    ])
    np.random.shuffle(loc_probs)
    loc_probs = np.clip(loc_probs, 0, 1)

    # Generate phospho matrix
    phospho_matrix = generate_base_proteome(n_sites, n_samples, mean_intensity=20, std_intensity=4)

    # Add treatment effects for some sites
    for i, cond in enumerate(conditions):
        if cond == 'treat':
            phospho_matrix[:500, i] += np.random.normal(1.5, 0.3, 500)
            phospho_matrix[500:800, i] -= np.random.normal(1.2, 0.3, 300)

    phospho_matrix = add_missingness(phospho_matrix, overall_rate=0.25)

    # Generate matched proteome
    protein_names = [f'PROT{i+1:05d}' for i in range(n_proteins)]
    proteome_matrix = generate_base_proteome(n_proteins, n_samples, mean_intensity=22, std_intensity=3)

    # Add protein-level changes (some proteins change abundance)
    for i, cond in enumerate(conditions):
        if cond == 'treat':
            proteome_matrix[:100, i] += np.random.normal(2.0, 0.3, 100)  # Up
            proteome_matrix[100:180, i] -= np.random.normal(1.8, 0.3, 80)  # Down

    proteome_matrix = add_missingness(proteome_matrix, overall_rate=0.10)

    # Create DataFrames
    phospho_df = pd.DataFrame(phospho_matrix, index=site_names, columns=sample_names)
    phospho_meta = pd.DataFrame({
        'site_id': site_names,
        'protein': protein_mapping,
        'localization_prob': loc_probs
    }).set_index('site_id')
    proteome_df = pd.DataFrame(proteome_matrix, index=protein_names, columns=sample_names)
    sample_meta = pd.DataFrame({
        'sample_id': sample_names,
        'condition': conditions
    })

    # Save
    output_dir = DATA_DIR / 'phospho'
    output_dir.mkdir(parents=True, exist_ok=True)
    phospho_df.to_csv(output_dir / 'phospho_intensity.csv')
    phospho_meta.to_csv(output_dir / 'phospho_metadata.csv')
    proteome_df.to_csv(output_dir / 'proteome_intensity.csv')
    sample_meta.to_csv(output_dir / 'sample_metadata.csv', index=False)

    print(f"  Saved to {output_dir}")


def generate_ubiquitin_dataset():
    """Generate ubiquitination dataset with:
    - K-GG enrichment variation
    - Batch effect
    - Matched proteome
    """
    print("Generating ubiquitin dataset...")

    n_sites = 4000
    n_proteins = 2000
    n_samples = 12
    conditions = ['0h', '0h', '0h', '2h', '2h', '2h', '6h', '6h', '6h', '24h', '24h', '24h']
    batches = [1, 1, 2, 1, 1, 2, 1, 2, 2, 1, 2, 2]
    sample_names = [f't{c}_rep{i%3+1}' for i, c in enumerate(conditions)]

    # Generate site names
    site_names = [f'UBIQ{i+1:05d}_K{np.random.randint(1, 800)}' for i in range(n_sites)]
    protein_mapping = [f'PROT{np.random.randint(1, n_proteins+1):05d}' for _ in range(n_sites)]

    # Generate K-GG matrix
    kgg_matrix = generate_base_proteome(n_sites, n_samples, mean_intensity=18, std_intensity=4)

    # Add time-course effects
    for i, cond in enumerate(conditions):
        if cond == '2h':
            kgg_matrix[:800, i] += np.random.normal(1.0, 0.3, 800)
        elif cond == '6h':
            kgg_matrix[:1200, i] += np.random.normal(1.8, 0.3, 1200)
            kgg_matrix[1200:1600, i] -= np.random.normal(1.0, 0.3, 400)
        elif cond == '24h':
            kgg_matrix[:600, i] += np.random.normal(1.2, 0.3, 600)
            kgg_matrix[600:1400, i] -= np.random.normal(1.5, 0.3, 800)

    # Add batch effect
    kgg_matrix = add_batch_effect(kgg_matrix, batches, effect_size=0.6)

    # Variable enrichment: sample 6 has lower site counts
    kgg_matrix = add_missingness(kgg_matrix, overall_rate=0.20, sample_specific={5: 0.35})

    # Generate proteome
    protein_names = [f'PROT{i+1:05d}' for i in range(n_proteins)]
    proteome_matrix = generate_base_proteome(n_proteins, n_samples)
    proteome_matrix = add_missingness(proteome_matrix, overall_rate=0.10)

    # Create DataFrames
    kgg_df = pd.DataFrame(kgg_matrix, index=site_names, columns=sample_names)
    kgg_meta = pd.DataFrame({
        'site_id': site_names,
        'protein': protein_mapping
    }).set_index('site_id')
    proteome_df = pd.DataFrame(proteome_matrix, index=protein_names, columns=sample_names)
    sample_meta = pd.DataFrame({
        'sample_id': sample_names,
        'condition': conditions,
        'batch': batches
    })

    # Save
    output_dir = DATA_DIR / 'ubiquitin'
    output_dir.mkdir(parents=True, exist_ok=True)
    kgg_df.to_csv(output_dir / 'kgg_intensity.csv')
    kgg_meta.to_csv(output_dir / 'kgg_metadata.csv')
    proteome_df.to_csv(output_dir / 'proteome_intensity.csv')
    sample_meta.to_csv(output_dir / 'sample_metadata.csv', index=False)

    print(f"  Saved to {output_dir}")


def generate_pulldown_dataset():
    """Generate pulldown dataset with:
    - Multiple control types
    - High background in one control
    - Dominant bait
    """
    print("Generating pulldown dataset...")

    n_proteins = 800
    sample_types = ['bait', 'bait', 'bait', 'beads', 'beads', 'beads',
                    'IgG', 'IgG', 'IgG', 'KO', 'KO', 'KO']
    control_types = ['bait', 'bait', 'bait', 'bead_only', 'bead_only', 'bead_only',
                     'IgG', 'IgG', 'IgG', 'knockout', 'knockout', 'knockout']
    sample_names = [f'{t}_{i%3+1}' for i, t in enumerate(sample_types)]
    protein_names = [f'IP_PROT{i+1:04d}' for i in range(n_proteins)]

    # Generate base - most proteins not enriched
    matrix = generate_base_proteome(n_proteins, len(sample_types), mean_intensity=18, std_intensity=3)

    # Bait: protein 0 is the bait itself (dominant)
    for i, st in enumerate(sample_types):
        if st == 'bait':
            matrix[0, i] = 28 + np.random.normal(0, 0.3)  # Very high
            # True interactors (proteins 1-50)
            matrix[1:51, i] += np.random.normal(4, 0.5, 50)
            # Weaker interactors (51-100)
            matrix[51:101, i] += np.random.normal(2, 0.5, 50)

    # IgG control has high background
    for i, st in enumerate(sample_types):
        if control_types[i] == 'IgG':
            matrix[101:150, i] += np.random.normal(2.5, 0.5, 49)  # IgG-binding proteins

    # Background proteins (present everywhere)
    matrix[700:, :] = np.random.normal(22, 1, (100, len(sample_types)))

    # Missingness
    matrix = add_missingness(matrix, overall_rate=0.30)

    # True interactors should always be detected in bait
    for i, st in enumerate(sample_types):
        if st == 'bait':
            matrix[:51, i] = np.where(np.isnan(matrix[:51, i]),
                                       np.random.normal(22, 1, 51),
                                       matrix[:51, i])

    # Create DataFrames
    intensity_df = pd.DataFrame(matrix, index=protein_names, columns=sample_names)
    sample_meta = pd.DataFrame({
        'sample_id': sample_names,
        'sample_type': sample_types,
        'control_type': control_types
    })

    # Save
    output_dir = DATA_DIR / 'pulldown'
    output_dir.mkdir(parents=True, exist_ok=True)
    intensity_df.to_csv(output_dir / 'intensity_matrix.csv')
    sample_meta.to_csv(output_dir / 'sample_metadata.csv', index=False)

    print(f"  Saved to {output_dir}")


def generate_proximity_dataset():
    """Generate proximity labeling dataset with:
    - Strong background
    - Spatial diffusion artifacts
    """
    print("Generating proximity dataset...")

    n_proteins = 1200
    sample_types = ['bait', 'bait', 'bait', 'control', 'control', 'control']
    sample_names = [f'turboID_{i+1}' if t == 'bait' else f'ctrl_{i-2}'
                    for i, t in enumerate(sample_types)]
    protein_names = [f'PROX{i+1:04d}' for i in range(n_proteins)]

    # Generate base
    matrix = generate_base_proteome(n_proteins, len(sample_types), mean_intensity=18, std_intensity=3)

    # Proximal proteins (graded by distance)
    for i, st in enumerate(sample_types):
        if st == 'bait':
            # Very close (0-50): high enrichment
            matrix[:50, i] += np.random.normal(5, 0.5, 50)
            # Close (50-150): moderate enrichment
            matrix[50:150, i] += np.random.normal(3, 0.5, 100)
            # Nearby (150-300): low enrichment
            matrix[150:300, i] += np.random.normal(1.5, 0.5, 150)

    # Endogenously biotinylated proteins (high in all samples)
    # These are background in both bait and control
    matrix[1000:1020, :] = np.random.normal(25, 0.5, (20, len(sample_types)))

    # Some background in controls too
    matrix[300:350, 3:] += np.random.normal(0.5, 0.3, (50, 3))

    # Missingness
    matrix = add_missingness(matrix, overall_rate=0.20)

    # Create DataFrames
    intensity_df = pd.DataFrame(matrix, index=protein_names, columns=sample_names)
    sample_meta = pd.DataFrame({
        'sample_id': sample_names,
        'sample_type': sample_types
    })

    # Save
    output_dir = DATA_DIR / 'proximity'
    output_dir.mkdir(parents=True, exist_ok=True)
    intensity_df.to_csv(output_dir / 'intensity_matrix.csv')
    sample_meta.to_csv(output_dir / 'sample_metadata.csv', index=False)

    print(f"  Saved to {output_dir}")


def generate_capstone_dataset():
    """Generate capstone dataset with multiple issues."""
    print("Generating capstone dataset...")

    # This is a global proteome with multiple issues
    n_proteins = 2000
    n_samples = 12
    conditions = ['control', 'control', 'control', 'treatment', 'treatment', 'treatment',
                  'control', 'control', 'control', 'treatment', 'treatment', 'treatment']
    batches = [1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2]
    sample_names = [f'S{i+1:02d}' for i in range(n_samples)]
    protein_names = [f'GENE{i+1:05d}' for i in range(n_proteins)]

    # Generate base
    matrix = generate_base_proteome(n_proteins, n_samples)

    # Treatment effects
    for i, cond in enumerate(conditions):
        if cond == 'treatment':
            matrix[:400, i] += np.random.normal(1.5, 0.3, 400)
            matrix[400:700, i] -= np.random.normal(1.2, 0.3, 300)

    # ISSUE 1: Batch effect
    matrix = add_batch_effect(matrix, batches, effect_size=0.7)

    # ISSUE 2: One outlier sample (sample 4)
    matrix[:, 3] += np.random.normal(0, 1.8, n_proteins)

    # ISSUE 3: High missingness in sample 9
    matrix = add_missingness(matrix, overall_rate=0.12, sample_specific={8: 0.40})

    # ISSUE 4: Low correlation sample (sample 11)
    matrix[:, 10] += np.random.normal(0, 1.2, n_proteins)

    # ISSUE 5: Contaminants
    contam_names = [f'CON_keratin{i}' for i in range(10)]
    contam_matrix = np.random.normal(25, 1, (10, n_samples))

    all_proteins = protein_names + contam_names
    full_matrix = np.vstack([matrix, contam_matrix])

    # Create DataFrames
    intensity_df = pd.DataFrame(full_matrix, index=all_proteins, columns=sample_names)
    sample_meta = pd.DataFrame({
        'sample_id': sample_names,
        'group': conditions,
        'processing_batch': batches
    })

    # Save
    output_dir = DATA_DIR / 'capstone'
    output_dir.mkdir(parents=True, exist_ok=True)
    intensity_df.to_csv(output_dir / 'intensity_matrix.csv')
    sample_meta.to_csv(output_dir / 'sample_metadata.csv', index=False)

    print(f"  Saved to {output_dir}")


def main():
    """Generate all datasets."""
    print("=" * 50)
    print("QC Compass Dataset Generator")
    print("=" * 50)

    generate_core_qc_dataset()
    generate_proteome_dataset()
    generate_phospho_dataset()
    generate_ubiquitin_dataset()
    generate_pulldown_dataset()
    generate_proximity_dataset()
    generate_capstone_dataset()

    print("\n" + "=" * 50)
    print("All datasets generated successfully!")
    print("=" * 50)


if __name__ == '__main__':
    main()
