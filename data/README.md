# QC Compass Synthetic Datasets

This directory contains synthetic proteomics datasets designed for teaching QC concepts. Each dataset has specific planted quality issues for students to discover and address.

## Dataset Overview

| Directory | Dataset Type | Planted Issues |
|-----------|--------------|----------------|
| `core-qc/` | Generic proteome | 1 low-quality replicate, mild batch effect |
| `proteome/` | 3 conditions × 4 reps | Contaminants, missingness pattern, 1 outlier |
| `phospho/` | Treatment vs control + proteome | Poor localization subset, proteins with abundance changes |
| `ubiquitin/` | Stimulus time-course + proteome | K-GG enrichment variation, batch effect |
| `pulldown/` | Bait vs 3 control types | High background in one control, dominant bait |
| `proximity/` | TurboID vs controls | Strong background, spatial diffusion |
| `capstone/` | Mystery dataset | Multiple issues for comprehensive assessment |

## File Structure

Each dataset directory contains:

```
dataset/
├── sample_metadata.csv      # Sample information
├── intensity_matrix.csv     # Main data matrix (features × samples)
└── [additional files]       # Dataset-specific files
```

## Planted Issues by Module

### Core QC (Module 01)
- One sample with ~35% missingness
- Mild batch effect visible in PC2
- One sample with lower correlation (~0.78)

### Global Proteome (Module 02)
- Keratin contaminants included
- One sample is a clear PCA outlier
- Distribution shift requiring normalization
- One borderline replicate for drop/keep decision

### Phosphoproteome (Module 03)
- ~20% of sites have localization probability < 0.75
- Several proteins show >2-fold abundance changes
- Matched proteome data for normalization exercise

### Ubiquitination (Module 04)
- Variable K-GG enrichment efficiency across samples
- Two batches with visible batch effect
- Matched proteome data

### Pull-downs (Module 05)
- Bead-only, IgG, and KO controls
- One control type shows high background
- Known contaminants included
- Bait protein is dominant

### Proximity Labeling (Module 06)
- Strong endogenous biotin background
- Spatial diffusion artifacts (moderate enrichment zone)
- Control vs bait comparison

### Capstone (Module 07)
- Combination of multiple issue types
- Students must identify data type and issues independently

## Data Generation

These datasets were generated synthetically to ensure reproducible QC issues. They are based on realistic intensity distributions and correlation structures from real proteomics experiments, but all values are simulated.

## Using These Datasets

Students should treat these as "real" datasets:
1. Don't look at this README until after completing the exercises
2. Discover issues through systematic QC application
3. Document all findings and decisions

## License

These datasets are provided under the MIT License for educational purposes.
