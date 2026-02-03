# QC Compass

An interactive course teaching proteomics undergraduates to assess data quality and make defensible go/no-go decisions.

[![Launch Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/ECSchmitt/QCCompass/main?urlpath=lab)
[![Build Site](https://github.com/ECSchmitt/QCCompass/actions/workflows/build-site.yml/badge.svg)](https://github.com/ECSchmitt/QCCompass/actions/workflows/build-site.yml)

## Overview

QC Compass provides hands-on training in quality control for mass spectrometry-based proteomics. Students learn to:

- Apply systematic QC checklists to proteomics datasets
- Understand and explore QC threshold trade-offs
- Make defensible decisions about data quality
- Handle specialized workflows (phosphoproteomics, ubiquitination, pull-downs, proximity labeling)

## Course Modules

| Module | Topic | Key Skills |
|--------|-------|------------|
| 00 | Getting Started | Environment setup, data loading basics |
| 01 | Core QC | Universal QC checklist, threshold exploration |
| 02 | Global Proteome | Normalization choices, outlier decisions |
| 03 | Phosphoproteome | Localization filtering, PTM-to-proteome normalization |
| 04 | Ubiquitination | K-GG enrichment QC, protein-level normalization |
| 05 | Pull-downs | Control strategies, enrichment scoring |
| 06 | Proximity Labeling | Background assessment, method principles |
| 07 | Capstone | End-to-end QC report on mystery dataset |

## Getting Started

### Option 1: Binder (Recommended)

Click the "Launch Binder" button above to start an interactive environment in your browser. No installation required.

### Option 2: Local Installation

1. Clone the repository:
   ```bash
   git clone https://github.com/ECSchmitt/QCCompass.git
   cd QCCompass
   ```

2. Create and activate the conda environment:
   ```bash
   conda env create -f environment.yml
   conda activate qccompass
   ```

3. Launch Jupyter Lab:
   ```bash
   jupyter lab
   ```

4. (Optional) Preview the course website:
   ```bash
   quarto preview
   ```

## Data Formats Supported

- **DIA-NN**: Parquet output files
- **MaxQuant**: proteinGroups.txt, evidence.txt, Phospho(STY)Sites.txt, GlyGly(K)Sites.txt

## Requirements

- Python 3.10+
- See `environment.yml` for full dependency list

## License

MIT License - see [LICENSE](LICENSE) for details.

## Contributing

Contributions are welcome! Please open an issue to discuss proposed changes before submitting a pull request.

## Acknowledgments

Developed for proteomics education at [Institution Name].
