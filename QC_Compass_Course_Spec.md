# QC Compass: Proteomics Data Quality & Decision-Making
> **GitHub repo short description (≤350 chars):**  
> QC Compass is an interactive, GitHub-hosted course teaching proteomics beginners to assess data quality and make sound analysis decisions across global proteome, phosphoproteome, pull-downs (OTUBD/LotA, antibody IP), and biotin proximity labeling—via guided notebooks, checklists, and datasets.

---

## 0) One-sentence goal
Create a beginner-friendly, *interactive* course that teaches undergrad proteomics students how to **assess data quality**, **make defensible analysis decisions**, and **avoid common pitfalls** across multiple experiment types (proteome, phosphoproteome, pull-downs, proximity labeling).

---

## 1) Target audience + constraints
- **Audience:** undergrad / early MSc, little-to-no coding background
- **Core need:** “What should I check next?” decision-making, not just buttons/tutorial
- **Primary bottleneck:** data handling + QC interpretation
- **Assumption:** students typically have *processed* outputs (e.g., MaxQuant `evidence.txt`, DIA-NN report, Spectronaut export, FragPipe tables), not raw files.
- **Deliverable:** GitHub repo hosting:
  - a website (readings + walkthroughs),
  - interactive notebooks (hands-on),
  - datasets (small + safe),
  - auto-checks (to guide students + reduce instructor load).

---

## 2) Hosting/platform recommendation (choose one default, keep alternatives)
### Default (recommended): **GitHub + GitHub Pages + Quarto + Binder**
- **Why:** Quarto builds a clean course site; notebooks run via Binder; minimal infra.
- **Students click:** “Open in Binder” → execute notebooks in browser.
- **Instructor:** can update content via PRs; publish via Pages.

### Alternative A: GitHub Pages + MkDocs Material + Jupyter notebooks
- Slightly more config; very clean docs.

### Alternative B: GitHub + Codespaces (best UX, but may require institutional access)
- Great if your org has Codespaces enabled; runs heavier tooling.

> **Claude Code:** implement the **default** path (Quarto + Pages + Binder), but keep the repo structure flexible.

---

## 3) Learning outcomes (explicit)
By the end, a student can:
1. Identify *critical QC indicators* for proteomics and interpret what “good/bad” looks like.
2. Detect common issues (contamination, batch effects, bad replicates, poor ID rates, mis-annotation).
3. Choose sensible preprocessing steps (filtering, normalization, missing value handling) and justify them.
4. Perform a basic, defensible analysis for each experiment type:
   - global proteome,
   - phosphoproteome,
   - pull-downs (OTUBD / LotA, antibody IP),
   - biotin-based proximity labeling.
5. Produce a short QC report + decision log that could go into a lab notebook.

---

## 4) Pedagogical format
Each module includes:
- **Concept page** (what/why)
- **Checklist** (what to check)
- **Interactive notebook** (do it)
- **Decision points** (“If X then do Y”)
- **Mini-quiz** (self-check)
- **Capstone** (end-to-end analysis + QC report)

Interactivity requirements:
- Use notebooks with:
  - guided tasks (TODO cells),
  - “show solution” sections,
  - lightweight plotting,
  - automated checks (unit tests / assertions).
- Keep runtimes short (<5–8 min in Binder).

---

## 5) Tech stack (implementation details)
### Languages
- Default: **Python**
- Optional later: add R notebooks (but do not block MVP).

### Python packages (keep minimal; pinned)
- `pandas`, `numpy`
- `matplotlib` (avoid seaborn to keep consistent + lightweight)
- `scipy`
- `statsmodels` (basic differential analysis)
- `scikit-learn` (PCA)
- Optional: `plotly` (only if performance ok in Binder)
- Optional proteomics helpers (only if lightweight): `pyteomics` (but not required if using processed tables)

### Environment
Provide both:
- `environment.yml` (conda)
- `requirements.txt` (pip for Binder)

### Execution
- Binder via `repo2docker` using `environment.yml`
- CI:
  - build site (Quarto) on push to main,
  - run notebook smoke tests (optional, at least import checks).

---

## 6) Repository structure (exact)
```
proteomics-qc-course/
  README.md
  LICENSE
  CODE_OF_CONDUCT.md
  CONTRIBUTING.md

  _quarto.yml
  index.qmd
  styles.css (optional)

  content/
    00-getting-started/
      00-overview.qmd
      01-tools-and-data.qmd
      02-basic-data-skills.qmd
      lab-00-intro.ipynb

    01-core-qc/
      01-qc-checklist.qmd
      02-ids-and-fdr.qmd
      03-contaminants-and-missingness.qmd
      04-batch-and-replicates.qmd
      lab-01-core-qc.ipynb

    02-global-proteome/
      01-design-and-exports.qmd
      02-qc-global.qmd
      03-normalization.qmd
      04-differential.qmd
      lab-02-proteome.ipynb
      case-02-proteome-decision-log.qmd

    03-phosphoproteome/
      01-phospho-specific-qc.qmd
      02-localization.qmd
      03-enrichment-performance.qmd
      04-phospho-analysis.qmd
      lab-03-phospho.ipynb
      case-03-phospho.qmd

    04-pulldowns/
      01-pulldown-design.qmd
      02-antibody-ip-qc.qmd
      03-otubd-lota-qc.qmd
      lab-04-pulldown.ipynb
      case-04-pulldown.qmd

    05-proximity-labeling/
      01-biotin-tech-overview.qmd
      02-controls-and-background.qmd
      03-qc-and-analysis.qmd
      lab-05-proximity.ipynb
      case-05-proximity.qmd

    06-capstone/
      capstone-brief.qmd
      capstone-notebook.ipynb
      capstone-rubric.qmd

  data/
    README.md
    proteome/
      sample_metadata.csv
      matrix_intensity.csv
      evidence_subset.csv (optional, small)
    phospho/
      sample_metadata.csv
      phospho_sites_matrix.csv
      localization_scores.csv
    pulldown/
      sample_metadata.csv
      bait_vs_control_matrix.csv
    proximity/
      sample_metadata.csv
      proximity_matrix.csv

  notebooks/
    utils/
      io.py
      qc.py
      plots.py
      stats.py
      report.py

  quizzes/
    quiz-01-core-qc.md
    quiz-02-proteome.md
    quiz-03-phospho.md
    quiz-04-pulldown.md
    quiz-05-proximity.md

  .github/
    workflows/
      build-site.yml
      run-checks.yml
    ISSUE_TEMPLATE/
      bug_report.md
      feature_request.md

  binder/
    postBuild
```

---

## 7) Course navigation (Quarto)
- Configure `_quarto.yml` with sidebar sections:
  - Getting Started
  - Core QC
  - Proteome
  - Phosphoproteome
  - Pull-downs
  - Proximity labeling
  - Capstone
- Enable rendering of `.ipynb` notebooks.
- Add Binder button in navbar:
  - link format: `https://mybinder.org/v2/gh/<org>/<repo>/<branch>?labpath=content`

---

## 8) Data philosophy (IMPORTANT)
### Provide *small, curated teaching datasets*
- Use *processed* numeric matrices + metadata.
- Keep files tiny (few MB) for GitHub + Binder.
- Each dataset should include:
  - `sample_metadata.csv` with columns:
    - `sample_id`, `condition`, `replicate`, `batch`, `run_order`, `instrument_day`, `notes`
  - measurement matrix:
    - rows: proteins/sites
    - columns: `sample_id`s
  - optional evidence-level subset (if teaching PSM/peptide QC)

### Include realistic “issues”
Each module dataset should intentionally include at least 2–4 common problems:
- one low-quality replicate (lower IDs / intensity),
- mild batch effect,
- contaminant-like features,
- missingness pattern differences,
- for phospho: poor localization for a subset,
- for pulldown/proximity: high background in controls.

---

## 9) Core QC checklist (content to implement)
Create a reusable QC checklist page + functions that compute:

### Identification + coverage (if evidence available)
- PSM counts, peptide counts, protein IDs
- FDR sanity checks (reported vs observed thresholds)
- missed cleavages distribution (if available)
- mass error distribution (if available)

### Quantitation sanity
- intensity distribution per sample (log-scale)
- median intensity, dynamic range
- % missing values per sample + per feature
- correlation heatmap (optional) + replicate similarity
- PCA for global separation + batch hints

### Contaminants / background
- if contaminant list column exists: count & fraction
- strong single-protein dominance flag (common in IP issues)
- “sticky proteins” warning list (teach conceptually; keep implementation simple)

### Decision output
Each lab should end with a **Decision Log**:
- “I checked X. I observed Y. I decided Z because …”
Generate a markdown report via `report.py` from computed metrics.

---

## 10) Module-specific QC + analysis content (what to teach + implement)

### 02 Global proteome
Key QC:
- replicate correlations, CV distribution
- missingness patterns (MAR vs MNAR discussion at basic level)
- normalization comparison:
  - none vs median vs quantile (show effect)
- differential analysis:
  - log2FC + t-test / moderated t-test (statsmodels)
  - multiple testing correction (BH FDR)
Outputs:
- volcano plot, top table
- “drop replicate?” scenario with justification

### 03 Phosphoproteome
Phospho-specific QC:
- enrichment performance:
  - fraction phospho features vs non-phospho (if available)
- localization probability/score:
  - filter threshold exploration (e.g., 0.75 vs 0.9)
- site-level missingness higher; teach cautious imputation / filtering
Analysis:
- differential at site level
- optional: aggregate to protein-level (conceptual + simple code)

### 04 Pull-downs (OTUBD/LotA, antibody IP)
QC emphases:
- controls are everything: bead-only, IgG, KO bait, inactive mutant (teach options)
- background subtraction pitfalls
- enrichment metrics:
  - bait enrichment vs control distribution
- recognize “dominant bait” vs “everything enriched” (nonspecific binding)
Analysis:
- simple enrichment scoring:
  - log2FC(bait vs control) + significance
- present as ranked interactors
Case-specific pages:
- `02-antibody-ip-qc.qmd`
- `03-otubd-lota-qc.qmd` (same mechanics, different biological framing)

### 05 Biotin proximity labeling
QC emphases:
- strong background and spatial diffusion
- appropriate negative controls (no biotin, TurboID-only, localization mutant)
- batch effects common
Analysis:
- enrichment over controls
- “common contaminants” warning conceptually
- interpret results as proximity candidates, not direct binders

---

## 11) Notebook authoring guidelines (for Claude Code)
Each `lab-XX-*.ipynb` must:
- start with clear learning objectives (markdown cell)
- load data via `notebooks/utils/io.py`
- run QC via `notebooks/utils/qc.py`
- plot via `notebooks/utils/plots.py`
- include:
  - `# ✅ Checkpoint` cells with `assert` statements
  - `# 🧠 Decision point` prompts requiring short text answers
- end by generating:
  - `qc_report.md` artifact (in-memory or saved in a temp folder)

Keep notebooks deterministic:
- set random seed if any stochastic step.

---

## 12) Utility modules (exact functions to implement)
Create these modules in `notebooks/utils/`:

### `io.py`
- `load_metadata(path) -> DataFrame`
- `load_matrix(path) -> DataFrame` (index = feature ids)
- `validate_alignment(metadata, matrix) -> None` (raise with clear message)

### `qc.py`
- `summarize_missingness(matrix) -> (per_sample, per_feature)`
- `sample_intensity_stats(matrix) -> DataFrame`
- `compute_replicate_correlations(matrix, metadata) -> DataFrame`
- `run_pca(matrix, n_components=2) -> (scores_df, loadings_df)`
- `flag_outliers(stats_df, missing_df, corr_df) -> list[str]` (simple rule-based)

### `plots.py`
(matplotlib only; no fixed colors)
- `plot_intensity_distributions(matrix, metadata)`
- `plot_missingness(per_sample_missing)`
- `plot_pca(scores_df, metadata)`
- `plot_volcano(results_df)` (expects `log2fc`, `-log10p`)

### `stats.py`
- `median_normalize(matrix) -> matrix`
- `quantile_normalize(matrix) -> matrix` (optional)
- `diff_test(matrix, metadata, group_col, group_a, group_b) -> results_df`
  - return columns: `feature_id`, `log2fc`, `pvalue`, `qvalue`

### `report.py`
- `render_decision_log(template_dict) -> str`
- `write_report(path, sections: dict[str,str])`

---

## 13) Quizzes
Quizzes are markdown-based (lightweight) with:
- multiple choice + short answers
- include answer key in HTML comments or separate `*-answers.md` (instructor-only optional)

Example quiz topics:
- what does high missingness imply?
- when is a replicate removed vs kept?
- why localization filtering matters in phospho?
- why proximity labeling ≠ direct binding?

---

## 14) Capstone
Provide:
- brief describing scenario + goals
- dataset with realistic issues
- rubric:
  - QC completeness
  - decision justification
  - correct control usage (pulldown/proximity)
  - sensible thresholds
  - clean final table + plots
Deliverable:
- rendered QC report + ranked candidates table.

---

## 15) Documentation requirements
### `README.md` must include
- course overview + intended audience
- “Start here” link to Pages site
- Binder link
- local setup instructions (conda)
- teaching notes (how to use in a classroom)

### `data/README.md`
- describe each dataset + planted issues (instructor note section)
- data provenance statement (“synthetic / anonymized / subset”)

---

## 16) CI / automation (GitHub Actions)
### `build-site.yml`
- install Quarto
- render site
- deploy to GitHub Pages

### `run-checks.yml`
- setup python
- install dependencies
- run minimal tests:
  - `python -c "import notebooks.utils.qc as qc"`
  - optional: execute notebooks with `papermill` (only if stable in CI)

---

## 17) “Claude Code: implement in this order”
1. Scaffold repo + Quarto config + sidebar.
2. Implement utils modules + one dataset + one notebook end-to-end (Core QC).
3. Add remaining datasets (small) + remaining notebooks.
4. Write concept pages + checklists (qmd).
5. Add quizzes + capstone.
6. Add Actions for Pages + checks.

---

## 18) Open questions for the human (ask while building; don’t block scaffolding)
1. **Data source formats:** What do your students most commonly have?
   - MaxQuant (`proteinGroups.txt`, `evidence.txt`), DIA-NN, Spectronaut, FragPipe, Proteome Discoverer?
2. **Preferred analysis depth:** Do you want this course to stop at QC + “go/no-go” decisions, or include full differential analysis + interpretation?
3. **Typical experimental designs:**
   - replicates per condition (n=?)
   - paired designs / time courses common?
4. **OTUBD/LotA specifics:** Are these usually *bait vs control* pull-downs with label-free quant?
   - Any standard controls you require students to use?
5. **Proximity labeling types:** Which do you teach most?
   - BioID, TurboID, APEX, miniTurbo?
6. **Student environment constraints:**
   - Can they use Binder/Codespaces, or must everything run locally?
   - Any institutional restrictions (no Docker, no external compute)?
7. **Your preferred “gold standard” QC thresholds:**
   - e.g., minimum IDs per run, acceptable missingness %, replicate correlation floor, localization probability cutoff.

> **Claude Code:** proceed with reasonable defaults if unanswered (document assumptions in README).

---

## 19) Defaults (use unless user answers otherwise)
- Input tables: generic matrices + metadata; optionally include a “MaxQuant-like” subset.
- Replicates: 3 per condition.
- Normalization taught: log2 transform + median normalization.
- Phospho localization cutoff demonstration: 0.75 and 0.9.
- Outlier flags: missingness > 30% OR replicate corr < 0.8 OR PCA extreme z-score > 3.

---

## 20) Definition of done (MVP)
- Site builds and deploys on GitHub Pages
- Binder launches and runs at least:
  - `lab-00-intro`
  - `lab-01-core-qc`
  - `lab-02-proteome`
- Each notebook produces a QC summary + a decision log
- At least 1 quiz + capstone brief included
