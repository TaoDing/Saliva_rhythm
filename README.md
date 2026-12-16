# Saliva_rhythm

**Salivary Microbiome Dynamics and Histatin 5**

Panel-level analysis and plotting code for a study of daily variation in the human oral microbiome and the relationship between histatin 5 (Hst5), bacterial growth, and virulence-associated phenotypes.

**Associated manuscript:** *Daily dynamics of the human oral microbiome are linked to histatin 5-mediated regulation of bacterial growth and virulence.*

## Research overview

The study combines longitudinal salivary microbiome profiling with experiments investigating the host-derived peptide Hst5. Community analyses include 16S rRNA gene sequencing, bacterial-load qPCR, shotgun metagenomics, and metabolic profiling. Experimental analyses examine Hst5 degradation, bacterial growth and biofilm formation, transcriptomic responses, extracellular proteolysis, host inflammatory responses, and Hst5–PorU binding.

The code is organized around the five main manuscript figures. Each Figure has one directory, with a separate code file for every panel.

| Figure | Research focus | Panel files |
|---|---|---|
| [Figure 1](Figure1/) | Daily community dynamics, diversity, bacterial load, and species rhythmicity | 1a–1g |
| [Figure 2](Figure2/) | Temporal community groups and amino acid metabolism | 2a–2i |
| [Figure 3](Figure3/) | Peptidase profiles, Hst5 processing, bacterial growth, and biofilm formation | 3a–3k |
| [Figure 4](Figure4/) | Transcriptomics, T9SS-associated functions, biochemical assays, inflammatory responses, and SPR | 4a–4i |
| [Figure 5](Figure5/) | Hst5 processing and phenotypic responses in wild-type and porU-deficient *P. gingivalis* | 5a–5f |

## Repository structure

```text
.
├── Figure1/                 # panel_1a.py, panel_1b.R, ...
├── Figure2/                 # panel_2a.py, panel_2b.R, ...
├── Figure3/                 # panel_3a.js, panel_3b.py, ...
├── Figure4/                 # panel_4a.py, panel_4b.R, ...
├── Figure5/                 # panel_5a.py, panel_5b.R, ...
├── shared/                  # Required plotting and analysis helpers
├── run_panel.py             # Panel selection, input staging, and execution
├── manifest.json            # Input mappings, dependencies, and source provenance
├── panel_index.tsv          # Complete panel index and availability notes
├── validation_report.json   # Recorded validation results
└── outputs/                 # Generated run folders, when present
```

The [panel index](panel_index.tsv) lists all 42 panel files. The [manifest](manifest.json) records the corresponding original scripts, input locations, file checksums, dependencies, and expected outputs. Filenames, comments, documentation, and command-line messages are in English. Original worksheet and source-file identifiers are retained where required to read the data correctly.

## Getting started

Run the following commands from the directory containing `run_panel.py`.

### 1. Prepare the environment

The validated environment used **Python 3.12.14** and **R 4.4.1**. These are tested versions, not a claim of compatibility with every other version.

| Component | Requirements |
|---|---|
| Python | Packages used across panels include `numpy`, `openpyxl`, and `reportlab` |
| R | Panel-specific packages include `ggplot2`, `dplyr`, `tidyr`, `patchwork`, `vegan`, `lme4`, `readxl`, `DESeq2`, and `rhdf5`; see the manifest for the full list |
| Hst5 chemical structure, panel 3e | Python package `rdkit` |
| Workflow schematic, panel 3a | Node.js and the `sharp` package |
| Vector schematics | Some scripts use macOS Arial font files at their original system paths |

Install the dependencies required by the selected panel in your preferred environment. `Rscript` and, where needed, `node` should be available on `PATH`; alternative executable paths can be supplied with `--rscript` and `--node`. Dependencies are checked but are not installed automatically.

### 2. Locate the source data

The workflow reads inputs from the original project. A standalone copy of the panel code is **not a complete input dataset**. Provide the project containing the source files registered in `manifest.json`.

Replace `/path/to/source-project` below with that project directory. When the code remains in its original manuscript-directory layout, the runner defaults to the project root two levels above this directory.

### 3. Select and run a panel

```sh
# List panel identifiers and source availability.
python3 run_panel.py --list

# Check the inputs, syntax, and dependencies for panel 5e.
python3 run_panel.py --check 5e --project-root "/path/to/source-project"

# Generate the IL1B panel for wild-type and porU-deficient bacteria.
python3 run_panel.py --run 5e --project-root "/path/to/source-project"
```

Replace `5e` with another panel identifier, such as `1b`, `3i`, or `4c`. Use `python3 run_panel.py --help` to inspect all options. A full availability check is available through `--check` without a panel identifier; it also reports entries whose sources are missing.

Use the runner rather than executing panel files directly from a Figure directory. It prepares the relative paths and shared helpers expected by each script.

## Outputs

Each execution creates a new run directory:

```text
outputs/<timestamp>_<panel>_<run-id>/
├── workspace/       # Copies of the selected code and required inputs
├── panel_output/    # Collected assets for the requested panel
├── run_record.json  # Execution status and provenance
└── *.log            # Script output and diagnostic messages
```

Available formats depend on the panel and include PDF, SVG, PNG, and original image assets. Some analyses also generate tables, statistical results, or supporting diagnostics inside the workspace. Panels containing multiple charts, such as the SPR panel, can produce more than one asset.

Execution operates on copied inputs and leaves the original analysis directories unchanged.

## Code and data coverage

The 42 panel files have different levels of source availability:

| Coverage | Panels | Meaning |
|---|---|---|
| Located plotting code | 26 | Code has been located and organized; manuscript-specific layout or parameter differences may remain |
| Related plotting version | 3: 2c, 4e, 4h | Available code does not fully match the final manuscript panel |
| Original image export | 1: 3h | Exports available gel images without altering pixels or reconstructing the final montage |
| Missing-source notice | 12 | Explicit notice files identify unavailable plotting code or original images; they do not generate substitute results |

For panel 2c, the available LEfSe selection differs from the final displayed subset. Panel 4e's located heat-map code draws 24 genes, whereas the manuscript displays 17. Panel 4h provides related molecular-image assembly code rather than the complete manuscript schematic.

Some retained analysis settings also differ from manuscript legends, including PCoA ellipse levels, differential-expression thresholds, and error-bar definitions. Panel-specific details are recorded in `panel_index.tsv` and `manifest.json`. Final Illustrator assembly is not reproduced automatically.

## Validation

The current panel-based edition was checked against the available local source files:

- All **42 panel files and 4 shared helpers** passed syntax checks.
- **20 selected panel entries** executed successfully.
- **28 data and statistical comparisons** passed, covering fitted trends, expression and enrichment results, heat-map values, and Figure 5 measurements and tests.
- Original manuscript files, figures, registered inputs, and analysis scripts remained unchanged.

Detailed results are available in [validation_report.json](validation_report.json). These are recorded checks from the local source project; the referenced run folders and source datasets are not included in this code repository. Execution was not tested for every panel, and RDKit was absent from the checked Python environment. Successful checks establish the stated code and data comparisons; they do not establish exact reproduction of every finished manuscript figure.
