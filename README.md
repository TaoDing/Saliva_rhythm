# Saliva_rhythm

**Salivary Microbiome Dynamics and Histatin 5**

Panel-level analysis and plotting code for a study of daily variation in the human oral microbiome and the relationship between histatin 5 (Hst5), bacterial growth, and virulence-associated phenotypes.

**Associated manuscript:** *Daily dynamics of the human oral microbiome are linked to histatin 5-mediated regulation of bacterial growth and virulence.*

## Mechanistic overview

![Working model linking daily salivary ecology, the Hst5–PorU interaction, bacterial growth support, and reduced virulence-associated outputs.](assets/saliva_hst5_poru_mechanism.png)

Hst5 supports bacterial growth under nutrient limitation while reducing virulence-associated outputs. The schematic distinguishes observed responses from proposed nutrient use and cargo competition; direct cleavage of Hst5 by PorU remains unresolved. Inflammatory effects are partly PorU-independent.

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
