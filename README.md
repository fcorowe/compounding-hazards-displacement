# Compounding weather-related hazards increase local displacement worldwide

Francisco Rowe, Carmen Cabrera, Emiliano Beltran, Matt Mason and Roman Hoffmann (2026). [Citation metadata](CITATION.cff)

**Request to reviewers**

We ask that only human reviewers assess the manuscript and this repository. Please do not use AI systems to conduct or assist with the review.

## About the study

We examine how reported internal displacement varies when a disaster follows another nearby disaster. The study covers 2008–2023. The [paper-to-code map](docs/paper-to-code-map.md) links each figure and supplementary section to its data files and scripts.

We varied the distance and time windows, tested how individual countries and large disasters influenced the estimates, and checked model convergence.

## What you can reproduce

This repository provides the analytical code, model estimates, supplementary results and figure preparation scripts accompanying the manuscript. The underlying datasets are available from their respective providers, subject to their terms of use. Instructions for preparing the analysis inputs are provided in the repository.

You can redraw all 14 figures offline from the [figure inputs](data/figure-data/). The [principal estimates](results/tables/key-estimates.csv) report 52 displacement ratios, confidence limits and P values. Refitting the models requires separately obtained disaster records, approved geocodes and study-specific extracts. See [code and data availability](docs/availability.md).

## Redraw all figures

Use R 4.4.2 with the packages in [renv.lock](renv.lock), an en_GB.UTF-8 locale, Cairo and Fontconfig. The [software notes](docs/software-versions.md) list the plotting subset. Obtain the static Regular and Bold OTF faces of **IBM Plex Sans** from [IBM Plex releases](https://github.com/IBM/plex/releases) under the SIL Open Font License. Enable both faces in your operating system and confirm that `fc-match "IBM Plex Sans"` and `fc-match "IBM Plex Sans:style=Bold"` select them.

From the repository root with the R library active, run

```sh
bash code/run-all.sh --figures-only
```

With no argument the same command draws all six main and eight supplementary figures. It reads the [figure inputs](data/figure-data/) and writes paired 300 dpi PNG and PDF files to [figures](figures/). Figure 1c uses a transparent image for the neighbour symbols. Its axes, annotations and legend are drawn in R. It replaces files with the same names. Set `FIG_DIR` to choose another destination. Each input folder has a column guide.

## Rebuild with restricted inputs

The [restricted workflow](docs/restricted-inputs.md) explains how to rebuild the samples, refit the models and recompute the summaries in a separate working copy. The public archive excludes the event, location and national episode tables. No command installs packages.

| Question | Start here |
|---|---|
| Which records enter each model? | [Sample definitions and denominators](data/analysis/README.md) |
| Which files produced the figures? | [Data register](data/provenance.csv) and [plotting scripts](code/05_figures/) |
| Where are the model estimates? | [Principal estimates](results/tables/key-estimates.csv), [all tables](results/tables/) and [convergence results](results/tables/convergence/) |
| Which files and scripts correspond to each figure and supplementary section? | [Paper-to-code map](docs/paper-to-code-map.md) |
| What can I reuse? | [MIT licence for code](LICENSE) and [source-specific data terms](LICENSE-data.md) |
