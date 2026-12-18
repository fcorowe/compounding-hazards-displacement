# Compounding weather-related hazards increase local displacement worldwide

Francisco Rowe, Carmen Cabrera, Emiliano Beltran, Matt Mason and Roman Hoffmann (2026). Preprint: arXiv (forthcoming). Version 1.0.0 of this repository is archived on Zenodo: [doi:10.5281/zenodo.25359527](https://doi.org/10.5281/zenodo.25359527). [Citation metadata](CITATION.cff)

**Note on use.** This repository accompanies a manuscript under peer review. If you are reviewing the manuscript, please follow the journal's policy on the use of AI tools and keep the materials confidential. Comments and questions are welcome via GitHub issues.

## About the study

We assessed to what extent weather-related disasters preceded by a nearby disaster of the same type displaced more people than isolated disasters. We analysed 354 million displacements from 15,800 weather-related disasters recorded by the Internal Displacement Monitoring Centre (IDMC) for 2008–2023. We distinguished spatial concentration, persistently high exposure in repeatedly affected places, from temporal sequencing, lingering effects of earlier disasters on unrecovered communities. Displacement was measured in two ways: total displacement, estimated by PPML, and typical displacement, estimated by OLS on log displacement. The [paper-to-code map](docs/paper-to-code-map.md) links each figure and supplementary section to its data files and scripts.

We varied the distance and time windows, tested how individual countries and large disasters influenced the estimates, and checked model convergence.

## What you can reproduce

The data and code in this repository reproduce all figures and tables reported in the manuscript and Supplementary Information. The original datasets are available from their respective providers under their individual terms of use: the disaster displacement records from IDMC's [Global Internal Displacement Database](https://www.internal-displacement.org/database/displacement-data), and the population, settlement, deprivation, healthcare access, education, drought and national data listed in the [source-specific data terms](LICENSE-data.md). We share the code used at every stage of the analysis, from geocoding the IDMC records to fitting the models, so that the analysis can be replicated from the original data.

You can redraw all six main and eight supplementary figures offline from the [figure inputs](data/figure-data/). The [principal estimates](results/tables/key-estimates.csv) report 52 displacement ratios with 95% confidence limits and P values, and the [paper-to-code map](docs/paper-to-code-map.md) names the file behind every supplementary table. To refit the models, obtain the original data and follow the [workflow](docs/inputs.md). [Code and data availability](docs/availability.md) gives further detail.

## Redraw all figures

Use R 4.4.2 with the packages in [renv.lock](renv.lock), an en_GB.UTF-8 locale, Cairo and Fontconfig. The [software notes](docs/software-versions.md) list the plotting subset. Obtain the static Regular and Bold OTF faces of **IBM Plex Sans** from [IBM Plex releases](https://github.com/IBM/plex/releases) under the SIL Open Font License. Enable both faces in your operating system and confirm that `fc-match "IBM Plex Sans"` and `fc-match "IBM Plex Sans:style=Bold"` select them.

From the repository root with the R library active, run

```sh
bash code/run-all.sh --figures-only
```

With no argument the same command draws all six main and eight supplementary figures. It reads the [figure inputs](data/figure-data/) and writes paired 300 dpi PNG and PDF files to [figures](figures/). Figure 1c uses a transparent image for the neighbour symbols. Its axes, annotations and legend are drawn in R. The command replaces existing figure files with the same names. Set `FIG_DIR` to choose another destination. Each input folder has a column guide.

## Inputs

The [workflow](docs/inputs.md) explains how to prepare the inputs from the original data, rebuild the samples, refit the models and recompute the summaries in a separate working copy. No command installs packages.

The models reported in the paper were fitted in R 4.3.3 with fixest 0.14.2, and we reproduced the main estimates in R 4.4.2 with fixest 0.13.2 and data.table 1.17.8. Footprint extraction used Python with rasterio 1.4.4 and GDAL 3.10.3. The [software notes](docs/software-versions.md) give the full list.

| Question | Start here |
|---|---|
| Which records enter each model? | [Sample definitions and denominators](data/analysis/README.md) |
| Which files produced the figures? | [Data register](data/provenance.csv) and [plotting scripts](code/05_figures/) |
| Where are the model estimates? | [Principal estimates](results/tables/key-estimates.csv), [all tables](results/tables/) and [convergence results](results/tables/convergence/) |
| Which files and scripts correspond to each figure and supplementary section? | [Paper-to-code map](docs/paper-to-code-map.md) |
| What can I reuse? | [MIT licence for code](LICENSE) and [source-specific data terms](LICENSE-data.md) |
