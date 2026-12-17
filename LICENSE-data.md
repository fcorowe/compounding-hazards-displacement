# Data attribution and reuse

The [MIT licence](LICENSE) covers the software only. The study uses several databases with different terms. Credit the original providers and the study, retain licence links and notices, and identify any further changes. No single licence applies to all data files.

## Displacement records

The Internal Displacement Monitoring Centre (IDMC), [Global Internal Displacement Database, Disasters](https://www.internal-displacement.org/database/displacement-data/), supplied the underlying 2008–2023 records. The authors geocoded reported places, allocated counts across locations, calculated exposures and combined records into national episodes. The [analysis summaries](data/analysis/) and [figure inputs](data/figure-data/) describe the resulting statistics and graphics. The underlying record tables are excluded.

- The study used the May 2024 extract. Obtain displacement records from IDMC under the terms applicable to your download.
- Record matching and date precision also draw on IDMC disaster and disaggregated workbooks retrieved on 30 October 2026. Their notices specify [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), which permits non-commercial sharing and adaptation with attribution and an indication of changes.
- The [IDMC disaster resource on HDX](https://data.humdata.org/dataset/idmc-internal-displacements-new-displacements-associated-with-disasters) used for matching was listed under [CC BY 3.0 IGO](https://creativecommons.org/licenses/by/3.0/igo/) on 30 October 2026. The [IDMC API](https://www.internal-displacement.org/database/api-documentation/) specifies [CC BY-NC-SA 3.0 IGO](https://creativecommons.org/licenses/by-nc-sa/3.0/igo/). Neither establishes the terms of the May 2024 workbook.

## Spatial and socioeconomic inputs

The raw grids, boundaries and provider panels are available from their respective providers. The table identifies the transformations used in this study. [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) permits sharing and adaptation with attribution. The [Open Database Licence 1.0](https://opendatacommons.org/licenses/odbl/1-0/) (ODbL) includes attribution, share-alike and access provisions for qualifying derivative databases.

| Source and use | Attribution and conditions |
|---|---|
| Population and age structure | WorldPop, University of Southampton, [Global1 archive](https://hub.worldpop.org/Global1_2000-2020), [global population mosaics](https://doi.org/10.5258/SOTON/WP00671) and age counts for 2010, 2015 and 2020. The authors calculated population totals and age shares within footprints. WorldPop generally specifies CC BY 4.0, with ODbL terms for products derived from OpenStreetMap or Microsoft building or road data. Check the individual product notice. |
| Relative deprivation | CIESIN, Columbia University, [Global Gridded Relative Deprivation Index v1](https://gis.earthdata.nasa.gov/portal/home/item.html?id=3924733a0e3a44c18e76a2fda9821f21), NASA SEDAC. Footprint summaries. CC BY 4.0. |
| Settlement classes | © European Union, European Commission, Joint Research Centre, [GHS-SMOD R2023A](https://human-settlement.emergency.copernicus.eu/GHSLhowToCite.php). Area shares derived from the settlement grid. CC BY 4.0. |
| Healthcare access | Weiss et al., Malaria Atlas Project, [motorised travel time to healthcare, 2019](https://developers.google.com/earth-engine/datasets/catalog/projects_malariaatlasproject_assets_accessibility_accessibility_to_healthcare_2019). Population-weighted transformations. CC BY 4.0. |
| Education | Global Data Lab, Radboud University, [Subnational Human Development Database](https://globaldatalab.org/shdi/), v10.2 with boundary version 6.7. The [terms](https://globaldatalab.org/termsofuse/) restrict use to the registered non-commercial research or education project and prohibit onward sharing of indicators. Obtain them directly from GDL. This package includes aggregate statistics and fitted relationships. It excludes event-level education index and schooling values. |
| Drought | Beguería et al. (2024), [SPEIbase v2.10](https://doi.org/10.20350/digitalCSIC/16497), DIGITAL.CSIC. Extracted SPEI values, threshold indicators and national shares. ODbL 1.0. |
| GDP per capita and government effectiveness | World Bank, [World Development Indicators](https://data.worldbank.org/indicator/NY.GDP.PCAP.PP.KD) and [Worldwide Governance Indicators](https://datacatalog.worldbank.org/search/dataset/0038026/worldwide-governance-indicators). Country-year controls. CC BY 4.0 subject to [dataset terms](https://www.worldbank.org/ext/en/legal/terms-conditions/datasets) and any indicator-specific third-party conditions. |
| Geocoding and administrative checks | © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright), via Nominatim, ODbL 1.0. See the [geocoding guideline](https://osmfoundation.org/wiki/Licence/Community_Guidelines/Geocoding_-_Guideline). [geoBoundaries](https://www.geoboundaries.org/), William & Mary, gbOpen. Retain each boundary’s attribution and check its specific licence, including CC BY or ODbL where applicable. |
| World outlines | [Natural Earth](https://www.naturalearthdata.com/about/terms-of-use/), public domain. Map geometry is supplied as WKT. |

For public use of a derivative database covered by the ODbL, follow sections 4.2–4.6, including the offer of the derivative database or its alterations. Assess substantial extraction and the distinction between a derivative database and a collection of independent databases before redistributing combined tables.

IBM Plex Sans is obtained separately under the [SIL Open Font License](https://github.com/IBM/plex/blob/master/LICENSE.txt).
