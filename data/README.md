# Origin and scope

[Provenance](provenance.csv) records every published CSV under this directory, its producing script, input names, export date, rows and SHA-256. Input names without suffixes are Stage 1 R objects or tables. The [analysis dictionary](analysis/README.md) defines the record keys, model samples, units and missing values. Each figure directory documents its own exact inputs. The [results register](../results/provenance.csv) lists the estimate tables and their SHA-256 hashes.

IDMC GIDD supplied the May 2024 disaster records. The authors assigned precision, corrected coordinates, combined national reporting episodes, counted nearby disasters and measured local and national covariates. Later matched identifiers and date labels annotate the records without changing their dates. Review [source terms](../LICENSE-data.md) before reuse.

The final sample incorporates the approved location corrections. Figure 1 uses each plotted location, including the displacement allocation used for mapping. Figure 4 country estimates include empirical-Bayes shrinkage in the country supplement. Figure 5 includes the 200-point density strips as well as the fitted curves, so individual education observations are unnecessary for plotting. Use [the convergence tables](../results/tables/convergence/) for inference and the figure inputs to redraw the figure panels.
