# GMBI in R

Open GMBI_R.Rproj in RStudio. Install terra once with install.packages("terra"). Open RUN_ME.R and click Source. This runs the simulation, writes GeoTIFFs, then reopens them to create PNGs, a multipage PDF and GeoTIFF_checks.csv. The console prints both output paths.

- Results/<timestamp>/ contains iteration folders, means and population summaries.
- Replots_<timestamp>/ inside that run contains the maps drawn from the TIFFs. PASS indicates that grid geometry, missing cells, RDS values and CSV totals matched. PARTIAL means a reference was unavailable. Check any MISMATCH or ERROR rows.
- The default runs two iterations for years 0–3. Set quick_example to FALSE for all 14 time points. Movement uses symmetric rounding and open boundaries. Individuals leaving the grid are lost.
- The Kings Park CSV uses local 10 m cells without a geographic CRS. For georeferenced output use a projected, single-band, square-cell GeoTIFF with suitability from 0 to 1. Match cell_size and distances to its linear units. Source and sentinel pairs use zero-based row and column coordinates from the upper left.
- SENSITIVITY.R runs a separate, optional sensitivity analysis.

Adapted from https://github.com/saamrenton/GMBI by David Savage and Michael Renton. See COPYING for the GPL license.
