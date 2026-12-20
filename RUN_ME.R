# Open GMBI_R.Rproj, edit this settings section, then click Source.
source("GMBI.R")
organism_file <- "Inputs/Ehrharta calycina.txt"
landscape_file <- "Inputs/Kings Park.csv"
quick_example <- TRUE     # FALSE uses all 14 time points from the original file
iterations <- 2
workers <- 1
seed <- 123
save_steps <- TRUE
geotiffs <- TRUE          # Install terra once with install.packages("terra")
replot <- TRUE             # Reopen the new TIFFs, validate them and save PNGs and a PDF
maps <- TRUE
mean_grids <- TRUE
output <- file.path("Results",format(Sys.time(),"%Y%m%d_%H%M%S"))

parameters <- read_organism(organism_file)
landscape <- read_landscape(landscape_file)
if (quick_example) parameters$max_time_steps <- 4
results <- run_gmbi(parameters,landscape,iterations,workers,seed,output,
                    save_steps,maps,mean_grids,geotiffs=geotiffs)
print(results)
message("Saved to ",normalizePath(output))

if (geotiffs && replot) {
  message("Replotting and checking this run's GeoTIFFs...")
  replot_env <- new.env(parent=environment())
  replot_env$gm_run_directory <- normalizePath(output)
  source("REPLOT_GEOTIFFS.R",local=replot_env)
  geotiff_checks <- replot_env$geotiff_checks
  rm(replot_env)
}
