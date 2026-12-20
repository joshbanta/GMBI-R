source("GMBI.R")
p <- read_organism("Inputs/Ehrharta calycina.txt")
L <- read_landscape("Inputs/Kings Park.csv")
# Short demonstration. Increase time points, trajectories and iterations for research.
p$max_time_steps <- 4
bounds <- data.frame(key=c("rep","survivalT","d50"), index=c(3,1,1),
                     low=c(3000,0.45,3),high=c(5000,0.75,5))
answer <- gm_sensitivity(p,L,bounds,trajectories=3,iterations=2,workers=1,seed=123)
folder <- file.path("Results",paste0("Sensitivity_",format(Sys.time(),"%Y%m%d_%H%M%S")))
if (!dir.create(folder,recursive=TRUE)) stop("Choose a new folder")
for (name in names(answer)) write.csv(answer[[name]],file.path(folder,paste0(name,".csv")),row.names=FALSE)
print(answer$summary)
message("Saved to ",normalizePath(folder))
