# Open the project and click Source. This script reads existing TIFFs only for plotting.
# NULL selects the newest timestamped simulation. Or supply a run directory,
# e.g. run_folder <- "Results/20261220_110030" or an absolute path.
run_folder <- NULL
show_last <- interactive()   # Also display the last readable raster in RStudio.

replot_geotiffs <- function(folder=NULL, preview=interactive()) {
  if (!requireNamespace("terra",quietly=TRUE)) stop('Run install.packages("terra") first.')
  if (is.null(folder)) {
    dirs <- list.dirs("Results",recursive=FALSE,full.names=TRUE)
    dirs <- dirs[grepl("^[0-9]{8}_[0-9]{6}$",basename(dirs))]
    if (!length(dirs)) stop("No timestamped runs. Open the project and run RUN_ME.R or specify run_folder.")
    folder <- tail(sort(dirs),1)
  }
  folder <- normalizePath(folder,mustWork=TRUE)
  message("Reading GeoTIFFs in ",folder)
  paths <- list.files(folder,pattern="^step_[0-9]+[.]tiff?$",recursive=TRUE,ignore.case=TRUE)
  paths <- paths[grepl("^(iteration_[0-9]+|means)/",paths)]
  expected <- numeric()
  it <- file.path(folder,"iterations.csv")
  if (file.exists(it)) {
    a <- read.csv(it)
    expected <- setNames(a$population,sprintf("iteration_%04d/step_%05d.tif",a$iteration,a$time))
  }
  mf <- file.path(folder,"means","results.csv")
  if (file.exists(mf)) {
    a <- read.csv(mf)
    expected <- c(expected,setNames(a$population,sprintf("means/step_%05d.tif",a$time)))
  }
  if (!length(paths)) stop("No step TIFFs in ",folder,". Enable geotiffs or source CONVERT_EXISTING.R.")
  paths <- sort(union(paths,names(expected)))
  settings <- file.path(folder,"settings.rds")
  L <- if (file.exists(settings)) readRDS(settings) else NULL
  grid <- NULL
  mask <- integer()
  if (!is.null(L)) {
    x <- L$landscape
    g <- attr(x,"grid")
    e <- if (is.null(g)) c(0,ncol(x),0,nrow(x))*L$parameters$cell_size else g$extent
    grid <- terra::rast(nrows=nrow(x),ncols=ncol(x),xmin=e[1],xmax=e[2],
                        ymin=e[3],ymax=e[4],crs=if (is.null(g)) "" else g$crs)
    if (!is.null(g)) mask <- g$missing
    rm(x,L)
  }
  out <- file.path(folder,paste0("Replots_",format(Sys.time(),"%Y%m%d_%H%M%S")))
  if (!dir.create(out)) stop("Cannot create a new output directory")
  draw <- function(z,e,label) {
    old <- par(mar=c(4,5,4,1.5),mgp=c(2.6,.7,0),las=1)
    on.exit(par(old))
    peak <- max(z,na.rm=TRUE)
    top <- max(1,log10(1+peak))
    pal <- hcl.colors(100,"Inferno",rev=TRUE)
    # TIFF row 1 is the north edge. Draw zero and NoData as distinct colors.
    idx <- matrix(1L,nrow(z),ncol(z))
    idx[is.na(z)] <- 0L
    pos <- which(z>0)
    idx[pos] <- 2L+floor(99*log10(1+z[pos])/top)
    plot.new()
    plot.window(xlim=e[1:2],ylim=e[3:4],asp=1,xaxs="i",yaxs="i")
    rect(e[1],e[3],e[2],e[4],col="white",border=NA)
    image(seq(e[1],e[2],length.out=ncol(z)+1),seq(e[3],e[4],length.out=nrow(z)+1),
          t(idx[nrow(z):1,,drop=FALSE]),zlim=c(0,101),
          col=c("white","#DFE7E9",pal),useRaster=TRUE,add=TRUE)
    axis(1,cex.axis=.8)
    axis(2,cex.axis=.8)
    box(col="#657478")
    title(main=label,line=2.2,cex.main=1.1)
    mtext(sprintf("Total %s     |     Peak %s     |     Occupied cells %s",
                  format(sum(z,na.rm=TRUE),big.mark=",",digits=8),format(peak,digits=7),
                  format(length(pos),big.mark=",")),side=3,line=.55,cex=.85)
    mtext("White = NoData    |    Grey = zero    |    Yellow to black = increasing counts (log scale per map)",
          side=1,line=2.5,cex=.75)
  }
  pdf_path <- file.path(out,"GeoTIFF_maps.pdf")
  pdf_id <- NULL
  close_pdf <- function() if (!is.null(pdf_id) && pdf_id %in% dev.list()) dev.off(pdf_id)
  on.exit(close_pdf(),add=TRUE)
  png_map <- function(path,z,e,label) {
    png(path,width=1800,height=1500,res=180)
    on.exit(dev.off())
    draw(z,e,label)
  }
  page <- 0L
  last <- NULL
  check <- function(rel) {
    f <- file.path(folder,rel)
    row <- data.frame(file=rel,page=NA_integer_,status="ERROR",grid="unchecked",
                      matrix="unchecked",csv_total="unchecked",total=NA_real_,detail="")
    tryCatch({
      if (!file.exists(f)) stop("Missing expected GeoTIFF")
      r <- terra::rast(f)
      if (terra::nlyr(r)!=1) stop("Expected one population band")
      z <- terra::as.matrix(r,wide=TRUE)
      if (all(is.na(z)) || any(is.infinite(z)) || any(z<0,na.rm=TRUE)) stop("Invalid population values")
      e <- as.vector(terra::ext(r))
      row$total <- sum(z,na.rm=TRUE)
      if (!is.null(grid)) {
        good <- terra::compareGeom(r,grid,crs=nzchar(terra::crs(grid)),stopOnError=FALSE) &&
                identical(which(is.na(z)),mask)
        row$grid <- if (good) "match" else "MISMATCH"
      }
      ref <- sub("[.][^.]+$",".rds",f)
      if (file.exists(ref)) {
        m <- readRDS(ref)
        if (!is.null(grid) && identical(dim(m),dim(z))) m[mask] <- NA_real_
        good <- identical(dim(m),dim(z)) && all(is.na(z)==is.na(m)) &&
                all(z[!is.na(z)]==m[!is.na(m)])
        row$matrix <- if (good) "match" else "MISMATCH"
      }
      if (rel %in% names(expected))
        row$csv_total <- if (isTRUE(all.equal(row$total,unname(expected[rel]),tolerance=1e-10))) "match" else "MISMATCH"
      label <- paste(dirname(rel)," / ",basename(rel))
      png_map(file.path(out,paste0(dirname(rel),"_",tools::file_path_sans_ext(basename(rel)),".png")),z,e,label)
      if (is.null(pdf_id)) {
        pdf(pdf_path,width=10,height=8.33,onefile=TRUE,useDingbats=FALSE)
        pdf_id <<- dev.cur()
      }
      dev.set(pdf_id)
      draw(z,e,label)
      page <<- page+1L
      row$page <- page
      last <<- f
      checks <- c(row$grid,row$matrix,row$csv_total)
      row$status <- if ("MISMATCH" %in% checks) "MISMATCH" else if ("unchecked" %in% checks) "PARTIAL" else "PASS"
      row
    },error=function(err) {
      row$detail <- conditionMessage(err)
      row
    })
  }
  report <- do.call(rbind,lapply(paths,check))
  close_pdf()
  pdf_id <- NULL
  write.csv(report,file.path(out,"GeoTIFF_checks.csv"),row.names=FALSE)
  print(table(report$status))
  message(page," rasters plotted. Output folder: ",normalizePath(out))
  if (any(report$status!="PASS")) warning("See GeoTIFF_checks.csv for incomplete checks or errors.")
  if (preview && !is.null(last)) {
    r <- terra::rast(last)
    draw(terra::as.matrix(r,wide=TRUE),as.vector(terra::ext(r)),paste(basename(dirname(last))," / ",basename(last)))
  }
  invisible(report)
}

if (exists("gm_run_directory",inherits=FALSE)) run_folder <- gm_run_directory
geotiff_checks <- replot_geotiffs(run_folder,show_last)
