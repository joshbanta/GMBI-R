# General Model of Biological Invasion | R port, 2026-12-20
# Based on saamrenton/GMBI, Copyright (C) 2012 David Savage and Michael Renton
# SPDX-License-Identifier: GPL-3.0-or-later. No warranty. See COPYING.
# Coordinates in organism files and parameter lists are zero-based (row, column).
# Input is restricted to literals, list repetition and simple arithmetic.

read_organism <- function(file) {
  p <- list()
  for (line in readLines(file, warn=FALSE)) {
    line <- trimws(sub("#.*$", "", line))
    if (!nzchar(line)) next
    key <- trimws(sub("=.*$", "", line))
    if (!grepl("^[A-Za-z_][A-Za-z_0-9]*$",key) || !grepl("=",line))
      stop("Bad parameter line: ",line)
    v <- trimws(sub("^[^=]*=", "", line))
    tokens <- trimws(strsplit(gsub("[][()]","",v),",",fixed=TRUE)[[1]])
    unquote <- function(x) gsub("^['\"]|['\"]$", "",x)
    if (key %in% c("desc","time_step","spatial_units","landscape_type")) {
      p[[key]] <- unquote(v)
    } else if (key=="acrit") {
      p[[key]] <- .gm_vector(v,TRUE)
    } else if (v!="None") {
      x <- if (key %in% c("isl","sentinels","landscape_size")) suppressWarnings(as.numeric(tokens)) else .gm_vector(v)
      if (any(!is.finite(x))) stop("Expected numeric literals for ",key)
      if (key %in% c("isl","sentinels")) {
        if (length(x)%%2) stop("Expected coordinate pairs for ",key)
        x <- matrix(x,ncol=2,byrow=TRUE)
      }
      p[[key]] <- x
    }
  }
  p
}

.gm_terra <- function() {
  if (!requireNamespace("terra",quietly=TRUE))
    stop('GeoTIFF support requires terra. Run install.packages("terra") once in the R console.')
}

# Store plain geometry and mask data, safe to serialize for parallel workers.
read_landscape <- function(file) {
  if (!tolower(tools::file_ext(file)) %in% c("tif","tiff"))
    return(as.matrix(read.csv(file,header=FALSE,colClasses="numeric",check.names=FALSE)))
  .gm_terra()
  r <- terra::rast(file)
  if (terra::nlyr(r)!=1 || terra::is.rotated(r)) stop("Use one north-up suitability band.")
  if (!isTRUE(all.equal(terra::res(r)[1],terra::res(r)[2])))
    stop("The model requires square cells.")
  if (terra::is.lonlat(r)) stop("Project the landscape to a suitable linear CRS with square cells first.")
  L <- terra::as.matrix(r,wide=TRUE)
  missing <- which(is.na(L))
  L[missing] <- 0
  attr(L,"grid") <- list(extent=as.vector(terra::ext(r)),crs=terra::crs(r),
                         missing=missing,resolution=unname(terra::res(r)[1]))
  L
}

.gm_grid <- function(L,p) {
  g <- attr(L,"grid")
  if (is.null(g)) {
    message("Local coordinates only. CSV/matrix has no geographic origin or CRS.")
    return(list(extent=c(0,ncol(L)*p$cell_size,0,nrow(L)*p$cell_size),
                crs="",missing=integer(),resolution=p$cell_size))
  }
  if (!isTRUE(all.equal(g$resolution,as.numeric(p$cell_size))))
    stop("Match cell_size to the input cell width (",g$resolution,") in the same linear units.")
  g
}

.gm_tiff <- function(z,g,path) {
  e <- g$extent
  r <- terra::rast(nrows=nrow(z),ncols=ncol(z),xmin=e[1],xmax=e[2],
                   ymin=e[3],ymax=e[4],crs=g$crs)
  if (!nzchar(g$crs)) terra::crs(r) <- ""
  z[g$missing] <- NA_real_
  # terra reads west to east within rows, while R stores matrices by column.
  terra::values(r) <- as.vector(t(z))
  names(r) <- "population"
  terra::writeRaster(r,path,datatype="FLT8S",overwrite=FALSE,
                     gdal=c("COMPRESS=DEFLATE","PREDICTOR=3","BIGTIFF=IF_SAFER"))
  invisible(path)
}

.gm_prepare <- function(p,L) {
  if (!is.matrix(L) || !is.numeric(L) || any(!is.finite(L)) ||
      any(L<0 | L>1) || !any(L>0)) stop("Use a numeric suitability matrix in [0,1] with some habitat")
  if (!is.null(attr(L,"grid"))) .gm_grid(L,p)
  n <- length(p$tsfls)
  if (!n || (!is.null(p$nls) && p$nls!=n)) stop("Check nls and tsfls")
  p$nls <- n
  for (key in c("davg","dconc","arad","d50","d99"))
    if (is.null(p[[key]])) p[[key]] <- numeric(n)
  if (is.null(p$acrit)) p$acrit <- rep("None",n)
  if (is.null(p$max_distance)) p$max_distance <- 0
  if (is.null(p$allee)) p$allee <- 0
  check <- function(key,len) {
    x <- p[[key]]
    if (!is.numeric(x) || !length(x) %in% len || any(!is.finite(x)) ||
        (key!="davg" && any(x<0))) stop("Check parameter ",key)
  }
  for (key in c("cell_size","max_time_steps","max_distance","allee")) check(key,1)
  for (key in c("tsfls","ips","rep","survivalR","survivalT","d50","d99",
                "arad","davg","dconc")) check(key,n)
  check("K",seq_len(n))
  if (p$cell_size<=0 || any(p$survivalR>1 | p$survivalT>1)) stop("Check cell size or survival")
  a <- c(p$tsfls,p$max_time_steps)
  if (any(a<1 | a!=floor(a))) stop("Durations must be positive integers")
  if (!all((p$d50==0 & p$d99==0) | (p$d50>0 & p$d99>p$d50)))
    stop("Each stage needs 0 < d50 < d99 or both zero")
  criteria <- c("max_suitability","min_suitability","max_population","min_population","random_neighbour")
  if (length(p$acrit)!=n || any(!p$acrit[p$arad>0] %in% criteria)) stop("Check active movement criteria")
  for (key in c("isl","sentinels")) {
    xy <- p[[key]]
    if (!length(xy) && key=="sentinels") xy <- matrix(numeric(),0,2)
    if (is.numeric(xy) && is.null(dim(xy)) && length(xy)==2) xy <- matrix(xy,1,2)
    if (!is.matrix(xy) || !is.numeric(xy) || ncol(xy)!=2 || any(!is.finite(xy)) ||
        any(xy<0 | xy!=floor(xy)) || any(xy[,1]>=nrow(L) | xy[,2]>=ncol(L)) ||
        (key=="isl" && !nrow(xy))) stop("Invalid zero-based row/column coordinates for ",key)
    p[[key]] <- xy
  }
  # Match convert_to_age_classes, including transition on the FIRST age.
  p$stage <- rep(seq_len(n),p$tsfls)
  p$ages <- length(p$stage)
  last <- cumsum(p$tsfls)
  p$first <- last-p$tsfls+1
  p$retain <- numeric(p$ages)
  p$retain[last] <- p$survivalR
  p$advance <- rep(1,p$ages)
  p$advance[p$first] <- p$survivalT
  p$fec <- p$rep[p$stage]
  p$cap <- p$K[pmin(p$stage,length(p$K))]
  p$source <- 1+p$isl[,1]+nrow(L)*p$isl[,2]
  if (any(p$source %in% attr(L,"grid")$missing)) stop("Source in NoData cell")
  p$watch <- 1+p$sentinels[,1]+nrow(L)*p$sentinels[,2]
  p$habitat <- sum(L>0)
  p
}

# Rows of X are occupied cells. Columns are age classes.
.gm_growth <- function(X,s,p) {
  mature <- rowSums(X[,p$fec>0,drop=FALSE])
  offspring <- as.vector(X %*% p$fec)*pmax(0,mature-p$allee)/pmax(1,mature)
  mu <- sweep(X,2,p$retain,"*")
  mu[,1] <- mu[,1]+offspring
  if (p$ages>1) mu[,-1] <- mu[,-1,drop=FALSE]+
    sweep(X[,-p$ages,drop=FALSE],2,p$advance[-p$ages],"*")
  K <- outer(s,p$cap)
  capped <- pmin(K,rpois(length(mu),mu))
  # The original constructs competition after expanding K and stores totals
  # in an integer array. Each life stage thus forms its own competition block.
  for (j in seq_len(p$nls)) {
    ix <- which(p$stage==j)
    x <- capped[,ix,drop=FALSE]
    total <- trunc(rowSums(x))
    den <- pmax(1,total)
    capped[,ix] <- round(total*((x/den)*pmin(K[,ix,drop=FALSE]/den,1)))
  }
  capped
}

# Vectorized Best-Fisher rejection sampling for von Mises directions (radians).
.gm_angle <- function(n,mu,k) {
  if (k==0) return(runif(n,0,2*pi))
  if (k<1e-5) {
    out <- numeric(n)
    ids <- seq_len(n)
    while (length(ids)) {
      th <- runif(length(ids),-pi,pi)
      ok <- log(runif(length(ids))) <= k*(cos(th)-1)
      out[ids[ok]] <- th[ok]
      ids <- ids[!ok]
    }
    return(out+mu)
  }
  if (k>1e8) stop("dconc exceeds supported precision")
  a <- 1+sqrt(1+4*k*k)
  b <- 2*k/(a+sqrt(2*a))
  r <- (1+b*b)/(2*b)
  out <- numeric(n)
  ids <- seq_len(n)
  while (length(ids)) {
    z <- cos(pi*runif(length(ids)))
    f <- (1+r*z)/(r+z)
    c0 <- k*(r-f)
    u <- runif(length(ids))
    ok <- u<c0*(2-c0) | log(c0/u)+1>=c0
    out[ids[ok]] <- acos(pmax(-1,pmin(1,f[ok])))
    ids <- ids[!ok]
  }
  mu+out*ifelse(runif(n)<0.5,-1,1)
}

.gm_target <- function(src,dr,dc,nr,nc) {
  i <- (src-1)%%nr+round(dr)
  j <- (src-1)%/%nr+round(dc)
  ok <- i>=0 & j>=0 & i<nr & j<nc
  list(index=1+i[ok]+nr*j[ok],lost=any(!ok))
}

.gm_move <- function(N,L,p,j) {
  nr <- nrow(L)
  nc <- ncol(L)
  lost <- FALSE
  if (p$d50[j]>0 && any(N>0)) {
    shape <- log(log(100)/log(2))/log(p$d99[j]/p$d50[j])
    scale <- (p$d50[j]/p$cell_size)*log(2)^(-1/shape)
    if (!is.finite(scale) || scale<=0) stop("Invalid Weibull scale")
    ids <- which(N>0)
    stay <- rbinom(length(ids),N[ids],pweibull(0.5,shape,scale))
    ends <- cumsum(N[ids]-stay)
    N[ids] <- stay
    # Conditional Weibull draws beyond half a cell, in bounded batches.
    start <- 0
    while (start<tail(ends,1)) {
      m <- min(50000,tail(ends,1)-start)
      src <- ids[findInterval(start+seq_len(m)-1,ends)+1L]
      radius <- scale*(rexp(m)+(0.5/scale)^shape)^(1/shape)
      ang <- .gm_angle(m,p$davg[j],p$dconc[j])
      to <- .gm_target(src,radius*cos(ang),radius*sin(ang),nr,nc)
      lost <- lost || to$lost
      N <- N+tabulate(to$index,nbins=length(N))
      start <- start+m
    }
  }
  if (p$arad[j]>0) {
    radius <- min(max(dim(L)),floor(p$arad[j]/p$cell_size))
    dest <- numeric(length(N))
    for (id in which(N>0)) {
      row <- (id-1)%%nr+1
      col <- (id-1)%/%nr+1
      ii <- seq(max(1,row-radius),min(nr,row+radius))
      jj <- seq(max(1,col-radius),min(nc,col+radius))
      nb <- as.vector(outer(ii,nr*(jj-1),"+"))
      nb <- nb[L[nb]>0]
      if (!length(nb)) nb <- id
      score <- switch(p$acrit[j],max_population=N[nb],min_population=-N[nb],
                      max_suitability=L[nb],min_suitability=-L[nb],
                      random_neighbour=rep(0,length(nb)))
      best <- nb[score==max(score)]
      dest[best] <- dest[best]+if (length(best)==1) N[id] else
        as.vector(rmultinom(1,N[id],rep(1,length(best))))
    }
    N <- dest
  }
  N[L==0] <- 0
  list(N=N,lost=lost)
}

.gm_stats <- function(N,L,p,t) {
  id <- which(N>0)
  far <- mid <- 0
  if (length(id)) {
    i <- (id-1)%%nrow(L)
    j <- (id-1)%/%nrow(L)
    d <- Inf
    for (u in seq_len(nrow(p$isl)))
      d <- pmin(d,(i-p$isl[u,1])^2+(j-p$isl[u,2])^2)
    k <- floor(length(id)/2)+1
    far <- sqrt(max(d))*p$cell_size
    mid <- sqrt(sort(d,partial=k)[k])*p$cell_size
  }
  ans <- c(time=t,infested=length(id)/p$habitat,max_distance=far,
           median_distance=mid,population=sum(N))
  if (length(p$watch)) ans <- c(ans,setNames(N[p$watch],paste0("sentinel_",seq_along(p$watch))))
  ans
}

.gm_map <- function(N,L,file,title) {
  z <- matrix(log10(1+N),nrow(L))
  z[L==0] <- NA_real_
  png(file,width=1000,height=850,res=120)
  on.exit(dev.off())
  par(mar=c(4,4,4,2))
  top <- max(1,max(z,na.rm=TRUE))
  image(seq_len(ncol(L))-1,seq_len(nrow(L))-1,t(z[nrow(L):1,,drop=FALSE]),
        col=c("#e0e9e5",hcl.colors(99,"Inferno",rev=TRUE)),zlim=c(0,top),
        xlab="Column",ylab="Row",main=title,yaxt="n",asp=1,useRaster=TRUE)
  y <- pretty(0:(nrow(L)-1))
  axis(2,at=nrow(L)-1-y,labels=y,las=1)
  mtext(sprintf("White = no habitat    |    Pale grey = empty or low    |    Darker = more individuals    |    Peak = %s",
                format(max(N),digits=5)),side=3,line=0.2,cex=.7)
}

.gm_one <- function(i,p,L,seed,folder=NULL,save_steps=FALSE,maps=FALSE) {
  set.seed(seed+i-1)
  X <- matrix(0,length(L),p$ages)
  X[p$source,p$first] <- rep(floor(p$ips/nrow(p$isl)),each=nrow(p$isl))
  stop_edge <- p$max_distance>0 && p$max_distance<max(dim(L))/2
  reason <- "horizon"
  out <- vector("list",p$max_time_steps)
  if (!is.null(folder)) {
    path <- file.path(folder,sprintf("iteration_%04d",i))
    dir.create(path,recursive=TRUE,showWarnings=FALSE)
  }
  for (t in seq_len(p$max_time_steps)-1) {
    lost <- FALSE
    if (t>0) {
      ids <- which(N>0)
      if (length(ids)) X[ids,] <- .gm_growth(X[ids,,drop=FALSE],L[ids],p)
      for (j in seq_len(p$nls)) {
        age <- p$first[j]
        moved <- .gm_move(X[,age],L,p,j)
        X[,age] <- moved$N
        lost <- lost || moved$lost
      }
    }
    N <- rowSums(X)
    out[[t+1]] <- .gm_stats(N,L,p,t)
    if (!is.null(folder)) {
      base <- file.path(path,sprintf("step_%05d",t))
      if (save_steps) saveRDS(matrix(N,nrow(L)),paste0(base,".rds"))
      if (!is.null(p$tiff_grid)) .gm_tiff(matrix(N,nrow(L)),p$tiff_grid,paste0(base,".tif"))
      if (maps) .gm_map(N,L,paste0(base,".png"),paste("Iteration",i," |  Time",t))
    }
    if (t>0 && (!any(N>0) || (lost && stop_edge))) {
      reason <- if (any(N>0)) "boundary" else "extinction"
      break
    }
  }
  s <- as.data.frame(do.call(rbind,out[seq_len(t+1)]))
  if (!is.null(folder)) {
    write.csv(s,file.path(path,"results.csv"),row.names=FALSE)
    write.table(matrix(N,nrow(L)),file.path(path,"final.csv"),sep=",",row.names=FALSE,col.names=FALSE)
  }
  data.frame(iteration=i,s,stop_reason=reason)
}

.gm_workers <- function(workers) {
  if (workers==1) return(NULL)
  cl <- parallel::makePSOCKcluster(workers)
  env <- environment(.gm_workers)
  parallel::clusterExport(cl,ls(env,pattern="^\\.gm_",all.names=TRUE),envir=env)
  cl
}

.gm_runs <- function(p,L,iterations,seed,cl,folder=NULL,save_steps=FALSE,maps=FALSE) {
  if (iterations<1 || iterations!=floor(iterations) || seed<0 || seed!=floor(seed) ||
      seed+iterations-1>.Machine$integer.max) stop("Check iterations and random seed")
  ids <- seq_len(iterations)
  z <- if (is.null(cl)) lapply(ids,.gm_one,p,L,seed,folder,save_steps,maps) else
    parallel::parLapply(cl,ids,.gm_one,p,L,seed,folder,save_steps,maps)
  do.call(rbind,z)
}

# Write each run to a fresh directory. Calculate mean grids one step at a time.
run_gmbi <- function(parameters,landscape,iterations=1,workers=1,seed=123,
                     output=NULL,save_steps=FALSE,maps=FALSE,mean_grids=FALSE,
                     geotiffs=FALSE) {
  p <- .gm_prepare(parameters,landscape)
  if (geotiffs) {
    .gm_terra()
    p$tiff_grid <- .gm_grid(landscape,p)
  }
  if (workers<1 || workers!=floor(workers)) stop("workers must be a positive integer")
  if (is.null(output) && (save_steps || maps || mean_grids || geotiffs)) stop("Set an output folder")
  if (!is.null(output)) {
    if (file.exists(output) || !dir.create(output,recursive=TRUE)) stop("Choose a new output folder")
    output <- normalizePath(output)
    saveRDS(list(parameters=parameters,landscape=landscape,iterations=iterations,
                 seed=seed,boundary="open",R=R.version.string),file.path(output,"settings.rds"))
  }
  cl <- .gm_workers(min(workers,iterations))
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl))
  z <- .gm_runs(p,landscape,iterations,seed,cl,output,save_steps || mean_grids,maps)
  if (!is.null(output)) {
    write.csv(z,file.path(output,"iterations.csv"),row.names=FALSE)
    if (mean_grids) {
      dest <- file.path(output,"means")
      dir.create(dest)
      rows <- vector("list",p$max_time_steps)
      for (t in seq_len(p$max_time_steps)-1) {
        name <- sprintf("step_%05d",t)
        files <- file.path(output,sprintf("iteration_%04d",seq_len(iterations)),paste0(name,".rds"))
        m <- matrix(0,nrow(landscape),ncol(landscape))
        for (file in files[file.exists(files)]) {
          m <- m+readRDS(file)/iterations
          if (!save_steps) unlink(file)
        }
        if (save_steps) saveRDS(m,file.path(dest,paste0(name,".rds")))
        if (geotiffs) .gm_tiff(m,p$tiff_grid,file.path(dest,paste0(name,".tif")))
        if (maps) .gm_map(m,landscape,file.path(dest,paste0(name,".png")),paste("Mean population | Time",t))
        rows[[t+1]] <- .gm_stats(m,landscape,p,t)
      }
      write.csv(do.call(rbind,rows),file.path(dest,"results.csv"),row.names=FALSE)
    }
  }
  z
}

# Morris elementary effects. The design table uses one-based R indices.
# Each trajectory uses the same seeds across points to reduce simulation noise.
gm_sensitivity <- function(parameters,landscape,bounds,trajectories=5,iterations=3,
                           levels=6,jump=2,workers=1,seed=123,
                           design=c("oat","simplex")) {
  design <- match.arg(design)
  if (!is.data.frame(bounds) || !all(c("key","index","low","high") %in% names(bounds)) ||
      !nrow(bounds)) stop("Supply key, index, low and high in a data frame")
  if (any(!is.finite(c(bounds$low,bounds$high))) || any(bounds$high<=bounds$low))
    stop("Use finite, increasing bounds")
  counts <- c(trajectories,iterations,levels,jump,workers)
  if (any(counts<1 | counts!=floor(counts)) || jump>=levels) stop("Check design settings")
  d <- nrow(bounds)
  keys <- as.character(bounds$key)
  labels <- paste0(keys,"_",bounds$index)
  if (anyDuplicated(labels)) stop("Repeated parameter")
  for (j in seq_len(d)) {
    if (!keys[j] %in% c("K","ips","rep","survivalT","survivalR","d50","d99","davg",
                        "dconc","arad","allee","cell_size") ||
        !bounds$index[j] %in% seq_along(parameters[[keys[j]]])) stop("Invalid parameter ",labels[j])
  }
  cl <- .gm_workers(min(iterations,workers))
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl))
  points <- effects <- runs <- list()
  for (b in seq_len(trajectories)) {
    set.seed(seed+b-1)
    if (design=="oat") {
      X <- matrix(0,d+1,d)
      sign <- sample(c(-1,1),d,replace=TRUE)
      X[1,] <- sample.int(levels-jump,d,replace=TRUE)-1+(sign<0)*jump
      order <- sample.int(d)
      for (h in seq_len(d)) {
        X[h+1,] <- X[h,]
        j <- order[h]
        X[h+1,j] <- X[h,j]+sign[j]*jump
      }
      X <- X/(levels-1)
    } else {
      # Vertices of a randomly oriented regular simplex inside the unit cube.
      basis <- qr.Q(qr(contr.helmert(d+1)))
      X <- basis %*% qr.Q(qr(matrix(rnorm(d*d),d,d))) * (jump/(levels-1))/sqrt(2)
      X <- sweep(X,2,apply(X,2,min),"-")
      X <- sweep(X,2,runif(d,0,pmax(0,1-apply(X,2,max))),"+")
    }
    actual <- sweep(sweep(X,2,bounds$high-bounds$low,"*"),2,bounds$low,"+")
    colnames(actual) <- labels
    Y <- list()
    for (h in seq_len(d+1)) {
      q <- parameters
      for (j in seq_len(d)) q[[keys[j]]][bounds$index[j]] <- actual[h,j]
      z <- .gm_runs(.gm_prepare(q,landscape),landscape,iterations,
                    seed+(b-1)*iterations,cl)
      if (any(z$stop_reason=="boundary")) stop("Boundary stop before common endpoint. Set max_distance to 0.")
      final <- z[!duplicated(z$iteration,fromLast=TRUE),]
      Y[[h]] <- colMeans(final[,setdiff(names(z),c("iteration","time","stop_reason")),drop=FALSE])
      runs[[length(runs)+1]] <- data.frame(trajectory=b,point=h,z)
    }
    Y <- do.call(rbind,Y)
    points[[b]] <- data.frame(trajectory=b,point=seq_len(d+1),actual,Y)
    E <- solve(X[-1,,drop=FALSE]-X[-(d+1),,drop=FALSE],
               Y[-1,,drop=FALSE]-Y[-(d+1),,drop=FALSE])
    effects[[b]] <- data.frame(trajectory=b,parameter=rep(labels,ncol(Y)),
                               metric=rep(colnames(Y),each=d),effect=as.vector(E))
  }
  ee <- do.call(rbind,effects)
  summary <- do.call(rbind,lapply(split(ee,list(ee$parameter,ee$metric)),function(e)
    data.frame(parameter=e$parameter[1],metric=e$metric[1],mu=mean(e$effect),
               mu_star=mean(abs(e$effect)),sigma=sd(e$effect))))
  rownames(summary) <- NULL
  list(summary=summary,effects=ee,points=do.call(rbind,points),runs=do.call(rbind,runs))
}

# Parse the small numeric and list-expression subset in the GitHub examples.
# Walk a restricted syntax tree without calling eval() on input.
.gm_number <- function(v) {
  walk <- function(x) {
    if (is.numeric(x) && length(x)==1 && is.finite(x)) return(x)
    if (identical(x,quote(np.pi))) return(pi)
    if (!is.call(x) || !is.symbol(x[[1]])) stop("Expected arithmetic: ",v)
    op <- as.character(x[[1]])
    if (length(x)==2 && op %in% c("(","-","+")) {
      value <- walk(x[[2]])
      return(if (op=="-") -value else value)
    }
    if (length(x)!=3 || !op %in% c("+","-","*","/")) stop("Unsupported arithmetic: ",v)
    a <- walk(x[[2]])
    b <- walk(x[[3]])
    switch(op,"+"=a+b,"-"=a-b,"*"=a*b,"/"=a/b)
  }
  e <- parse(text=v,keep.source=FALSE)
  if (length(e)!=1) stop("Expected a single value")
  result <- walk(e[[1]])
  if (!is.finite(result)) stop("Nonfinite value")
  result
}

.gm_vector <- function(v,strings=FALSE) {
  chunks <- strsplit(v,"\\s*\\+\\s*(?=\\[)",perl=TRUE)[[1]]
  unlist(lapply(chunks,function(x) {
    times <- 1
    if (startsWith(x,"[")) {
      if (!grepl("^[[][^]]*[]](\\s*\\*\\s*.+)?$",x)) stop("Unsupported list: ",x)
      tail <- trimws(sub("^[^]]*]","",x))
      if (nzchar(tail)) times <- .gm_number(sub("^\\*\\s*","",tail))
      x <- sub("].*$","",substring(x,2))
    }
    if (times<0 || times!=floor(times) || times>100000) stop("Invalid repeat count")
    tokens <- trimws(strsplit(x,",",fixed=TRUE)[[1]])
    vals <- if (strings) gsub("^['\"]|['\"]$","",tokens) else
      vapply(tokens,.gm_number,numeric(1),USE.NAMES=FALSE)
    rep(vals,times)
  }),use.names=FALSE)
}
