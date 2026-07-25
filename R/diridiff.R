




#' Simulation of a diffusion with Dirichlet invariant distribution
#'
#' @param dimension Number of components of the process.
#' @param theta Time scale parameter.
#' @param alpha Dirichlet distribution parameter vector.
#' @param trange Time range; range of time values for the simulation.
#' @param dt Simulation time interval.
#' @param n Number of simulation time points.
#' @param start Starting value of the simulation.
#' @param bm Brownian motion object for the simulation, as created by
#' \code{bmMaker}. If not provided, it is created, using \code{dt} and 
#' \code{trange}.
#' @param implicit A value between 0 and 1. 0 corresponds to the standard,
#' explicit Euler-Maruyama method. 1 corresponds to implicit Euler-Maruyama.
#' Values in between provide a weighted average between the two methods. 
#'
#' @return An object of class \code{diridiff}, a function that takes a 
#' numeric vector \code{t} and evaluates the Brownian motion at each of its
#' values, returning a matrix with as many rows as the length of \code{t} and
#' \code{dimension} columns. The object has the following attributes:
#' \code{n}, the number of values at which the Brownian motion was simulated
#' (for values of \code{t} in between, a linear interpolation is provided),
#' \code{dimension}, \code{dt}, and \code{trange}.
#' 
#' @export
#'
#' @examples
#' X = diridiff()
#' 
diridiff = function(dimension = 3,
                    theta = 1,
                    alpha = NULL,
                    trange = 0:1,
                    dt = 1e-2,
                    n = NULL,
                    start = NULL,
                    bm = NULL,
                    implicit = 0,
#                    corr = NULL, # to be implemented in the future
                    returnBm = FALSE,
                    trackBoundaryHits = FALSE){
  
  stopifnot(!is.null(dimension) || !is.null(alpha))
  
  if (is.null(n) || !is.null(dt)) n = round(diff(trange)/dt)
  else dt = diff(trange)/n
  
  if (is.null(alpha)) {alpha = rep(1,dimension)}
  else {dimension = length(alpha)}
  
  alphazero = sum(alpha)
  
  mu = alpha/alphazero
  
  if (is.null(bm)) bm = bmMaker(
    dimension = dimension,
    trange = trange,
    dt = dt
  )
  else{
    stopifnot(attributes(bm)$dimension == dimension,attributes(bm)$trange == trange)
  }
  
  # if (is.null(corr)){
  #   corrSqrt = diag(1,dimension)
  # }
  # else{
  #   stopifnot(mean(dim(corr) == dimension))
  #   e = eigen(corr,symmetric = TRUE)
  #   stopifnot(min(e$val)>=0)
  #   corrSqrt = e$vec%*%diag(sqrt(e$val))
  # }
  
  if (is.null(start)) start = mu
  
  if (trackBoundaryHits) bhits = numeric(0)
  
  X = matrix(0,n,dimension)
  
  dW = diff(bm,dt = dt)
  
  X[1,] = start
  
  # Pre-compute quantities that do not change during the iteration:
  
  diffconstant = sqrt(2*theta/alphazero)
  muThetadt = mu*theta*dt
  oneMinusThetaOneMinusImplicitdt = 1-theta*(1-implicit)*dt
  oneOveronePlusThetaImplicitdt = 1/(1+theta*implicit*dt)
  
  for (i in 2:n){
    
    x = X[i-1,]
    
#    xx = ifelse(x>=0,x^(1/2),0)
    xx = sqrt(pmax(x,0))
    
#    S = sqrt(2*theta/alphazero)*diag(xx)%*%(diag(dimension)-(xx%*%t(xx)))%*%corrSqrt
    ### This formulation avoids forming the matrices
    S = diffconstant*xx*(dW[i-1,]-xx*crossprod(xx,dW[i-1,])[,])
    
#    x = x - theta*(x - mu)*dt + S%*%dW[i-1,]
    
#    x = x*(1-theta*(1-implicit)*dt) + mu*theta*dt + S%*%dW[i-1,]

#    x = x*(1-theta*(1-implicit)*dt) + muThetadt + S
    
    x = x*oneMinusThetaOneMinusImplicitdt + muThetadt + S
    
    x = x*oneOveronePlusThetaImplicitdt
    
    if (trackBoundaryHits && min(x)<0){bhits = append(bhits,i*dt)}
    
    x = abs(x)   ### this corresponds to reflecting boundaries
    
    x = x/sum(x)  ### this re-scaling in needed due to the reflecting 
                  ### boundary step above
    
    X[i,] = t(x)
    
  }
  
  t = seq(trange[1],trange[2],length.out=n)
  
  # result = list(Xt=X,t=t)
  
  result = matapproxfun(t,X)
  
  attributes(result) = list(n = n,
                            dimension = dimension,
                            dt = dt,
                            trange = trange)
  
  if (returnBm) attributes(result)[["bm"]] = bm
  if (trackBoundaryHits) attributes(result)[["bhits"]] = bhits
  
  class(result) = c("diridiff","function")
  
  return(result)
  
}




#' Plotting three-component runs using barycentric coordinates
#'
#' @param X An object of class \code{diridiff}, with \code{dimension} 3. 
#' Alternatively, a matrix with 3 columns.
#' @param ... Parameters passed to \code{plot}, like \code{lty} or \code{col}.
#'
#' @return The projected coordinates, invisibly.
#'
#' @export
#'
#' @examples
#' X = diridiff()
#' trianglePlot(X)
trianglePlot = function(X,maxPoints=1e3,type="l",...){
  
  if ("diridiff" %in% class(X)){
    stopifnot(attributes(X)$dimension==3)
  
  
    n = attributes(X)$n
    trange = attributes(X)$trange
 
    plottingTimes = seq(trange[1],trange[2],length.out = min(n,maxPoints))
  
    x = X(plottingTimes)
  }else{
    if (is.matrix(X)){
      stopifnot(ncol(X)==3,all(round(rowSums(X),12)==1),all(X>=0))
      x = X
    }else{
      stop("X must be an object of class diridiff or a matrix")
    }
  }
  
  
  tri.points.x = c(0,1,1/2)       # Corners of the triangle
  tri.points.y = c(0,0,sqrt(3)/2) #
  
  tri.coord = x%*%cbind(tri.points.x,tri.points.y)
  plot(tri.coord,
       xlim=0:1,ylim=c(0,sqrt(3)/2),
       type=type,xaxt="n",yaxt="n",ylab="",xlab="",bty="n",
       asp=1,
       ...)
  polygon(tri.points.x,tri.points.y)
  
  return(invisible(tri.coord))
  
}



#' Adding points to a plot of three-component runs using barycentric coordinates
#'
#' @param X An object of class \code{diridiff}, with \code{dimension} 3. 
#' Alternatively, a matrix with 3 columns.
#' @param ... Parameters passed to \code{points}, like \code{lty} or \code{col}.
#'
#' @return The projected coordinates, invisibly.
#'
#' @export
#'
#' @examples
#' X = diridiff()
#' trianglePlot(X)
#' Y = diridiff()
#' trianglePoints(Y)
trianglePoints = function(X,maxPoints=1e3,type="l",...){
  
  if ("diridiff" %in% class(X)){
    stopifnot(attributes(X)$dimension==3)
    
    
    n = attributes(X)$n
    trange = attributes(X)$trange
    
    plottingTimes = seq(trange[1],trange[2],length.out = min(n,maxPoints))
    
    x = X(plottingTimes)
  }else{
    if (is.matrix(X)){
      stopifnot(ncol(X)==3,all(round(rowSums(X),12)==1),all(X>=0))
      x = X
    }else{
      stop("X must be an object of class diridiff or a matrix")
    }
  }
  
  
  tri.points.x = c(0,1,1/2)       # Corners of the triangle
  tri.points.y = c(0,0,sqrt(3)/2) #
  
  tri.coord = x%*%cbind(tri.points.x,tri.points.y)
  points(tri.coord,type=type,...)

  return(invisible(tri.coord))
  
}



#' Plot run as parallel bands
#'
#' @param X An object of class \code{diridiff}. Alternatively, a matrix.
#' @param xlab,ylab These are passed to \code{plot}. By default their values
#' are "t" and "Proportions".
#' @param trange Range of t values to use for the plot. By default, the \code{trange}
#' attribute of \code{X} is used, if it is an object of class \code{diridiff},
#' or (0,1) if \code{X} is a matrix. If \code{X} is an object of class
#' \code{diridiff} and \code{trange} is provided, the intersection of the ranges
#' is used for the plot.
#' @param ... Parameters passed to \code{plot}, like \code{lty}. Some parameter
#' choices may cause conflict with hard-coded choices.
#'
#' @return \code{NULL}. Creates a plot in which the components of the process
#' are represented by parallel color bands of varying width. The time resolution
#' \code{dt} of \code{X} is used, unless it is too fine, in which case an
#' automatic subsampling is performed.
#' 
#' @export
#'
#' @examples
#' X = diridiff(dimension=3)
#' flagPlot(X)
#' X = diridiff(dimension=5)
#' flagPlot(X)
flagPlot = function(X,colors=NULL,xlab="t",ylab="Proportions",trange=NULL,...){
  
  if (is.null(colors)) colors=palette.colors(palette = "R4")[-1] # Leave black out

  if ("diridiff" %in% class(X)){
    n = attributes(X)$n
    if(is.null(trange)){
      trange = attributes(X)$trange
    }else{
      trange[1] = max(trange[1],attributes(X)$trange[1])
      trange[2] = min(trange[2],attributes(X)$trange[2])
      if (trange[1] >= trange[2]) {stop("The provided trange does not overlap X's trange")}
    }
  }else{
    if(is.matrix(X)){
      n = nrow(X)
      if (is.null(trange)){trange=0:1}
    }else{
      stop("X must be a diridiff object or a matrix")
    }
  }
  
  # We may need to subsample, because when the resolution is
  # too small
  # the polygons plotted later cover the earlier ones, leading
  # to a visual shift
  
  xpx = floor((par()$pin/dev.size()*dev.size("px")*.95)[1])
  
  
  plottingTimes = seq(trange[1],trange[2],length.out = min(n,xpx))
  
  x = X(plottingTimes)
  
  cumx = t(apply(x,1,cumsum))
  
  cumx = cbind(0,cumx)
  
  #if (is.null(X$t)) X$t = 0:nrow(X$Xt)
  
  matplot(plottingTimes,cumx,type="l",xlab=xlab,ylab=ylab,...)
  
  for (i in 2:ncol(cumx)){
    
    polygon(c(plottingTimes,rev(plottingTimes)),
            c(cumx[,i-1],rev(cumx[,i])),
            density=-1,
            col=colors[(i-2)%%length(colors)+1],
            ...)
    
  }
  
}



#' Default plot for \code{diridiff} simulations
#' 
#' For this release, this function is just a wrapper for \code{flagPlot},
#' except when the \code{dimension} of \code{X} is 3, in which case it
#' uses \code{trianglePlot} to create a plot using barycentric coordinates.
#'
#' @param X An object of class \code{diridiff}.
#' @param ... Parameters passed to \code{plot}, like \code{lty}. Some parameter
#' choices may cause conflict with hard-coded choices.
#'
#' @return NULL, unless \code{trianglePlot} was used, in which case the
#' projected coordinates are returned (invisibly).
#' 
#' @export
#'
#' @examples
#' X = diridiff()
#' plot(X)
plot.diridiff = function(X,...){
  
  if (attributes(X)$dimension == 3) trianglePlot(X,...)
  else flagPlot(X,...)
  
}




#' Create simulation runs of standard multidimensional Brownian motion
#'
#' @param dimension The dimension of the Brownian motion
#' @param trange The range of "time" values over which the Brownian motion
#' is simulated.
#' @param dt The time resolution of the simulation
#'
#' @return An object of class \code{c("bm","diridiff","function")}. It is
#' a function that returns (interpolated) values of a simulated Brownian motion
#' for all inputs within \code{trange} (it returns \code{NA}s for values of 
#' \code{t} outside \code{trange}). It has attributes \code{dt}, \code{n},
#' \code{trange}, and \code{dimension}.
#' 
#' @export
#'
#' @examples
#' W = bmMaker()
#' W(seq(0,1,by = 0.2))
bmMaker = function(dimension = 1,trange = 0:1,dt = 1e-2,start = 0){
  
  t = seq(trange[1],trange[2],by=dt)
  
  n = length(t)
  
  X = matrix(rnorm(dimension*(n-1),0,sqrt(dt)),ncol=dimension)
  
  X = rbind(start,X)
  
  X = apply(X,2,cumsum)
  
  result = matapproxfun(t,X)
  
  attributes(result) = list(dt=dt,n=n,trange=trange,dimension=dimension)
  class(result) = c("bm","diridiff","function")
  
  return(result)
  
}



#' Plotting method for objects of class `bm`
#'
#' @param w Object of class `bm`
#' @param dt The time resolution. If not provided, the resolution attribute
#' `dt` of `w` is used, or a reduced resolution calculated for the plotting
#' device, whichever is coarser.
#' @param add Whether to add the plotted curves to the current plot.
#' @param ... 
#'
#' @return \code{NULL}. It produces a plot using \code{matplot}, with 
#' \code{type="l"}. Extra parameters \code{...} are passed to \code{matplot}.
#' 
#' @export
#'
#' @examples
#' W = bmMaker()
#' plot(W)
plot.bm = function(w,dt=NULL,add = FALSE,type="l",...){
  
  a = attributes(w)
  
  xpx = floor((par()$pin/dev.size()*dev.size("px")*.95)[1])
  
  n = min(a$n,xpx)
  
  if (is.null(dt))  t = seq(a$trange[1],a$trange[2],length.out=n)
  else t = seq(a$trange[1],a$trange[2],by=dt)
  
  if (add) matpoints(t,w(t),type = type,...)
  else matplot(t,w(t),type = type,...)
  
}


#' Method for `diff` for objects of class `bm`
#'
#' @param w Object of class `bm`
#' @param t The times at which `w` is evaluated to compute the differences. If
#' provided, it overrides any choice for `dt`.
#' @param dt The time step size over which the differences are computed.
#' If not provided, the corresponding attribute of \code{w} is used.
#' @param trange Range of time values over which the differences are computed.
#' If not provided, the corresponding attribute of \code{w} is used.
#' @param ... Parameters passed to `diff`.
#'
#' @return A matrix with number of columns given by the dimension attribute
#' of \code{w} and number of rows given by the number of differences computed
#' (e.g., `length(t)-1` for differences of order 1).
#' @export
#'
#' @examples
#' W = bmMaker()
#' diff(W,dt = 0.2)
#' dim(diff(W))
diff.bm = function(w,t=NULL,dt=NULL,trange = NULL,...){
  
  a = attributes(w)
  
  if (is.null(t)){
  
    if (!is.null(dt) && dt < a$dt) warning("The requested time resolution is smaller than the time resolution of the Brownian motion.")
  
    if (is.null(dt)) dt = a$dt
  
    if (!is.null(trange) && ( trange[1] < a$trange[1] ||  trange[2] > a$trange[2])) warning("The requested time range is not contained in the time range of the Brownian motion. Providing diff for the intersection of the time ranges.")
  
    if (is.null(trange)) trange = a$trange
  
    trange[1] = max(trange[1],a$trange[1])
    trange[2] = min(trange[2],a$trange[2])
  
    t = seq(trange[1],trange[2],by = dt)
  }
  else{
    if (min(t) < a$trange[1] || max(t) > a$trange[2]) warning("The requested time range is not contained in the time range of the Brownian motion. NAs may be created.")
    if (min(diff(t)) < a$dt) warning("The requested time resolution is smaller than the time resolution of the Brownian motion.")
  }
  
  diff(w(t),...)
  
}

#' Matrix version of `approxfun`
#'
#' @param x A numeric vector
#' @param y A numeric matrix
#' @param ... Other parameters passed to \code{approxfun} (e.g., 
#' \code{method})
#'
#' @return A function. The input is a numeric vector, and the output is a
#' matrix with each column being the output of \code{approxfun}, previously
#' applied to \code{x} and each column of \code{y}, evaluated
#' on the input vector. This construction is used inside both \code{bm} and
#' \code{diridiff}.
#' @export
#'
#' @examples
#' f = matapproxfun(1:3,matrix(1:6,ncol=2))
#' f(seq(1,3,length.out=11))
matapproxfun = function(x,y,...){
  
  y = as.data.frame(y)
  
  stopifnot(length(x) == nrow(y))
  
  lof = lapply(y,function(yy){approxfun(x,yy,...)})
  
  names(lof) = NULL
  
  result = function(t) mapply(function(f)f(t),lof)
  
}



#' The Dirichlet Distribution
#' 
#' Density function for the Dirichlet distribution with parameter `alpha`.
#'
#' @param x A matrix with as many columns as components in `alpha`. The
#' density value is returned for each row. Alternatively, if a numeric vector
#' is provided, it is treated as a matrix with only one row.
#' @param alpha A vector of positive numbers
#'
#' @returns A vector of density values, with as many entries as rows in `x`.
#' @export
#'
#' @examples
#' ddirichlet(c(1/2,1/2),c(1,1))
#' ddirichlet(c(1/2,1/2),c(2,2))
#' dbeta(1/2,2,2)
ddirichlet = function(x,alpha){
  
 if (!is.matrix(x)) x = t(matrix(x))
  
 stopifnot(ncol(x)==length(alpha))
 
 stopifnot(all(alpha>0))
 
 normConst = exp(lgamma(sum(alpha))-sum(lgamma(alpha)))
 
 exp(log(x)%*%(alpha-1))*normConst
 
}