\name{Parallel}
\alias{Parallel}
\alias{ncores}
\alias{Multi-core processing}

\title{ Multi-core Processing }

\description{

From version 4.0 \pkg{secr} uses multi-threading in C++ (package \pkg{RcppParallel}, Allaire et al. 2021) to speed likelihood evaluation and hence model fitting in \code{secr.fit}. Detection histories are distributed over threads. Setting \code{ncores = NULL} in functions with multi-threading uses the existing value from the environment variable RCPP_PARALLEL_NUM_THREADS (see \code{\link{setNumThreads}}).

These functions use multi-threading and call \code{setNumThreads} internally:
\tabular{l}{
  \code{\link{autoini}} \cr
  \code{\link{confint.secr}} \cr
  \code{\link{derived.secr}} \cr
  \code{\link{esa.secr}} \cr
  \code{\link{fxi}} and related functions \cr
  \code{\link{pdot}} \cr
  \code{\link{region.N}} \cr
  \code{\link{score.test}} \cr
  \code{\link{secr.fit}} \cr
}


These functions use multi-threading without calling \code{setNumThreads}:
\tabular{l}{
  \code{\link{LLsurface.secr}} \cr
  \code{\link{mask.check}} \cr
  \code{\link{expected.n}} \cr
  \code{\link{secr.test}} \cr
  \code{\link{sim.secr}} \cr
}

Other functions may use multithreading indirectly through a call to one of these functions. Examples are \code{\link{suggest.buffer}} (\code{autoini}), \code{\link{esaPlot}} (\code{pdot}), and \code{\link{bias.D}} (\code{pdot}).

NOTE: The mechanism for setting the number of threads changed between versions 4.1.0 and 4.2.0. The default number of cores is now capped at 2 to meet CRAN requirements. Setting \code{ncores = NULL} previously specified one less than the maximum number of cores.

Earlier versions of \pkg{secr} made more limited use of multiple cores (CPUs)
through the package \pkg{\link{parallel}}. The functions \code{\link{par.secr.fit}}, \code{\link{par.derived}}, and   \code{\link{par.region.N}} are now deprecated because they were too slow. \code{\link{list.secr.fit}} replaces \code{par.secr.fit} (see below).

\pkg{secr} can also distribute work among worker processes, using a cluster from the package
\pkg{\link{parallel}}. There are two uses:
\tabular{ll}{
  \code{\link{list.secr.fit}(bymodel = TRUE)} \tab each model is fitted on a separate worker
      (from version 5.6.0) \cr
  \code{\link{secr.fit}(details = list(bysession = TRUE))} \tab the sessions of a multi-session
      likelihood are shared among workers (from version 5.6.2) \cr
}
In both, \code{ncores} is the total number of cores. When there are fewer workers than cores each
worker also uses several threads for the C++ code (\code{ncores \%/\% workers}); see
\code{\link{details}} (\code{bysession}) and \code{\link{list.secr.fit}}. The cluster is started
for the call and stopped when the call finishes. Its type is `FORK' on Unix-like systems (except in
RStudio) and `PSOCK' otherwise; use \code{options(secr.clustertype = "PSOCK")} (or `FORK') to
override. The workers load the installed version of \pkg{secr}, not a development version loaded
with \code{devtools::load_all}. Each worker is a separate R process with its own copy of the data,
so memory use increases with the number of workers; on Windows each worker also commits address
space for attached packages, which can exhaust virtual memory when there are many workers. The
random number seed is not set on the workers.

With \code{bymodel} the models are allocated dynamically (load balanced, using
\code{parallel::parLapplyLB}): a worker that finishes one model takes the next. With
\code{bysession} the sessions are assigned to workers once, before the fit, largest first to
the least-loaded worker, using an approximate cost (mask points x detectors x (1 + animals));
each worker keeps the data for its own sessions. A session is not split between workers, so
one large session limits the speed-up.

Memory. On Windows the limit is usually committed memory (RAM plus the paging file) rather than
memory in use. Each worker commits address space for the packages attached by
\code{library(secr)}, mostly \pkg{sf} (about 2 GB), whatever the size of its data. As a rough
guide the commit needed is (workers + 1) x (2 GB + the memory for the data of one worker). In one
example (ten sessions, ten workers, telemetry type `marking', Windows 11 with 32 GB RAM) each
worker used at most 0.7 GB but committed up to 2.9 GB, 39 GB in all, which nearly exhausted
virtual memory. To plan a large run, make a pilot: fit with \code{details = list(LLonly = TRUE,
bysession = 2)}, which starts two workers and evaluates the likelihood once; note the committed
memory of one worker (in the Windows Task Manager, the `Commit size' column on the Details tab);
and multiply by the number of workers wanted. If the total exceeds the free virtual memory, use
fewer workers with more threads each (give a number for \code{bysession}) or a smaller mask. A
run that exceeds the limit may fail abruptly, with an allocation error or a lost connection to a
worker, and can make the machine unstable. Forked workers (Unix-like systems) share memory with
the master process and are expected to need much less, but this has not been measured.

Multi-threading is usually the better first choice: it has no start-up cost and does not copy the
data. Worker processes may help when each likelihood evaluation involves little C++ work (for
example, many sessions with few detected animals, as with telemetry type `marking') or when many
separate models are fitted. In tests with simulated conventional data (proximity detectors, about 90
animals per session) threads in a single process were faster than \code{bysession}.

\pkg{parallel} offers several different mechanisms, bringing together
the functionality of \pkg{multicore} and \pkg{snow}. \pkg{secr} uses a socket
cluster (PSOCK), the simplest mechanism, which is expected to work across all
operating systems, or a forked cluster (FORK, Unix-like systems only). A socket cluster
relies on Rscript and communication
between the master and worker processes is \emph{via} sockets. As stated
in the \pkg{parallel} documentation "Users of Windows and Mac OS X may
expect pop-up dialog boxes from the firewall asking if an R process
should accept incoming connections". You may possibly get warnings from R 
about closing unused connections. These can safely be ignored.

Use \code{parallel::detectCores()} to get
an idea of how many cores are available on your machine; this may (in
Windows) include virtual cores over and above the number of physical
cores. See RShowDoc("parallel", package = "parallel") in core R for
explanation.

In \code{secr.fit} the output component `proctime' misrepresents the
elapsed processing time when multiple cores are used.

}

\references{

Allaire, J. J., Francois, R., Ushey, K., Vandenbrouck, G., Geelnard, M. and Intel (2021)
  RcppParallel: Parallel Programming Tools for 'Rcpp'. R package version 5.1.2.
  https://CRAN.R-project.org/package=RcppParallel.

}

\section{Warning}{

It appears that multicore operations in \pkg{secr} using \pkg{parallel} may fail if the packages \pkg{snow} and \pkg{snowfall} are also loaded. The error message is obscure:

``Error in UseMethod("sendData") : 
  no applicable method for 'sendData' applied to an object of class "SOCK0node"''

}

\examples{

\dontrun{

sessionInfo()
# R version 4.3.0 (2023-04-21 ucrt)
# Platform: x86_64-w64-mingw32/x64 (64-bit)
# Running under: Windows 11 x64 (build 22621)
# on Dell-XPS 8950 Intel i7-12700K
# ...
# see stackoverflow suggestion for microbenchmark list argument
# https://stackoverflow.com/questions/32950881/how-to-use-list-argument-in-microbenchmark

library(microbenchmark)
options(digits = 4)

## benefit from multi-threading in secr.fit

jobs <- lapply(seq(2,8,2), function(nc) 
    bquote(suppressWarnings(secr.fit(captdata, trace = FALSE, ncores = .(nc)))))
microbenchmark(list = jobs, times = 10, unit = "seconds")
# [edited output]
# Unit: seconds
# expr     min      lq   mean median     uq    max neval
# ncores = 2 1.75880 2.27978 2.6680 2.7450 3.0960 3.4334    10
# ncores = 4 1.13549 1.16280 1.6120 1.4431 2.0041 2.4018    10
# ncores = 6 0.88003 0.98215 1.2333 1.1387 1.5175 1.6966    10
# ncores = 8 0.78338 0.90033 1.5001 1.0406 1.2319 4.0669    10

## sometimes (surprising) lack of benefit with ncores>2

msk <- make.mask(traps(ovenCH[[1]]), buffer = 300, nx = 25)
jobs <- lapply(c(1,2,4,8), function(nc) 
    bquote(secr.fit(ovenCH, trace = FALSE, ncores = .(nc), mask = msk)))
microbenchmark(list = jobs, times = 10, unit = "seconds")
# [edited output]
# Unit: seconds
# expr     min      lq   mean median     uq    max neval
# ncores = 1 12.5010 13.4951 15.674 15.304 16.373 21.723    10
# ncores = 2 10.0363 11.8634 14.407 13.726 16.782 22.966    10
# ncores = 4  8.6335 10.3422 13.085 12.449 15.729 17.914    10
# ncores = 8  8.5286  9.9008 10.751 10.736 10.796 14.885    10

## and for simulation...

jobs <- lapply(seq(2,8,2), function(nc)
    bquote(sim.secr(secrdemo.0, nsim = 20, tracelevel = 0,  ncores = .(nc))))
microbenchmark(list = jobs, times = 10, unit = "seconds")
# [edited output]
# Unit: seconds
# expr    min     lq   mean median     uq     max neval
# ncores = 2 48.610 49.932 59.032 52.485 54.730 119.905    10
# ncores = 4 29.480 29.996 30.524 30.471 31.418  31.612    10
# ncores = 6 22.583 23.594 24.148 24.354 24.644  25.388    10
# ncores = 8 19.924 20.651 25.581 21.002 21.696  51.920    10

## and log-likelihood surface

jobs <- lapply(seq(2,8,2), function(nc) 
    bquote(suppressMessages(LLsurface(secrdemo.0,  ncores = .(nc)))))
microbenchmark(list = jobs, times = 10, unit = "seconds")
# [edited output]
# Unit: seconds
# expr    min     lq   mean median     uq    max neval
# ncores = 2 20.941 21.098 21.290 21.349 21.471 21.619    10
# ncores = 4 14.982 15.125 15.303 15.263 15.449 15.689    10
# ncores = 6 13.994 14.299 14.529 14.342 14.458 16.515    10
# ncores = 8 13.597 13.805 13.955 13.921 14.128 14.353    10

}

}
