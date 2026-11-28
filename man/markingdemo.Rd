\name{markingdemo}
\docType{data}

\alias{markingdemo}
\alias{markingCH}
\alias{markingCHmask}

\title{ Simulated Telemetry-Calibrated Cue Count Data }

\description{

A small simulated dataset for examples with telemetry type `marking' (see
\code{\link{make.marking}}): cameras record all animals, but only collared animals are identified.

}

\usage{

markingCH
markingCHmask

}

\details{

Animals were simulated at density 50 per hectare within a mask of 5-m spacing and a 30-m buffer
around a 9 x 9 grid of count detectors with 11-m spacing.
Fifteen randomly chosen animals were collared. 
Detections were simulated with a halfnormal hazard (\code{lambda0} = 1, \code{sigma} = 4 m) on 5
sighting occasions; 50 telemetry fixes were simulated for each collared animal. 
The counts of animals without collars (\code{Tu}) were added to the capthist with
\code{\link{make.marking}}.

\code{markingCH} is the capthist object and \code{markingCHmask} is a suitable mask.

}

\source{

Simulated with \code{set.seed(1)} as in the last example of \code{\link{make.marking}}.

}

\seealso{ 

\code{\link{make.marking}}, \code{\link{commonChat}}

}

\examples{

summary(markingCH)

\donttest{
fit <- secr.fit(markingCH, mask = markingCHmask, detectfn = "HHN", trace = FALSE,
    details = list(telemetryint = "GH", chatmethod = "analytic"))
predict(fit)
}

}
