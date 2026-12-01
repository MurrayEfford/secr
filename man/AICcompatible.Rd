\name{AICcompatible}
\alias{AICcompatible.secr}
\alias{AICcompatible.secrlist}
\alias{AICcompatible}

\title{Model Compatibility}

\description{

Determine whether models can be compared by AIC. Incompatibility may be due to difference in the
data or the specifications of the groups, hcov or binomN arguments to \code{\link{secr.fit}}, or in
the c-hat used to scale the likelihood.

}

\usage{

\method{AICcompatible}{secr}(object, ...)
\method{AICcompatible}{secrlist}(object, ...)

}

\arguments{

  \item{object}{\code{secr} object output from the function
      \code{\link{secr.fit}}, or a list of such objects with class c("secrlist", "list")}

  \item{\dots}{other \code{secr} objects}

}

\details{

The capthist objects are checked for strict identity with the function \code{\link{identical}}.

If the capthist objects are found to be different (AICcompatible data component FALSE),
the difference may be in an attribute (traps, covariates) rather than the detection histories
themselves. Investigate further with \code{\link{all.equal}}.

The c-hat used to scale each fit (\code{details$chat}, all components and sessions) is compared
among models. When c-hat differs, as it generally does when each model has its own analytic or 
simulated c-hat, the scaled log-likelihoods are not on a common scale and AIC differences are not 
valid, even if the data and other settings are the same. For telemetry type `marking' the scaling 
is applied separately to each likelihood component, so a small difference in c-hat can change the
log-likelihood by many units because the unscaled components are large. Refit the models with the 
same \code{details$chat}, or use a function that re-evaluates the fitted models with a common 
c-hat (\code{\link{commonChat}}).

For telemetry type `marking' the full likelihood (\code{CL = FALSE}) includes a component for the
pattern of unmarked cues across detectors, whether or not density has covariates; this includes
\code{D ~ 1} and \code{D ~ session}, which are therefore comparable. Fits from secr 5.6.1 and
earlier lacked the component when density had no covariates (\code{D ~ 1}). Models that differ in
this respect cannot be compared by AIC, and the `likelihood' element is FALSE in that case.
For other fits this element is always TRUE.

All elements in the output must be TRUE for valid AIC comparison or model averaging using AIC or
AICc.

}

\value{

Named logical vector with elements `data', `CL', `groups', `hcov', `binomN', `chat' and
`likelihood'.

}

\seealso{

\code{\link{AIC.secr}}, \code{\link{commonChat}}, \code{\link{modelAverage}}

}

\examples{

AICcompatible(secrdemo.0, secrdemo.CL)

\dontrun{

## A common application of AICcompatible() is to determine
## the compatibility of models fitted with and without the
## fastproximity option.

ovenCHp1 <- reduce(ovenCHp, by = 'all', outputdetector = 'count')
msk <- make.mask(traps(ovenCHp)[[1]], buffer = 300, nx = 25)
ob1 <- secr.fit(ovenCHp, mask = msk, details = list(fastproximity = TRUE))
ob2 <- secr.fit(ovenCHp1, mask = msk, details = list(fastproximity = FALSE))
ob3 <- secr.fit(ovenCHp1, mask = msk, details = list(fastproximity = FALSE), binomN = 1)
AICcompatible(ob1,ob2)
AICcompatible(ob1,ob3)

}

}

