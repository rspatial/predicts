\name{partialResponse}

\alias{partialResponse}
\alias{partialResponse2}

\title{
Get partial response data
}

\description{
Get partial response data. For each step (value) of the variable of interest, that variable is set to that value in all rows of \code{data}, a prediction is made for each row, and these predictions are averaged.
}


\usage{
partialResponse(model, data, var=NULL, rng=NULL, nsteps=25, plot=TRUE, nr, nc, ...)
partialResponse2(model, data, var1, var2, var2levels, rng=NULL, nsteps=25, ...)
}
 
\arguments{
  \item{model}{a model object}
  \item{data}{data.frame with data for all model variables}
  \item{var}{character or positive integer to identify the variable(s) of interest in \code{data}. If this is \code{NULL}, the partial response is computed for all variables}
  \item{var1}{character or positive integer to identify the variable of interest in \code{data}}
  \item{var2}{character. A second variable of interest}
  \item{var2levels}{character. The levels of the second variable to consider}
  \item{rng}{optional vector of two numbers to set the range or the variable}
  \item{nsteps}{positive integer. Number of steps to consider for the variable}
  \item{plot}{logical. If \code{TRUE}, the responses are plotted, with lines for numerical variables and bars for categorical variables}
  \item{nc}{positive integer. Optional. The number of columns to divide the plotting device in (when plotting multiple variables)}
  \item{nr}{positive integer. Optional. The number of rows to divide the plotting device in (when plotting multiple variables)}
  \item{...}{model specific additional arguments passed to \code{predict}. These can be used to set the scale of the response, see Details}
}

\details{
The response (the y-axis of the plot) is the mean of the values returned by \code{predict}, and it is therefore expressed on the same scale as these values. That scale depends on the type of model and on the additional arguments passed to \code{predict}. For example, for a binomial \code{glm} the response is on the scale of the linear predictor (logit) by default, and it is a probability if you use \code{type="response"}. 

For a \code{\link{MaxEnt}} model (version 3.4 or higher) the default is "cloglog". You can use, for example, \code{args="outputformat=logistic"} or \code{args="outputformat=raw"} to get another output format.

The results for a MaxEnt model are generally different from the response curves that the MaxEnt software creates (with argument "-P"), even if the scale is the same. MaxEnt makes a single prediction for each value of the variable of interest, with the other variables set to their average value at the presence locations (or to the most common class for categorical variables). In contrast, \code{partialResponse} averages the predictions over all rows in \code{data}. 
}

\value{
\code{partialResponse} returns a list (invisible if \code{plot=TRUE}) with a data.frame for each variable. The first column has the values of the variable, the second column ("p") has the mean predictions.

\code{partialResponse2} returns a data.frame. The first column has the values of \code{var1}, the other columns have the mean predictions for each level of \code{var2}.
}

\examples{
fsp <- system.file("/ex/bradypus.csv", package="predicts")
occ <- read.csv(fsp)[,-1]
f <- system.file("ex/bio.tif", package="predicts")
preds <- rast(f)[[c(1,7,9)]]
v <- extract(preds, occ, ID=FALSE)

bc <- envelope(v)

pr <- partialResponse(bc, data=v, var=c("bio1", "bio12"), nsteps=30)
str(pr)

# the scale depends on what "predict" returns
d <- data.frame(pa=rep(c(1,0), each=50), x=c(rnorm(50, 1), rnorm(50)))
m <- glm(pa ~ x, data=d, family=binomial)
partialResponse(m)
partialResponse(m, type="response")
}
