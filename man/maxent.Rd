\name{MaxEnt}

\alias{MaxEnt_model-class}
\alias{MaxEnt_model_replicates-class}

\alias{MaxEnt}

\alias{MaxEnt,missing,missing-method}
\alias{MaxEnt,SpatRaster,ANY-method}
\alias{MaxEnt,data.frame,numeric-method}

\alias{MaxEnt_model-class}
\alias{MaxEnt_model_replicates-class}

\title{MaxEnt species distribution model}

\description{
Build a "maxent" (Maximum Entropy) species distribution model. The function uses environmental data for locations of known presence and for a large number of 'background' locations. Environmental data can be extracted from raster files. The result is a model object that can be used to predict the suitability of other locations, for example, to predict the entire range that is suitable for a species. 

Background points are sampled randomly from the cells that are not \code{NA} in the first predictor variable, unless background points are specified with argument \code{a}. 

This function uses a C++ translation of the MaxEnt species distribution model software (version 3.4.4) by Phillips, Dudik and Schapire available \href{https://biodiversityinformatics.amnh.org/open_source/maxent/}{here}, with some corrections. With \code{java=TRUE} the original software is used. That is a Java program, and you need the "rJava" package to use it.

The Java software was always used before version 0.2-3 of this package. Use \code{java=TRUE} to get the same results as with these older versions.
}

\usage{
\S4method{MaxEnt}{SpatRaster,ANY}(x, p, a=NULL, removeDuplicates=TRUE, nbg=10000, 
		biasfile=NULL, args=NULL, path=NULL, java=FALSE, fix=TRUE, ...)

\S4method{MaxEnt}{data.frame,numeric}(x, p, args=NULL, path=NULL, silent=FALSE, java=FALSE, 
		fix=TRUE, ...)

\S4method{MaxEnt}{missing,missing}(x, p, silent=FALSE, ...)
}

\arguments{
\item{x}{Predictors. Either a SpatRaster to extract values from for the locations in \code{y}; or a data.frame, in which case each column should be a predictor variable and each row a presence or background record. Either can include categorical variables (see \code{\link{as.factor}})}

\item{p}{If \code{x} is a SpatRaster: occurence data. This can be a data.frame, matrix, or SpatVector. If \code{p} is a data.frame or matrix it represents a set of point locations; and it must have two columns with the first being the x-coordinate (longitude) and the second the y-coordinate (latitude). 

If \code{x} is a data.frame, \code{p} should be a vector with a length equal to \code{nrow(x)} and contain 0 (background) and 1 (presence) values, to indicate which records (rows) in data.frame \code{x} are presence records, and which are background records}

\item{a}{Background points. Only used if \code{p} is not a vector and not missing}

\item{nbg}{Number of background points to use. These are sampled randomly, without replacement, from the cells that are not \code{NA} in the first predictor variable. Ignored if background points are specified with argument \code{a}} 

\item{biasfile}{Optional \code{SpatRaster} giving sampling weights for the background data. Only used if \code{x} is a SpatRaster and \code{a} is \code{NULL} to draw background points with probability proportional to the (non-negative) cell values. This is equivalent to MaxEnt's own \code{biasfile=} option, which is not supported here}

\item{args}{character. Additional argument that can be passed to MaxEnt. See the MaxEnt help for more information. The R MaxEnt function only uses the arguments relevant to model fitting. There is no point in using args='outputformat=raw' when *fitting* the model; but you can use arguments relevant for *prediction* when using the predict function. Some other arguments do not apply at all to the R implementation. An example is 'outputfiletype', because the 'predict' function has its own 'filename' argument for that. Note that \code{biasfile=...} in \code{args} is not supported; use the \code{biasfile} argument instead}

\item{removeDuplicates}{Boolean. If \code{TRUE}, duplicate presence points (that fall in the same grid cell) are removed}

\item{path}{character. Optional argument to set where you want the MaxEnt output files to be stored. This allows you to permanently keep these files. If not supplied the MaxEnt files will be stored in a temporary file. These are the files that are shown in a browser when typing the model name or when you use "show(model)"}

\item{silent}{Boolean. If \code{TRUE} a message is printed}

\item{java}{logical. If \code{FALSE} the C++ version is used. If \code{TRUE} the original Java software is used. See Details}

\item{fix}{logical or numeric. If \code{TRUE}, mistakes in the Java software are corrected in the C++ version, and the model runs until it has converged. If \code{FALSE}, the C++ version does the same as the Java version, including these mistakes. Ignored if \code{java=TRUE}. You can also use the numbers of the corrections to make. See Details}

\item{...}{Additional arguments}
}



\details{
With \code{fix=FALSE} the C++ version follows the same steps as the Java version, and the predictions are the same, except for very small rounding differences. The exception is in the results that depend on a threshold (such as the "area" and "omission" values). These can be a bit different because they are sensitive to rounding. The report that is shown in a browser is simpler. 

Some of the \code{args} for special cases are not supported by the C++ version, and give an error. You can use these with \code{java=TRUE}. With \code{args="randomseed"}, or with bootstrap or subsample replicates, you can use \code{\link{set.seed}} to get reproducible results with the C++ version. 

\code{\link[predicts]{predict}} uses the version that was used to fit the model, and the same corrections.

With \code{fix=TRUE} these corrections are made in the C++ version:
\tabular{rl}{
\strong{1} \tab the step for features that are not yet used (this changes the predictions a little)\cr
\strong{2} \tab continue until the model has converged: up to 10000 iterations and a convergence threshold of 0.000001, unless these are set with \code{args}\cr
\strong{4} \tab threshold features are the same in model fitting and prediction\cr
\strong{5} \tab a value of zero does not affect the number of hinge and threshold features\cr
\strong{6} \tab predictions have double precision\cr
\strong{9} \tab a linear predictor of -1 is not considered to be missing\cr
\strong{10} \tab the maximum possible AUC is not truncated\cr
\strong{12} \tab the binomial probabilities are 1, and not 0, if the omission is very high\cr
\strong{13} \tab the cumulative level .075 (not 0.75) in the omission table\cr
\strong{14} \tab the results are not rounded\cr
\strong{16}, \strong{19} \tab thresholds are not affected by rounding errors, and ties are treated consistently\cr
\strong{17} \tab "extrapolate", "minclamping" and "fadebyclamping" can be used in \code{predict}\cr
\strong{18} \tab "outputformat=cumulative" can be used in \code{predict}\cr
}

These changes are only made if you ask for them by number, for example with \code{fix=c(1,8)}:
\tabular{rl}{
\strong{3} \tab use all features that can be updated to select the next feature to change\cr
\strong{8} \tab add presence records with the same values to the background only once\cr
}
}

\value{
An object of class 'MaxEnt_model'. Or a 'MaxEnt_model_replicates' object if you use 'replicates=' as part of the \code{args} argument. 

If the function is run without any arguments a boolean value is returned (\code{TRUE} if the Java version of MaxEnt can be used).
}

\seealso{
\code{\link[predicts]{predict}}
}

\author{Steven Phillips and Robert J. Hijmans}

\references{

Steven J. Phillips, Miroslav Dudik, Robert E. Schapire, 2004.  A maximum entropy approach to species distribution modeling. Proceedings of the Twenty-First International Conference on Machine Learning. p. 655-662.

Steven J. Phillips, Robert P. Anderson, Robert E. Schapire, 2006. Maximum entropy modeling of species geographic distributions. Ecological Modelling 190:231-259. 

Jane Elith, Steven J. Phillips, Trevor Hastie, Miroslav Dudik, Yung En Chee, Colin J. Yates, 2011. A statistical explanation of MaxEnt for ecologists. Diversity and Distributions 17:43-57. \doi{10.1111/j.1472-4642.2010.00725.x}
}

\examples{

# is the Java version available? (it is only used with java=TRUE)
MaxEnt()

\donttest{
# get predictor variables
ff <- list.files("tif$", path=system.file("ex", package="predicts"), full.names=TRUE)
preds <- rast(ff)
plot(preds)

# file with presence points
occurence <- system.file("/ex/bradypus.csv", package="predicts")
occ <- read.csv(occurence)[,-1]

# witholding a 20% sample for testing 
fold <- folds(occ, k=5)
occtest <- occ[fold == 1, ]
occtrain <- occ[fold != 1, ]

# fit model
me <- MaxEnt(preds, occtrain)

# see the MaxEnt results in a browser:
me

# without corrections; the same as the Java version
mq <- MaxEnt(preds, occtrain, fix=FALSE)

# use "args"
me2 <- MaxEnt(preds, occtrain, args=c("-J", "-P"))

# plot showing importance of each variable
plot(me)

# predict to entire dataset
r <- predict(me, preds) 

# with some options:
r <- predict(me, preds, args=c("outputformat=raw"))

plot(r)
points(occ)

#testing
# background sample
bg <- backgroundSample(preds, 1000)

#simplest way to use 'evaluate'
e1 <- pa_evaluate(me, p=occtest, a=bg, x=preds)

# alternative 1
# extract values
pvtest <- data.frame(extract(preds, occtest))
avtest <- data.frame(extract(preds, bg))

e2 <- pa_evaluate(me, p=pvtest, a=avtest)

# alternative 2 
# predict to testing points 
testp <- predict(me, pvtest) 
head(testp)
testa <- predict(me, avtest) 

e3 <- pa_evaluate(p=testp, a=testa)
e3
threshold(e3)

plot(e3, 'ROC')
}
}


\keyword{spatial}

