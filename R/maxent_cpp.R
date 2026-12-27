# Fit MaxEnt models with the C++ translation of the Java software (see src/maxent.h)
# The output files have the same names and contents as those of the Java software.
# The exception is the html report, which is simpler.


# The translation has the same quirks as the Java software; see maxent_quirks.md for the numbers.
# These are fixed with MaxEnt(fix=TRUE), the default. Change this line to change that selection
.mx_fixes <- c(1L, 2L, 4L, 5L, 6L, 9L, 10L, 12L, 13L, 14L, 16L, 17L, 18L, 19L, 20L, 21L, 22L)
# These are matters of choice. They are only fixed if they are asked for, for example with fix=c(1, 8)
.mx_fixes_optional <- c(3L, 8L)


# the numbers of the quirks to fix
.mx_get_fix <- function(fix) {
	if (is.logical(fix) && length(fix) == 1 && !is.na(fix)) {
		if (fix) return(.mx_fixes)
		return(integer(0))
	}
	if (!is.numeric(fix)) stop("'fix' must be TRUE, FALSE or a vector of numbers", call.=FALSE)
	ok <- sort(c(.mx_fixes, .mx_fixes_optional))
	if (!all(fix %in% ok)) {
		stop("'fix' can only have these numbers: ", paste(ok, collapse=", "), call.=FALSE)
	}
	sort(unique(as.integer(fix)))
}


# The parameters of the Java software: name, one letter flag, type (boolean, integer, double, string),
# default value, allowed values, and status: supported, ignored (without effect in R) or not supported (x)
# "factorbiasout", "priordistribution" and "debiasaverages" are file names in Java, but here the bias is an argument of MaxEnt
.mx_parameters <- matrix(c(
	"responsecurves", "P", "b", "false", "", "s",
	"pictures", "", "b", "true", "", "i",
	"jackknife", "J", "b", "false", "", "s",
	"outputformat", "", "s", "cloglog", "cloglog|logistic|cumulative|raw", "s",
	"outputfiletype", "", "s", "asc", "asc|mxe|grd|bil", "i",
	"outputdirectory", "o", "s", "", "", "x",
	"projectionlayers", "j", "s", "", "", "x",
	"samplesfile", "s", "s", "", "", "x",
	"environmentallayers", "e", "s", "", "", "x",
	"randomseed", "", "b", "false", "", "s",
	"logscale", "", "b", "true", "", "i",
	"warnings", "", "b", "true", "", "i",
	"tooltips", "", "b", "true", "", "i",
	"askoverwrite", "r", "b", "true", "", "i",
	"skipifexists", "S", "b", "false", "", "i",
	"removeduplicates", "", "b", "true", "", "i",
	"writeclampgrid", "", "b", "true", "", "i",
	"writemess", "", "b", "true", "", "i",
	"randomtestpoints", "X", "i", "0", "", "s",
	"betamultiplier", "b", "d", "1", "", "s",
	"maximumbackground", "MB", "i", "10000", "", "i",
	"biasfile", "", "s", "", "", "x",
	"testsamplesfile", "T", "s", "", "", "s",
	"replicates", "", "i", "1", "", "s",
	"replicatetype", "", "s", "crossvalidate", "crossvalidate|bootstrap|subsample", "s",
	"perspeciesresults", "", "b", "false", "", "x",
	"writebackgroundpredictions", "", "b", "false", "", "s",
	"biasisbayesianprior", "", "b", "false", "", "s",
	"responsecurvesexponent", "", "b", "false", "", "s",
	"linear", "l", "b", "true", "", "s",
	"quadratic", "q", "b", "true", "", "s",
	"product", "p", "b", "true", "", "s",
	"threshold", "", "b", "false", "", "s",
	"hinge", "h", "b", "true", "", "s",
	"polyhedral", "", "b", "false", "", "s",
	"addsamplestobackground", "d", "b", "true", "", "s",
	"addallsamplestobackground", "", "b", "false", "", "s",
	"autorun", "a", "b", "false", "", "i",
	"dosqrtcat", "", "b", "false", "", "s",
	"writeplotdata", "", "b", "false", "", "x",
	"fadebyclamping", "", "b", "false", "", "s",
	"extrapolate", "", "b", "true", "", "s",
	"visible", "z", "b", "true", "", "i",
	"autofeature", "A", "b", "true", "", "s",
	"givemaxaucestimate", "", "b", "true", "", "i",
	"doclamp", "", "b", "true", "", "s",
	"outputgrids", "x", "b", "true", "", "s",
	"plots", "", "b", "true", "", "s",
	"appendtoresultsfile", "", "b", "false", "", "x",
	"parallelupdatefrequency", "", "i", "30", "", "s",
	"maximumiterations", "m", "i", "500", "", "s",
	"convergencethreshold", "c", "d", "0.00001", "", "s",
	"adjustsampleradius", "", "i", "0", "", "i",
	"threads", "", "i", "1", "", "i",
	"lq2lqptthreshold", "", "i", "80", "", "s",
	"l2lqthreshold", "", "i", "10", "", "s",
	"hingethreshold", "", "i", "15", "", "s",
	"beta_threshold", "", "d", "-1", "", "s",
	"beta_categorical", "", "d", "-1", "", "s",
	"beta_lqp", "", "d", "-1", "", "s",
	"beta_hinge", "", "d", "-1", "", "s",
	"biastype", "", "i", "0", "", "s",
	"logfile", "", "s", "maxent.log", "", "i",
	"scientificpattern", "", "s", "#.#####e0", "", "i",
	"cache", "", "b", "true", "", "i",
	"cachefeatures", "", "b", "true", "", "i",
	"defaultprevalence", "", "d", "0.5", "", "s",
	"applythresholdrule", "", "s", "", "|fixed cumulative value 1|fixed cumulative value 5|fixed cumulative value 10|minimum training presence|10 percentile training presence|equal training sensitivity and specificity|maximum training sensitivity plus specificity|equal test sensitivity and specificity|maximum test sensitivity plus specificity|equate entropy of thresholded and original distributions", "x",
	"togglelayertype", "t", "s", "", "", "s",
	"togglespeciesselected", "E", "s", "", "", "x",
	"togglelayerselected", "N", "s", "", "", "s",
	"verbose", "v", "b", "false", "", "i",
	"allowpartialdata", "", "b", "false", "", "s",
	"prefixes", "", "b", "true", "", "i",
	"printversion", "", "b", "false", "", "x",
	"nodata", "n", "i", "-9999", "", "s",
	"nceas", "f", "b", "false", "", "x",
	"factorbiasout", "", "b", "false", "", "s",
	"priordistribution", "", "b", "false", "", "s",
	"debiasaverages", "", "b", "false", "", "s",
	"minclamping", "", "b", "false", "", "s",
	"manualreplicates", "", "b", "false", "", "x"
), ncol=6, byrow=TRUE, dimnames=list(NULL, c("name", "flag", "type", "default", "allowed", "status")))


.mx_value <- function(value, type, allowed) {
	if (type == "b") {
		value <- tolower(value)
		if (!(value %in% c("true", "false"))) return(NULL)
		value == "true"
	} else if (type == "i") {
		if (!grepl("^[-+]?[0-9]+$", value)) return(NULL)
		as.integer(value)
	} else if (type == "d") {
		value <- suppressWarnings(as.numeric(value))
		if (is.na(value)) return(NULL)
		value
	} else if (allowed != "") {
		value <- tolower(value)
		if (!(value %in% strsplit(allowed, "|", fixed=TRUE)[[1]])) return(NULL)
		value
	} else {
		value
	}
}


# Interpret the arguments as the Java software does (Parameters.java)
.mx_args <- function(args) {

	tab <- .mx_parameters
	nms <- tab[, "name"]
	type <- stats::setNames(tab[, "type"], nms)
	allowed <- stats::setNames(tab[, "allowed"], nms)
	par <- lapply(nms, function(n) .mx_value(tab[nms == n, "default"], type[n], allowed[n]))
	names(par) <- nms
	defaults <- par
	toggles <- list(togglelayertype=NULL, togglelayerselected=NULL, togglespeciesselected=NULL)
	featurebeta <- numeric(0)
	bad <- given <- NULL

	set <- function(key, value) {
		given <<- c(given, key)
		if (key %in% names(toggles)) {
			toggles[[key]] <<- c(toggles[[key]], value)
			return(TRUE)
		}
		v <- .mx_value(value, type[key], allowed[key])
		if (is.null(v)) return(FALSE)
		par[[key]] <<- v
		TRUE
	}

	parse <- function(arg) {
		key <- tolower(sub("=.*", "", arg))
		value <- if (grepl("=", arg)) sub("^[^=]*=", "", arg) else NULL
		isbool <- function(k) k %in% nms[type == "b"]
		if (is.null(value)) {
			if (isbool(key)) return(set(key, "true"))
			if (isbool(sub("^no", "", key))) return(set(sub("^no", "", key), "false"))
			if (isbool(sub("^dont", "", key))) return(set(sub("^dont", "", key), "false"))
			# for example "logistic" for "outputformat=logistic"
			i <- which(sapply(strsplit(allowed, "|", fixed=TRUE), function(a) key %in% a))
			if (key != "" && length(i) > 0) return(set(nms[i[1]], key))
			return(FALSE)
		}
		if (key == "setfeaturebeta") {
			v <- strsplit(value, ":", fixed=TRUE)[[1]]
			b <- if (length(v) == 2) suppressWarnings(as.numeric(v[2])) else NA
			if (is.na(b)) return(FALSE)
			featurebeta[v[1]] <<- b
			return(TRUE)
		}
		if (key %in% nms) return(set(key, value))
		FALSE
	}

	args <- trimws(as.character(unlist(args)))
	args <- args[args != ""]
	i <- 1
	while (i <= length(args)) {
		arg <- args[i]
		if (substr(arg, 1, 1) == "-") {
			key <- if (nchar(arg) == 2) nms[tab[, "flag"] == substr(arg, 2, 2)] else NULL
			if (length(key) != 1) {
				bad <- c(bad, arg)
			} else if (type[key] == "b") {
				# a flag switches the current value
				par[[key]] <- !par[[key]]
			} else {
				i <- i + 1
				if ((i > length(args)) || !set(key, args[i])) bad <- c(bad, arg)
			}
		} else if (!parse(arg)) {
			bad <- c(bad, arg)
		}
		i <- i + 1
	}
	if (length(bad) > 0) {
		stop("args not understood:\n", paste(bad, collapse=", "), call.=FALSE)
	}

	changed <- nms[!mapply(identical, par, defaults)]
	changed <- c(changed, names(toggles)[lengths(toggles) > 0])
	if ("manualreplicates" %in% changed) {
		stop("'manualreplicates' cannot be used because there is only one set of presence records. Use 'replicates', or fit a model for each set", call.=FALSE)
	}
	no <- changed[changed %in% nms[tab[, "status"] == "x"]]
	if (length(no) > 0) {
		stop("only supported with java=TRUE: ", paste(no, collapse=", "), call.=FALSE)
	}
	par$featurebeta <- featurebeta
	par$exponent <- FALSE
	par$layertype <- toggles$togglelayertype
	par$layerselected <- toggles$togglelayerselected
	par$given <- given
	par$changed <- par[setdiff(changed, names(toggles))]
	par
}


.mx_predict_args <- function(args, fix) {
	par <- .mx_args(args)
	par$fix <- fix
	# QUIRK 18
	par$cumulative <- par$outputformat == "cumulative"
	if (par$cumulative) {
		if (!(18 %in% fix)) {
			stop("predict does not support 'outputformat=cumulative' for this model. See argument 'fix' in ?MaxEnt", call.=FALSE)
		}
		par$outputformat <- "raw"
	}
	# QUIRK 17
	if (17 %in% fix) return(par)
	i <- names(par$changed) %in% c("extrapolate", "minclamping", "fadebyclamping")
	if (any(i)) {
		warning("these arguments have no effect: ", paste(names(par$changed)[i], collapse=", "), call.=FALSE)
		par$extrapolate <- TRUE
		par$minclamping <- par$fadebyclamping <- FALSE
	}
	par
}


.mx_toggle <- function(x, toggle) {
	out <- rep(FALSE, length(x))
	for (i in toggle) {
		j <- x == i
		if (!any(j)) warning("there is no variable '", i, "'", call.=FALSE)
		out[j] <- !out[j]
	}
	out
}


# "raw2cum" has the raw and cumulative values for the background
.mx_predict <- function(lambdas, x, par, raw2cum) {
	p <- .maxent_predict_cpp(lambdas, x, colnames(x), par)
	if (par$cumulative) {
		p <- stats::approx(c(0, raw2cum[,1]), c(0, raw2cum[,2]), p, rule=2, ties=max)$y
	}
	p
}


# Find the records without missing data. There may be a value that indicates missing data.
.mx_hasdata <- function(x, nodata, what) {
	i <- rowSums(x == nodata) > 0
	if (any(i)) {
		warning(sum(i), " ", what, " records with nodata value ", nodata, " were removed", call.=FALSE)
	}
	!i
}


.mx_testfile <- function(f, vars, nodata) {
	if (!file.exists(f)) stop("file does not exist: ", f, call.=FALSE)
	d <- utils::read.csv(f, check.names=FALSE)
	if (!all(vars %in% names(d)[-c(1:3)])) {
		stop("variables are missing in ", f, call.=FALSE)
	}
	d <- d[trimws(d[[1]]) == "species", , drop=FALSE]
	if (nrow(d) == 0) stop("there are no records for 'species' in ", f, call.=FALSE)
	d <- as.matrix(d[, vars, drop=FALSE])
	d[.mx_hasdata(d, nodata, "test"), , drop=FALSE]
}


# "pv" and "av" have the values for the presence and background locations, "factors" the names of the
# categorical variables. "fix" the numbers of the quirks
# to fix. "biastype" says how to use the sampling bias (0, 3 or 7) and "pb" and "ab" are the bias for "pv" and "av".
# Writes the output files to "path" and returns, for each replicate, the raw and cumulative values
# for the background (these are only computed if they are needed for predict)
.mx_fit <- function(pv, av, factors, args, path, fix, biastype=0L, pb=NULL, ab=NULL) {

	par <- .mx_args(args)
	par$biastype <- biastype
	pb <- as.numeric(pb)
	ab <- as.numeric(ab)
	par$fix <- fix
	# QUIRK 2: continue until the model has converged, unless the user set these values
	if (2 %in% fix) {
		if (!("maximumiterations" %in% par$given)) par$maximumiterations <- 10000L
		if (!("convergencethreshold" %in% par$given)) par$convergencethreshold <- 0.000001
	}

	# as in Java, variables are sorted by name
	vars <- sort(colnames(pv), method="radix")
	vars <- vars[!.mx_toggle(vars, par$layerselected)]
	if (length(vars) == 0) stop("no variables selected", call.=FALSE)
	i <- grepl("[*=<'`,]|\\^2|\\^p|__rev$", vars)
	if (any(i)) {
		stop("these variable names cannot be used: ", paste(vars[i], collapse=", "), call.=FALSE)
	}
	iscat <- .mx_toggle(vars, c(factors, par$layertype))

	pv <- as.matrix(pv[, vars, drop=FALSE])
	av <- as.matrix(av[, vars, drop=FALSE])
	if (!(is.numeric(pv) && is.numeric(av))) stop("all variables must be numeric or factor", call.=FALSE)
	if (par$allowpartialdata) {
		pv[pv == par$nodata] <- NA
		i <- rowSums(!is.na(pv)) > 0
	} else {
		i <- .mx_hasdata(pv, par$nodata, "presence")
	}
	pv <- pv[i, , drop=FALSE]
	if (biastype > 0) pb <- pb[i]
	i <- .mx_hasdata(av, par$nodata, "background")
	av <- av[i, , drop=FALSE]
	if (biastype > 0) ab <- ab[i]
	storage.mode(pv) <- "double"
	storage.mode(av) <- "double"
	np <- nrow(pv)
	if (np == 0) stop("there are no presence records", call.=FALSE)
	if (nrow(av) == 0) stop("there are no background records", call.=FALSE)

	reps <- par$replicates
	type <- par$replicatetype
	tst <- pv[0, , drop=FALSE]
	usefile <- par$testsamplesfile != ""
	if (reps > 1) {
		if (type == "crossvalidate") {
			par$randomtestpoints <- 0L
		} else {
			if (usefile) stop("'testsamplesfile' can only be used without replicates", call.=FALSE)
			if ((type == "subsample") && (par$randomtestpoints <= 0)) {
				stop("subsampled replicates require nonzero 'randomtestpoints'", call.=FALSE)
			}
			par$randomseed <- TRUE
		}
	}
	# with randomseed, the seed comes from R such that set.seed can be used
	seed <- if (par$randomseed) floor(stats::runif(1) * 2^31) else NULL
	if (reps > 1) {
		splits <- .maxent_split(np, reps, type, par$randomtestpoints, if (is.null(seed)) 0 else seed)
		reps <- length(splits)
	} else if (usefile) {
		tst <- .mx_testfile(par$testsamplesfile, vars, par$nodata)
		storage.mode(tst) <- "double"
		splits <- list(list(train=1:np, test=NULL))
	} else {
		splits <- .maxent_split(np, 1, "single", par$randomtestpoints, if (is.null(seed)) 11111 else seed)
	}
	hastest <- (reps > 1 && type == "crossvalidate") || par$randomtestpoints > 0

	results <- curves <- raw2cum <- vector("list", reps)
	for (i in 1:reps) {
		s <- splits[[i]]
		if (length(s$train) == 0) stop("there are no training records", call.=FALSE)
		if (hastest) {
			# only use complete records for testing
			s$test <- s$test[stats::complete.cases(pv[s$test, , drop=FALSE])]
			if (length(s$test) == 0) stop("there are no test records", call.=FALSE)
			tst <- pv[s$test, , drop=FALSE]
		}
		trn <- pv[s$train, , drop=FALSE]
		trb <- if (biastype > 0) pb[s$train] else pb
		if (anyNA(trn)) {
			empty <- colSums(!is.na(trn)) == 0
			if (any(empty)) stop("the presence records have no data for: ", paste(vars[empty], collapse=", "), call.=FALSE)
		}
		name <- if (reps > 1) paste0("species_", i-1) else "species"
		m <- .maxent_fit(trn, av, tst, trb, ab, vars, iscat, par, TRUE)
		# QUIRK 21
		if (!is.null(m$presencedata)) trn[] <- m$presencedata
		.mx_write(m, name, path, par, trn, av, iscat, s, usefile)
		curves[i] <- list(.mx_curves(m, trn, av, iscat, par, trb, ab))
		html <- if (reps > 1) paste0("maxent_", i-1, ".html") else "maxent.html"
		.mx_report(m, name, file.path(path, html), par, nrow(trn), nrow(tst), curves[[i]])
		results[[i]] <- m$results
		raw2cum[[i]] <- m$raw2cum
	}

	nms <- c("Species", m$names)
	results <- do.call(rbind, results)
	if (reps > 1) {
		results <- cbind(paste0("species_", 1:reps - 1), results)
		# QUIRK 14: averages of rounded values
		avg <- apply(results[, -1, drop=FALSE], 2, function(x) {
			x <- suppressWarnings(as.numeric(x))
			total <- 0
			for (v in x) total <- total + v
			if (is.na(total)) "" else if (14 %in% fix) format(total / reps, digits=15) else sprintf("%.4f", total / reps)
		})
		.mx_report_replicates(results[, -1], m$names, vars, file.path(path, "maxent.html"), par, curves)
		results <- rbind(results, c("species (average)", avg))
	} else {
		results <- cbind("species", results)
	}
	i <- grepl(",", nms)
	nms[i] <- paste0("\"", nms[i], "\"")
	writeLines(c(paste(nms, collapse=","), apply(results, 1, paste, collapse=",")), file.path(path, "maxentResults.csv"))
	raw2cum
}


.mx_write <- function(m, name, path, par, trn, av, iscat, split, usefile) {

	fname <- function(x) file.path(path, paste0(name, x))
	csv <- function(d, f) utils::write.csv(d, fname(f), row.names=FALSE, quote=FALSE)

	writeLines(m$lambdas, fname(".lambdas"))
	writeLines(m$omission, fname("_omission.csv"))

	prob <- if (par$outputformat == "logistic") "Logistic" else "Cloglog"
	d <- m$presence
	xy <- split$train
	kind <- rep("train", nrow(d))
	if (nrow(m$test) > 0) {
		d <- rbind(d, m$test)
		xy <- c(xy, if (usefile) 1:nrow(m$test) else split$test)
		kind <- c(kind, rep("test", nrow(m$test)))
	}
	d <- data.frame(xy, xy, kind, d)
	names(d) <- c("X", "Y", "Test or train", "Raw prediction", "Cumulative prediction", paste(prob, "prediction"))
	# there is no prediction for records with missing values
	d <- d[!is.na(d[[4]]), ]
	csv(d, "_samplePredictions.csv")

	d <- data.frame(colnames(trn), tolower(iscat), .mx_averages(m, trn, av, iscat))
	names(d) <- c("Predictor variable", "Categorical", "Sample average")
	csv(d, "_sampleAverages.csv")

	b <- m$background
	xy <- 1:nrow(b)
	if (par$outputgrids) {
		v <- switch(par$outputformat, raw=b$raw, cumulative=b$cumulative, b$probability)
		d <- data.frame(xy, xy, signif(v, 8))
		names(d) <- c("x", "y", paste(name, par$outputformat, "values"))
		csv(d, ".csv")
	}
	if (par$writebackgroundpredictions) {
		d <- data.frame(x=xy, y=xy, raw=signif(b$raw, 6), cumulative=round(b$cumulative, 9), round(b$probability, 9))
		names(d)[5] <- prob
		csv(d, "_backgroundPredictions.csv")
	}
}


# The mean, or for a categorical variable the most common class, for the presences
.mx_averages <- function(m, trn, av, iscat) {
	sapply(seq_along(iscat), function(i) {
		if (!iscat[i]) return(mean(trn[,i], na.rm=TRUE))
		u <- sort(unique(c(av[,i], trn[m$added, i])))
		u[which.max(tabulate(match(trn[,i], u), length(u)))]
	})
}


# ---- response curves ----

# The response to variable i. The other variables have the values in "avg"
.mx_curve <- function(lambdas, vars, i, avg, x, cat, par, raw2cum) {
	if (cat) {
		steps <- sort(unique(x))
		zero <- steps[1] - 1
	} else {
		r <- range(x)
		e <- if (r[1] == r[2]) 0.1 else (r[2] - r[1]) / 10
		steps <- seq(r[1] - e, r[2] + e, length.out=501)
		zero <- steps[1]
	}
	d <- matrix(avg, nrow=length(steps)+1, ncol=length(vars), byrow=TRUE)
	d[,i] <- c(zero, steps)
	cumulative <- par$outputformat == "cumulative"
	if (cumulative) par$outputformat <- "raw"
	par$exponent <- par$responsecurvesexponent
	y <- .maxent_predict_cpp(lambdas, d, vars, par)
	if (par$exponent) {
		y <- y - y[1]
	} else if (cumulative) {
		y <- stats::approx(raw2cum$raw, raw2cum$cumulative, y, rule=2, ties=max)$y
	}
	data.frame(x=steps, y=y[-1])
}


.mx_curves <- function(m, trn, av, iscat, par, trb, ab) {
	if (!par$responsecurves) return(NULL)
	vars <- colnames(trn)
	avg <- .mx_averages(m, trn, av, iscat)
	# the background with the added presences
	pts <- rbind(av, trn[m$added, , drop=FALSE])
	if (length(trb) > 0) ab <- c(ab, trb[m$added])
	par1 <- par
	par1$addsamplestobackground <- FALSE
	marginal <- only <- list()
	for (i in seq_along(vars)) {
		marginal[[i]] <- .mx_curve(m$lambdas, vars, i, avg, pts[,i], iscat[i], par, m$background)
		if (par$linear || par$quadratic || par$threshold || par$hinge) {
			# a model with only this variable
			one <- try(.maxent_fit(trn[, i, drop=FALSE], pts[, i, drop=FALSE], trn[0, i, drop=FALSE], trb, ab, vars[i], iscat[i], par1, FALSE), silent=TRUE)
			if (inherits(one, "try-error")) next
			raw <- par1
			raw$outputformat <- "raw"
			raw <- .maxent_predict_cpp(one$lambdas, pts[, i, drop=FALSE], vars[i], raw)
			raw2cum <- data.frame(raw=sort(raw), cumulative=100 * cumsum(sort(raw)) / sum(raw))
			only[[i]] <- .mx_curve(one$lambdas, vars[i], 1, 0, pts[,i], iscat[i], par, raw2cum)
		}
	}
	list(vars=vars, iscat=iscat, marginal=marginal, only=only)
}


# ---- the report ----

.mx_png <- function(path, f, fun, width=700, height=450) {
	dir.create(file.path(path, "plots"), showWarnings=FALSE)
	f <- paste0("plots/", gsub("[\\\\/:*?\"<>|]", "_", f), ".png")
	cur <- grDevices::dev.cur()
	ok <- try({
		grDevices::png(file.path(path, f), width=width, height=height)
		on.exit({
			grDevices::dev.off()
			if (cur > 1) grDevices::dev.set(cur)
		})
		fun()
	}, silent=TRUE)
	if (inherits(ok, "try-error")) return("<p>(this figure could not be made)</p>")
	paste0("<a href=\"", f, "\"><img src=\"", f, "\" width=\"", min(width, 600), "\"></a>")
}


.mx_escape <- function(x) {
	gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x)))
}


.mx_table <- function(d) {
	d[] <- lapply(d, function(x) .mx_escape(as.character(x)))
	h <- paste0("<tr>", paste0("<th>", .mx_escape(names(d)), "</th>", collapse=""), "</tr>")
	r <- apply(as.matrix(d), 1, function(x) paste0("<tr>", paste0("<td>", x, "</td>", collapse=""), "</tr>"))
	c("<table border=\"1\" cellpadding=\"3\" style=\"border-collapse:collapse\">", h, r, "</table>")
}


.mx_page <- function(f, title, body) {
	about <- paste0("<p>Created on ", format(Sys.time(), "%Y-%m-%d %H:%M"), " with the C++ version of MaxEnt 3.4.4 in 'predicts' version ",
		utils::packageVersion("predicts"), ".</p>")
	writeLines(c("<!DOCTYPE html>", "<html><head><meta charset=\"utf-8\">", paste0("<title>", title, "</title>"),
		"<style>body {font-family: sans-serif; max-width: 1000px; margin: 20px auto;} td {text-align: right;} td:first-child {text-align: left;}</style>",
		"</head><body>", paste0("<h1>", title, "</h1>"), about, body, "</body></html>"), f, useBytes=TRUE)
}


.mx_settings <- function(par) {
	x <- par$changed
	if (length(par$fix) > 0) x$fix <- paste(par$fix, collapse=", ")
	if (length(x) == 0) return("<p>All settings had their default value.</p>")
	.mx_table(data.frame(setting=names(x), value=sapply(x, as.character)))
}


# to get a value from the results by its name
.mx_get <- function(names, results, x) {
	suppressWarnings(as.numeric(results[match(x, names)]))
}


.mx_jackplot <- function(without, only, all, vars, xlab) {
	n <- length(vars)
	old <- graphics::par(mar=c(5, max(4, 1 + 0.6 * max(nchar(c("all variables", vars)))), 2, 1), las=1)
	on.exit(graphics::par(old))
	v <- rbind(c(all, only[n:1]), c(NA, without[n:1]))
	r <- range(0, v, na.rm=TRUE)
	cols <- c("blue", "turquoise")
	graphics::barplot(v, beside=TRUE, horiz=TRUE, names.arg=c("all variables", vars[n:1]), xlab=xlab, xlim=r + c(0, 0.3 * diff(r)),
		col=rbind(c("red", rep(cols[1], n)), cols[2]))
	graphics::legend("bottomright", c("with only variable", "without variable", "with all variables"), fill=c(cols, "red"), bty="n")
}


.mx_jackreport <- function(names, results, vars, path, name) {
	out <- NULL
	kinds <- list(c("Training gain", "Regularized training gain", "jacknife"), c("Test gain", "Test gain", "jacknife_test"), c("AUC", "Test AUC", "jacknife_auc"))
	for (k in kinds) {
		without <- .mx_get(names, results, paste(k[1], "without", vars))
		only <- .mx_get(names, results, paste(k[1], "with only", vars))
		if (all(is.na(c(without, only)))) next
		all <- .mx_get(names, results, k[2])
		out <- c(out, "<p>", .mx_png(path, paste0(name, "_", k[3]), function() {
			.mx_jackplot(without, only, all, vars, tolower(k[2]))
		}, height=150 + 45 * length(vars)), "</p>")
	}
	if (is.null(out)) return(NULL)
	c("<h2>Jackknife of variable importance</h2>", "<p>Results for models without a variable, and for models with only that variable.</p>", out)
}


.mx_curvereport <- function(curves, path, name, par) {
	if (is.null(curves)) return(NULL)
	ylab <- if (par$responsecurvesexponent) "log contribution to raw prediction" else paste(par$outputformat, "output")
	ylim <- if (par$responsecurvesexponent) NULL else switch(par$outputformat, raw=NULL, cumulative=c(0, 100), c(0, 1))
	fig <- function(d, v, cat, suffix) {
		if (is.null(d)) return(NULL)
		.mx_png(path, paste0(name, "_", v, suffix), function() {
			hassd <- !is.null(d$sd)
			lim <- if (is.null(ylim)) range(d$y, if (hassd) c(d$y - d$sd, d$y + d$sd), na.rm=TRUE) else ylim
			if (cat) {
				b <- graphics::barplot(d$y, names.arg=d$x, xlab=v, ylab=ylab, ylim=range(0, lim), las=1)
				if (hassd) graphics::segments(b, d$y - d$sd, b, d$y + d$sd, col="blue", lwd=2)
			} else {
				plot(d$x, d$y, type="n", xlab=v, ylab=ylab, ylim=lim, las=1)
				if (hassd) graphics::polygon(c(d$x, rev(d$x)), c(d$y - d$sd, rev(d$y + d$sd)), col="lightblue", border=NA)
				graphics::lines(d$x, d$y, col="red", lwd=2)
			}
		}, 480, 360)
	}
	figs <- function(x, suffix) {
		unlist(lapply(seq_along(x), function(i) fig(x[[i]], curves$vars[i], curves$iscat[i], suffix)))
	}
	out <- c("<h2>Response curves</h2>",
		"<p>The change in the prediction when a variable is changed, and the other variables have their average value for the presences.</p>",
		gsub("width=\"480\"", "width=\"300\"", figs(curves$marginal, "")))
	if (length(curves$only) > 0) {
		out <- c(out, "<p>The predictions of models that only use a single variable.</p>",
			gsub("width=\"480\"", "width=\"300\"", figs(curves$only, "_only")))
	}
	out
}


.mx_report <- function(m, name, f, par, ntrain, ntest, curves) {

	path <- dirname(f)
	get <- function(x) .mx_get(m$names, m$results, x)
	hastest <- ntest > 0
	fmt <- function(x) formatC(x, digits=3, format="f")
	vars <- sub(" contribution$", "", grep(" contribution$", m$names, value=TRUE))

	stats <- c("Regularized training gain", "Unregularized training gain", "Training AUC", "Test gain", "Test AUC", "AUC Standard Deviation", "Entropy")
	stats <- stats[stats %in% m$names]
	out <- c(paste0("<p>", ntrain, " presence records were used for training", if (hastest) paste0(", and ", ntest, " for testing"),
		". ", get("#Background points"), " points were used to determine the MaxEnt distribution (background and added presence points).</p>"),
		.mx_table(data.frame(statistic=stats, value=fmt(get(stats)))))
	niter <- get("Iterations")
	if (niter >= par$maximumiterations) {
		out <- c(out, paste0("<p>The algorithm was terminated after ", niter, " iterations, before it converged.</p>"))
	} else {
		out <- c(out, paste0("<p>The algorithm converged after ", niter, " iterations.</p>"))
	}

	if (par$plots) {
		cv <- m$curve
		out <- c(out, "<h2>Omission and predicted area</h2>", .mx_png(path, paste0(name, "_omission"), function() {
			plot(cv$cumulative, cv$area, type="l", col="red", lwd=2, xlim=c(0, 100), ylim=c(0, 1), las=1, xlab="Cumulative threshold", ylab="Fractional value")
			graphics::lines(cv$cumulative, cv$training, col="blue", lwd=2)
			if (hastest) graphics::lines(cv$cumulative, cv$test, col="turquoise", lwd=2)
			graphics::lines(c(0, 100), c(0, 1))
			i <- c(TRUE, TRUE, hastest, TRUE)
			graphics::legend("top", c("fraction of background predicted", "omission on training data", "omission on test data", "predicted omission")[i],
				col=c("red", "blue", "turquoise", "black")[i], lwd=2, bty="n")
		}), "<h2>Receiver operating characteristic</h2>",
		paste0("<p>Specificity is computed with the predicted area, not with true absences. If the test data are drawn from the MaxEnt distribution, the maximum possible test AUC is ", fmt(m$maxauc), ".</p>"),
		.mx_png(path, paste0(name, "_roc"), function() {
			plot(c(1, cv$area, 0), c(1, 1-cv$training, 0), type="l", col="red", lwd=2, xlim=c(0, 1), ylim=c(0, 1), las=1,
				xlab="1 - Specificity (fractional predicted area)", ylab="Sensitivity (1 - omission rate)")
			if (hastest) graphics::lines(c(1, cv$area, 0), c(1, 1-cv$test, 0), col="blue", lwd=2)
			graphics::lines(0:1, 0:1)
			graphics::legend("bottomright", c(paste0("training data (AUC = ", fmt(get("Training AUC")), ")"),
				if (hastest) paste0("test data (AUC = ", fmt(get("Test AUC")), ")"), "random prediction (AUC = 0.5)"),
				col=c("red", if (hastest) "blue", "black"), lwd=2, bty="n")
		}))
	}

	prob <- if (par$outputformat == "logistic") "Logistic" else "Cloglog"
	thr <- sub(" cumulative threshold$", "", grep(" cumulative threshold$", m$names, value=TRUE))
	d <- data.frame(thr, fmt(get(paste(thr, "cumulative threshold"))), fmt(get(paste(thr, prob, "threshold"))),
		fmt(get(paste(thr, "area"))), fmt(get(paste(thr, "training omission"))))
	names(d) <- c("Threshold", "Cumulative", prob, "Fractional predicted area", "Training omission rate")
	if (hastest) {
		d[["Test omission rate"]] <- fmt(get(paste(thr, "test omission")))
		d[["P-value"]] <- signif(get(paste(thr, "binomial probability")), 4)
	}
	out <- c(out, "<h2>Thresholds</h2>", .mx_table(d))

	out <- c(out, .mx_contribreport(m$names, m$results, vars))
	out <- c(out, .mx_jackreport(m$names, m$results, vars, path, name))
	out <- c(out, .mx_curvereport(curves, path, name, par))

	out <- c(out, "<h2>Settings</h2>", .mx_settings(par),
		paste0("<p>Feature types used: ", paste(m$featuretypes, collapse=", "), ".</p>"),
		paste0("<p>Regularization values: ", paste(names(m$betas), fmt(m$betas), collapse=", "), ".</p>"),
		"<h2>Files</h2>", "<ul>", paste0("<li><a href=\"", c(paste0(name, c(".lambdas", "_omission.csv", "_samplePredictions.csv")), "maxentResults.csv"), "\">",
			c("The coefficients of the model", "Omission and predicted area", "Predictions for the presence locations", "All results"), "</a></li>"), "</ul>")
	.mx_page(f, "MaxEnt model", out)
}


.mx_contribreport <- function(names, results, vars) {
	d <- data.frame(Variable=vars, .mx_get(names, results, paste(vars, "contribution")), .mx_get(names, results, paste(vars, "permutation importance")))
	names(d)[2:3] <- c("Percent contribution", "Permutation importance")
	d <- d[order(-d[[2]]), ]
	d[2:3] <- round(d[2:3], 1)
	c("<h2>Variable contributions</h2>", .mx_table(d))
}


.mx_report_replicates <- function(results, names, vars, f, par, curves) {
	path <- dirname(f)
	n <- nrow(results)
	x <- suppressWarnings(matrix(as.numeric(results), nrow=n))
	avg <- colMeans(x)
	type <- c(crossvalidate="cross-validation", bootstrap="bootstrap", subsample="subsample")[par$replicatetype]
	stats <- c("Regularized training gain", "Training AUC", "Test gain", "Test AUC", "Entropy")
	i <- match(stats[stats %in% names], names)
	out <- c(paste0("<p>Summary of ", n, " ", type, " models: ",
		paste0("<a href=\"maxent_", 1:n-1, ".html\">[", 1:n-1, "]</a>", collapse=" "), "</p>"),
		.mx_table(data.frame(statistic=names[i], mean=round(avg[i], 3), "standard deviation"=round(apply(x[,i,drop=FALSE], 2, stats::sd), 3), check.names=FALSE)),
		.mx_contribreport(names, avg, vars), .mx_jackreport(names, avg, vars, path, "species"))

	if (par$responsecurves) {
		# the mean and standard deviation of the curves
		combine <- function(what) {
			lapply(seq_along(vars), function(i) {
				if (length(curves[[1]][[what]]) < i) return(NULL)
				d <- lapply(curves, function(x) x[[what]][[i]])
				if (any(sapply(d, is.null))) return(NULL)
				if (curves[[1]]$iscat[i]) {
					at <- sort(unique(unlist(lapply(d, function(x) x$x))))
					y <- sapply(d, function(x) x$y[match(at, x$x)])
				} else {
					r <- range(sapply(d, function(x) range(x$x)))
					at <- seq(r[1], r[2], length.out=501)
					y <- sapply(d, function(x) stats::approx(x$x, x$y, at, rule=2)$y)
				}
				y <- matrix(y, nrow=length(at))
				data.frame(x=at, y=rowMeans(y, na.rm=TRUE), sd=apply(y, 1, stats::sd, na.rm=TRUE))
			})
		}
		m <- curves[[1]]
		m$marginal <- combine("marginal")
		m$only <- combine("only")
		out <- c(out, .mx_curvereport(m, path, "species", par))
	}
	out <- c(out, "<h2>Settings</h2>", .mx_settings(par), "<p><a href=\"maxentResults.csv\">All results</a></p>")
	.mx_page(f, "Replicated MaxEnt model", out)
}
