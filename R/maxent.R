# Author: Robert J. Hijmans, r.hijmans@gmail.com
# Date: 2009-2021
# Version 0.1
# Licence GPL v3

setClass("MaxEnt_model",
	contains = "SDM",
	representation (
		lambdas  = "vector",
		results = "matrix",
		path = "character",
		html = "character",
		levels = "list",
		java = "logical",
		fix = "integer",
		cumulative = "matrix"
	),	
	prototype (	
		lambdas = as.vector(NA),
		results = as.matrix(NA),
		path = "",
		html = "",
		levels = list(),
		java = TRUE,
		fix = integer(0),
		cumulative = matrix(0, 0, 2)
	),
)


setClass("MaxEnt_model_replicates",
	representation (
		models  = "list",
		results = "matrix",
		html = "character"
	),	
	prototype (	
		models = list(),
		results = as.matrix(NA),
		html = ""
	),
)


.getMeVersion <- function(...) {}

setMethod("MaxEnt", signature(x="missing", p="missing"), 
	function(x, p, silent=FALSE, java=FALSE, fix=TRUE, ...) {

		if (!java) {
			fix <- .mx_get_fix(fix)
			if (!silent) {
				message("This is the C++ version of MaxEnt 3.4.4", if (length(fix) > 0) ", with corrections")
			}
			return(invisible(TRUE))
		}

		if (is.null(getOption("predicts_rJavaLoaded"))) {
			# to avoid trouble on macs
			Sys.setenv(NOAWT=TRUE)
			if ( requireNamespace("rJava") ) {
				rJava::.jpackage("predicts")
				options(predicts_rJavaLoaded=TRUE)
			} else {
				if (!silent) {
					message("Cannot load rJava")			
				}
				return(FALSE)
			}
		}

		if (is.null(getOption("predicts_maxent"))) {
			mxe <- rJava::.jnew("meversion") 
			v <- try(rJava::.jcall(mxe, "S", "meversion"), silent=TRUE)
			if (inherits(v, "try-error")) {
				if (!silent) {
					message("MaxEnt_model is missing or incompatible with your version of Java")
				}
				return(FALSE)
			} else if (v == "3.3.3a") {
				if (!silent) {
					message("This is not a compatible version of Maxent")
				}
				return(FALSE)
			}
			options(predicts_maxent=v)
		} else {
			v = getOption("predicts_maxent")
		}
		if (!silent) {
			message(paste("This is the Java version of MaxEnt", v))
		}
		invisible(TRUE)
	}
)



.getMatrix <- function(x) {
	if (inherits(x, "SpatVector")) {
		x <- geom(x)[,c("x", "y"), drop=FALSE]
	} 
	if (inherits(x, "data.frame")) {
		x <- as.matrix(x)
	}
	if (!inherits(x, "matrix" )) {
		stop("data should be  a matrix, data.frame, or SpatVector")
	}
	if (dim(x)[2] != 2) {
		stop("presence or background coordinates data should be a matrix or data.frame with 2 columns" ) 	
	}
	colnames(x) <- c("x", "y")
	return(x)
} 


.maxentFailedMsg <- function(dirout) {
	logf <- file.path(dirout, "maxent.log")
	if (!file.exists(logf)) {
		return(paste0("MaxEnt failed (no log file at '", logf, "')"))
	}
	lines <- tryCatch(readLines(logf, warn=FALSE), error=function(e) character())
	errlines <- grep("^(Error|Exception)", lines, value=TRUE)
	if (length(errlines) > 0) {
		return(paste0("MaxEnt failed:\n  ", paste(errlines, collapse="\n  "),
			"\n(full log: '", logf, "')"))
	}
	if (length(lines) == 0) {
		return(paste0("MaxEnt failed (empty log at '", logf, "')"))
	}
	n <- min(20, length(lines))
	paste0("MaxEnt failed. Tail of '", logf, "':\n  ",
		paste(utils::tail(lines, n), collapse="\n  "))
}

.get_path <- function(path) {
	if (!is.null(path)) {
		path <- trimws(path)
		dir.create(path, recursive=TRUE, showWarnings=FALSE)
		if (!dir.exists(path)) {
			stop("cannot create output directory: ", path)
		}
	} else {
		path <- .meTmpDir()
		f <- paste(round(stats::runif(10)*10), collapse="")
		path <- paste(path, "/", f, sep="")
		dir.create(path, recursive=TRUE, showWarnings=FALSE)
		if (!dir.exists(path)) {
			stop("cannot create output directory: ", f)
		}
	}
	#file.remove(file.path(path, "maxent.html"))
	path
}


.me_lower <- function(args) {
	tolower(trimws(as.character(unlist(args))))
}


# The sampling bias must be supplied as data, not as a file name.
.me_check_args <- function(args) {
	args <- trimws(as.character(unlist(args)))
	i <- grep("^-*biasfile", args, ignore.case=TRUE)
	if (length(i) > 0) {
		stop("'", args[i[1]], "' cannot be used in 'args'. Use argument 'biasfile' instead, with a SpatRaster.\nFor example: MaxEnt(x, p, biasfile=rast(\"bias.tif\"))", call.=FALSE)
	}
	i <- grep("^(factorbiasout|priordistribution|debiasaverages)=", args, ignore.case=TRUE)
	i <- i[!(tolower(sub("^[^=]*=", "", args[i])) %in% c("true", "false"))]
	if (length(i) > 0) {
		key <- tolower(sub("=.*", "", args[i[1]]))
		stop("'", args[i[1]], "' cannot be used in 'args'. Use argument 'biasfile' for the bias, with a SpatRaster.\nFor example: MaxEnt(x, p, biasfile=rast(\"bias.tif\"), args=\"", key, "\")", call.=FALSE)
	}
}


# Is a boolean argument used?
.me_has_arg <- function(args, name) {
	args <- .me_lower(args)
	i <- args[args %in% c(name, paste0(name, "=true"), paste0(name, "=false"), paste0(c("no", "dont"), name))]
	length(i) > 0 && (utils::tail(i, 1) %in% c(name, paste0(name, "=true")))
}


# How to use the sampling bias. 0: to sample the background, 3: factor it out, 7: debias averages.
.me_biastype <- function(args, java) {
	args <- .me_lower(args)
	type <- NULL
	i <- grep("^biastype=", args)
	if (length(i) > 0) {
		type <- sub("^biastype=", "", utils::tail(args[i], 1))
		if (!(type %in% c("0", "3", "7"))) stop("'biastype' must be 0, 3 or 7", call.=FALSE)
	}
	if (any(sapply(c("factorbiasout", "priordistribution", "biasisbayesianprior"), function(i) .me_has_arg(args, i)))) type <- c(type, 3)
	if (.me_has_arg(args, "debiasaverages")) type <- c(type, 7)
	type <- unique(as.integer(type))
	if (length(type) > 1) stop("the bias can only be used in one way. See 'biasfile' in ?MaxEnt", call.=FALSE)
	if (length(type) == 0) return(0L)
	if (java && type > 0) {
		stop("a sampling bias can only be factored out, or used to debias averages, with java=FALSE", call.=FALSE)
	}
	type
}

# Which records can be used? With "partial", presences can have some missing values
.me_use <- function(x, partial) {
	if (partial) rowSums(!is.na(x)) > 0 else stats::complete.cases(x)
}


.me_check_bias <- function(bias) {
	if (!is.numeric(bias)) stop("the bias must be numeric", call.=FALSE)
	if (any(bias <= 0, na.rm=TRUE)) stop("the bias must be positive", call.=FALSE)
}


.biasBackground <- function(x, nbg, biasfile, path) {
	if (!inherits(biasfile, "SpatRaster")) {
		stop("'biasfile' must be a SpatRaster")
	}
	biasfile <- biasfile[[1]]
	compareGeom(biasfile, x[[1]], stopOnError=TRUE)
	bpts <- spatSample(biasfile, nbg, method="weights", na.rm=TRUE, as.points=TRUE, values=FALSE, warn=FALSE)
	utils::write.csv(crds(bpts), file.path(path, "background_locations.csv"), row.names=FALSE)
	av <- extract(x, bpts, ID=FALSE)
	stats::na.omit(av)
}


#factors=NULL, 
setMethod("MaxEnt", signature(x="SpatRaster", p="ANY"), 
	function(x, p, a=NULL, removeDuplicates=TRUE, nbg=10000, biasfile=NULL, args=NULL, path=NULL, java=FALSE, fix=TRUE, ...) {

		.me_check_args(args)
		biastype <- .me_biastype(args, java)
		partial <- .me_has_arg(args, "allowpartialdata")
		nv <- nlyr(x)
		if (biastype > 0) {
			# the bias is used to fit the model, and not to sample the background
			if (!inherits(biasfile, "SpatRaster")) {
				stop("'biasfile' must be a SpatRaster. It is needed because of the 'args' that you use", call.=FALSE)
			}
			bias <- biasfile[[1]]
			compareGeom(bias, x[[1]], stopOnError=TRUE)
			names(bias) <- ".bias"
			x <- c(x, bias)
			biasfile <- NULL
		}
		path <- .get_path(path)

		p <- predicts:::.getMatrix(p)
		if (removeDuplicates) {
			cells <- unique(cellFromXY(x, p))
			pv <- extract(x, cells)
		} else {
			pv <- extract(x, p)
		}

		lpv <- nrow(pv)
		use <- .me_use(pv[, 1:nv, drop=FALSE], partial)
		if (biastype > 0) use <- use & !is.na(pv$.bias)
		pv <- pv[use, , drop=FALSE]
		nas <- lpv - nrow(pv)
		if (nas > 0) {
			if (nas >= 0.5 * lpv) {
				stop("more than half of the presence points have NA predictor values")
			} else {
				warning(nas, " (", round(100*nas/lpv,2), "%) of the presence points have NA predictor values")
			}
		} 
		
		if (!is.null(a) ) {
			if (!is.null(biasfile)) {
				stop("'biasfile' cannot be used as background points 'a' were supplied (draw 'a' with the bias grid as sampling weights?)") 
			}
			a <- .getMatrix(a)
			av <- extract(x, a)
			avr <- nrow(av)
			av <- stats::na.omit(av)
			nas <- length(as.vector(attr(av, "na.action")))
			if (nas > 0) {
				if (nas >= 0.5 * avr) {
					stop("more than half of the background points have NA predictor values")
				} else {
					warning(nas, " (", round(100*nas/avr, 2), "%) of the background points have NA predictor values")
				}
			}
		} else { 
		# (bias-weighted) random background
			if (is.null(nbg)) {
				nbg <- 10000 
			} else {
				if (nbg < 100) {
					stop("number of background points too low")
				} else if (nbg < 1000) {
					warning("number of background points is very low")
				}
			}
			if (is.null(biasfile)) {
				av <- spatSample(x, nbg, "random", na.rm=TRUE, warn=FALSE, as.points=TRUE)
				utils::write.csv(crds(av), file.path(path, "background_locations.csv"), row.names=FALSE)
				av <- values(av)
			} else {
				av <- .biasBackground(x, nbg, biasfile, path)
			}
			if (nrow(av) < 100) {
				stop("only got: ", nrow(av), " random background point values; is there a layer with many NA values?")
			}
			if (nrow(av) < 1000) {
				warning("only got: ", nrow(av), " random background point values; Small exent? Or is there a layer with many NA values?")
			}
		}
		
		# Signature = data.frame, missing

		v <- rbind(pv, av)
		
#		if (!is.null(factors)) {
#		  for (f in factors) {
#		    x[,f] <- factor(x[,f])
#		  }
#		}
		
		p <- c(rep(1, nrow(pv)), rep(0, nrow(av)))
		if (biastype > 0) {
			MaxEnt(v[, 1:nv, drop=FALSE], p, bias=v$.bias, path=path, args=args, java=java, fix=fix, ...)
		} else {
			MaxEnt(v, p, path=path, args=args, java=java, fix=fix, ...)
		}
	}
)


.getreps <- function(args) {
	if (is.null(args)) { return(1) } 
	args <- trimws(args)
	i <- which(substr(args,1,10) == "replicates")
	if (! isTRUE(i > 0)) {
		return(1)
	} else {
		i <- args[i]
		i <- strsplit(i, "=")[[1]][[2]]
		return(as.integer(i))
	}
}



# Adjust the report made by the Java software. The C++ version directly makes the final file
.maxent_html <- function(path, from, to, java) {
	f <- file.path(path, to)
	if (java) {
		html <- readLines(file.path(path, from))
		html[1] <- "<title>Maxent model</title>"
		html[2] <- "<CENTER><H1>Maxent model</H1></CENTER>"
		html[3] <- sub("model for species", "model result", html[3])
		newtext <- paste("using 'predicts' version ", utils::packageDescription("predicts")$Version, "& Maxent version")
		html[3] <- sub("using Maxent version", newtext, html[3])
		writeLines(html, f)
	}
	normalizePath(f)
}


setMethod("MaxEnt", signature(x="data.frame", p="numeric"), 
	function(x, p, args=NULL, path=NULL, silent=FALSE, java=FALSE, fix=TRUE, bias=NULL, ...) {
	
		.me_check_args(args)
		if (!is.null(list(...)$biasfile)) {
			stop("'biasfile' can only be used if 'x' is a SpatRaster. See argument 'bias'", call.=FALSE)
		}
		biastype <- .me_biastype(args, java)
		if (biastype > 0) {
			if (is.null(bias)) stop("argument 'bias' is needed because of the 'args' that you use", call.=FALSE)
			if (length(bias) != nrow(x)) stop("the length of 'bias' must be the number of rows of 'x'", call.=FALSE)
			.me_check_bias(bias)
		} else if (!is.null(bias)) {
			stop("'bias' can only be used together with args=\"factorbiasout\" or args=\"debiasaverages\"", call.=FALSE)
		}

		if (java) {
			if (!MaxEnt(silent=TRUE, java=TRUE)) {
				stop("cannot use the Java version of MaxEnt. Is Java installed, and the 'rJava' package?")
			}
			# only for the C++ version
			fix <- FALSE
		}
		fix <- .mx_get_fix(fix)

		use <- stats::complete.cases(x)
		if (.me_has_arg(args, "allowpartialdata")) {
			use <- use | (p == 1 & .me_use(x, TRUE))
		}
		use <- use & !is.na(p)
		if (biastype > 0) {
			use <- use & !is.na(bias)
			bias <- bias[use]
		}
		x <- x[use, , drop=FALSE]
		p <- p[use]

		me <- new("MaxEnt_model")
		me@java <- java
		me@fix <- fix

		me@presence <- x[p==1, ,drop=FALSE]
		me@absence <- x[p==0, ,drop=FALSE]

		factors <- names(x)[sapply(x, is.factor)]
		for (f in factors) {
			me@levels[[f]] <- levels(x[[f]])
			x[f] <- as.integer(x[[f]])
		}
		
		dirout <- .get_path(path)
		me@path <- dirout
		
		pv <- x[p==1, ,drop=FALSE]
		av <- x[p==0, ,drop=FALSE]
		#me@presence <- pv
		#me@absence <- av
		
		if (java) {
			# only with "allowpartialdata"
			nodata <- grep("nodata=", args, value=TRUE)
			nodata <- if (length(nodata) == 1) as.numeric(strsplit(nodata, "=")[[1]][2]) else -9999
			pv[is.na(pv)] <- nodata

			pv <- cbind(data.frame(species="species"), x=1:nrow(pv), y=1:nrow(pv), pv)
			av <- cbind(data.frame(species="background"), x=1:nrow(av), y=1:nrow(av), av)
		
			pfn <- paste(dirout, "/presence", sep="")
			afn <- paste(dirout, "/background", sep="")
			utils::write.csv(pv, file=pfn, row.names=FALSE)
			utils::write.csv(av, file=afn, row.names=FALSE)

			mxe <- rJava::.jnew("mebridge")
		
			names(args) = NULL
			replicates <- predicts:::.getreps(args) 
			args <- c("-z", args)

			# factors = NULL
			if (is.null(factors)) {
				str <- rJava::.jcall(mxe, "S", "fit", c("autorun", "-e", afn, "-o", dirout, "-s", pfn, args)) 
			} else {
				str <- rJava::.jcall(mxe, "S", "fit", c("autorun", "-e", afn, "-o", dirout, "-s", pfn, args), rJava::.jarray(factors))
			}
			if (!is.null(str)) {
				stop(paste0("args not understood:\n", str))
			}
		} else {
			raw2cum <- .mx_fit(pv, av, factors, args, dirout, fix, biastype, bias[p==1], bias[p==0])
			replicates <- length(raw2cum)
		}

		if (replicates > 1) {
		
			mer <- new("MaxEnt_model_replicates")
			d <- t(utils::read.csv(file.path(dirout, "maxentResults.csv"), colClasses="character"))
			d1 <- d[1,]
			d <- d[-1, ,drop=FALSE]
			d[d=="na"] <- NA
			dd <- matrix(as.numeric(d), ncol=ncol(d))
			rownames(dd) <- rownames(d)
			colnames(dd) <- d1
			mer@results <- dd
			mer@html <- .maxent_html(dirout, "species.html", "maxent.html", java)
						
			for (i in 0:(replicates-1)) {	
				mex <- me
				mex@lambdas <- unlist( readLines( file.path(dirout, paste0("species_", i, ".lambdas") ) ))
					
				mex@html <- .maxent_html(dirout, paste0("species_", i, ".html"), paste0("maxent_", i, ".html"), java)
				if (!java) mex@cumulative <- raw2cum[[i+1]]
				mer@models[[i+1]] <- mex
				mer@models[[i+1]]@results <- dd[, i+1, drop=FALSE]				
			}
			
			return(mer)
			
		} else {
			
			flambdas <- file.path(dirout, "species.lambdas")
			if (!file.exists(flambdas)) {
				stop(.maxentFailedMsg(dirout), call.=FALSE)
			}
			me@lambdas <- unlist( readLines( flambdas ) )
			d <- t(utils::read.csv(file.path(dirout, "maxentResults.csv"), colClasses="character"))
			d <- d[-1, ,drop=FALSE]
			d[d=="na"] <- NA
			dd <- matrix(as.numeric(d))
			rownames(dd) <- rownames(d)
			me@results <- dd
			if (!java) me@cumulative <- raw2cum[[1]]
			
			me@html <- .maxent_html(dirout, "species.html", "maxent.html", java)
		}
		
		me
	}
)


.meTmpDir <- function() {
	return( file.path(tempdir(), "maxent") )
}


.maxentRemoveTmpFiles <- function() {
	d <- .meTmpDir()
	if (file.exists(d)) {
		unlink(paste(d, "/*", sep=""), recursive = TRUE)
	}
}

setMethod("plot", signature(x="MaxEnt_model"), 
	function(x, ...) {
		r <- x@results
		rnames <- rownames(r)
		i <- grep(".contribution", rnames)
		r <- r[i, ]
		names(r) <- gsub(".contribution", "", names(r))
		r <- sort(r)
		dots <- list(...)
		if (is.null(dots$main)) dots$main="Variable contribution"
		if (is.null(dots$xlab)) dots$xlab="Percentage"
		dots$x <- r
		do.call(graphics::dotchart, dots)
		invisible(r)
	}
)



setMethod("predict", signature(object="MaxEnt_model_replicates"), 
	function(object, x, ext=NULL, filename="", args="", ...) {
		if (.maxent_java(object@models[[1]])) stopifnot(MaxEnt(silent=TRUE, java=TRUE))

		n <- length(object@models)
		if (filename != "") {
			filename <- trimws(filename)
			fxt <- tools::file_ext(filename)
			filename <- tools::file_path_sans_ext(filename)
			fname <- paste(filename, "_", 1:n, fxt, sep="")
		} else {
			fname <- rep("", n)
		}
		lst <- list()
		for (i in 1:n) {
			lst[[i]] <- predict(object@models[[i]], x, ext=ext, filename=fname[i], args=args, ...)
		}
		return(rast(lst))
	}
)




# models made with previous versions do not have the "java" slot
.maxent_java <- function(object) {
	!methods::.hasSlot(object, "java") || object@java
}


# the quirks that were fixed in the C++ version
.maxent_fix <- function(object) {
	if (methods::.hasSlot(object, "fix")) object@fix else integer(0)
}


.maxent_predict <- function(object, mxe, args, x) {
	lambdas <- paste(object@lambdas, collapse='\n')
	variables <- colnames(object@presence)
	x <- x[, variables, drop=FALSE]
	if (inherits(x, "data.frame")) {
		for (nm in names(object@levels)) {
			if (inherits(x[[nm]], "factor")) {
				if ((length(levels(x[[nm]])) == length(object@levels[[nm]])) && (all(levels(x[[nm]]) == object@levels[[nm]]))) {
					x[nm] <- as.integer(x[[nm]])
				} else {
					stop(paste0("levels of ", nm, " do not match the levels of the data used to fit model"))
				}
			} else {
				stop(paste("expecting a factor or character value for", nm))
			}	
		}
	}
	#else {
		#x[] <- as.numeric(x)
	#}
	
	out <- rep(NA, times=nrow(x))
	ok <- rowSums(is.na(x)) == 0
	if (sum(ok) > 0) {
		x <- as.matrix(x[ok, ,drop=FALSE])
		if (.maxent_java(object)) {
			p <- rJava::.jcall(mxe, "[D", "predict", lambdas, rJava::.jarray(colnames(x)), rJava::.jarray(x, dispatch=TRUE), args)
			p[p < -9999] <- NA
		} else {
			p <- .mx_predict(object@lambdas, x, args, if (args$cumulative) object@cumulative)
		}
		out[ok] <- p
	}
	out
}



setMethod("predict", signature(object="MaxEnt_model"), 
	function(object, x, ext=NULL, args="", filename="", ...) {

		variables <- colnames(object@presence)
		if (.maxent_java(object)) {
			stopifnot(MaxEnt(silent=TRUE, java=TRUE))
			args <- c(args, "")
			lambdas <- paste(object@lambdas, collapse="\n")
				
			mxe <- rJava::.jnew("mebridge") 		
			args <- c("-z", args)
			tst <- rJava::.jcall(mxe, "S", "testPredictArgs", lambdas, args) 
			if (!is.null(tst)) {
				stop("args not understood:\n", tst)
			}
		} else {
			mxe <- NULL
			args <- .mx_predict_args(args, .maxent_fix(object))
		}

		if (!inherits(x, "SpatRaster")) {
			if (! all(variables %in% colnames(x))) {
				stop("missing predictor variables in x")
			}
			me <- .maxent_predict(object, mxe, args, x)
			return(me)
		}

		filename <- trimws(filename)
			
		if (! all(variables  %in%  names(x) )) {
			stop("missing layers (or wrong names)")
		}
		if (nlyr(x) > length(variables)) {
			x <- x[[variables]]
		}
		if (!is.null(ext)) {
			x <- terra::crop(x, ext)
		}
		out <- terra::rast(x, nlyr=1)
		names(out)  <- "maxent"
		ncols <- terra::ncol(out)
		terra::readStart(x)
		on.exit(terra::readStop(x))
		b <- terra::writeStart(out, filename, ...)
		for (i in 1:b$n) {
			rowvals <- terra::readValues(x, b$row[i], b$nrows[i], 1, ncol(x), FALSE, TRUE)
			p <- .maxent_predict(object, mxe, args, rowvals)
			terra::writeValues(out, p, b$row[i], b$nrows[i])
		}
		terra::writeStop(out)
		return(out)
	}
)
		
		

setMethod ("show" , "MaxEnt_model", 
	function(object) {
		cat("class    :" , class(object), "\n")
		cat("variables:", colnames(object@presence), "\n")
		# cat("lambdas\n")
		# print(object@lambdas)
#		pp <- nrow(object@presence)
#		cat("\npresence points:", pp, "\n")
#		if (pp < 5) { 
#			print(object@presence)
#		} else {
#			print(object@presence[1:5,])
#			cat("  (... ...  ...)\n")
#			cat("\n")
#		}
#		pp <- nrow(object@absence)
#		cat("\nabsence points:", pp, "\n")
#		if (pp < 5) {
#			print(object@absence)
#		} else {
#			print(object@absence[1:5,])
#			cat("  (... ...  ...)\n")
#			cat("\n")
#		}
#		cat("\nmodel fit\n")
#		print(object@results)
#		cat("\n")

		if (file.exists(object@html)) {
			utils::browseURL( paste("file:///", object@html, sep="") )
		} else {
			cat("output html file no longer exists\n")
		}
	}
)	



setMethod ("show" , "MaxEnt_model_replicates", 
	function(object) {
		cat("class     :" , class(object), "\n")
		cat("replicates:", length(object@models), "\n")
		if (file.exists(object@html)) {
			utils::browseURL( paste("file:///", object@html, sep="") )
		} else {
			cat("model html no longer exists\n")
		}
	}
)	

		
