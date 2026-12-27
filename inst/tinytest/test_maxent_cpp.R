# The C++ version. These tests do not need Java, except for the last part

# is it available?
expect_true(MaxEnt(silent=TRUE))
expect_message(MaxEnt(), "C++ version of MaxEnt 3.4.4, with corrections", fixed=TRUE)
expect_message(MaxEnt(fix=FALSE), "C\\+\\+ version of MaxEnt 3.4.4\n")

n <- 230
i <- 1:n
p <- rep(1:0, c(30, 200))
d <- data.frame(a=round(10*sin(i) + ifelse(p==1, 5, 0), 2), b=round(5*cos(i*1.7) + i%%7 + ifelse(p==1, 3, 0), 2), 
	f=factor(c("x", "y", "z")[1 + (i*i)%%3]))
k <- c(1, 2, 3, 31, 100, 230)

args <- list(NULL, c("noautofeature", "threshold"), c("noautofeature", "noquadratic", "noproduct", "nohinge"), "betamultiplier=2")
stats <- c("Regularized.training.gain", "Unregularized.training.gain", "Iterations", "Training.AUC", "Entropy", "a.contribution", "b.permutation.importance")

# computed with the Java software, version 3.4.4
res <- list(
	c(0.558, 0.7327, 320, 0.8239, 4.8801, 80.4434, 30.6962),
	c(0.5423, 0.7459, 240, 0.829, 4.8957, 82.582, 29.9008),
	c(0.331, 0.3732, 60, 0.7339, 5.107, 48.7449, 53.8784),
	c(0.4204, 0.6638, 160, 0.8136, 5.0176, 74.5954, 33.1055)
)
prd <- list(
	c(0.882258058, 0.857456803, 0.563023865, 0.294365346, 0.49092707, 0.277405053),
	c(0.899460077, 0.902027249, 0.542954683, 0.321704447, 0.48230508, 0.269853413),
	c(0.75184375, 0.599234879, 0.788937986, 0.166600749, 0.401716411, 0.372755289),
	c(0.886066616, 0.848125875, 0.653179467, 0.304221302, 0.528679132, 0.373522729)
)

for (j in seq_along(args)) {
	m <- MaxEnt(d, p, args=args[[j]], java=FALSE, fix=FALSE)
	expect_inherits(m, "MaxEnt_model")
	expect_equal(unname(m@results[stats, 1]), res[[j]], tolerance=1e-6)
	expect_equal(predict(m, d[k,]), prd[[j]], tolerance=1e-6)
}

# missing values
dd <- d[k,]
dd$a[2] <- NA
expect_equal(is.na(predict(m, dd)), 1:6 == 2)

expect_true(file.exists(m@html))
expect_true(file.exists(file.path(m@path, "species.lambdas")))

m <- MaxEnt(d, p, args=c("-P", "-J"), java=FALSE, fix=FALSE)
expect_true(file.exists(file.path(m@path, "plots", "species_a.png")))
expect_true("Training.gain.with.only.a" %in% rownames(m@results))

m <- MaxEnt(d, p, args="replicates=3", java=FALSE, fix=FALSE)
expect_inherits(m, "MaxEnt_model_replicates")
expect_equal(length(m@models), 3)
for (i in 1:3) {
	expect_equal(m@models[[i]]@results[,1], m@results[,i])
	e <- grep("^entropy", m@models[[i]]@lambdas, value=TRUE)
	e <- as.numeric(sub("^entropy, *", "", e))
	expect_equal(m@models[[i]]@results["Entropy", 1], e, tolerance=0.0001, check.attributes=FALSE)
}

# reproducible
f <- function() {
	set.seed(1)
	MaxEnt(d, p, args=c("replicates=2", "replicatetype=bootstrap"), java=FALSE, fix=FALSE)@results
}
expect_equal(f(), f())

expect_error(MaxEnt(d, p, args="foo=1", java=FALSE, fix=FALSE), "args not understood")
expect_error(MaxEnt(d, p, args="writeplotdata", java=FALSE, fix=FALSE), "only supported")
expect_error(MaxEnt(d, p, args="manualreplicates"), "one set of presence records")
m <- MaxEnt(d, p, java=FALSE, fix=FALSE)
expect_error(predict(m, d, args="outputformat=cumulative"), "cumulative")
expect_warning(predict(m, d, args="extrapolate=false"), "no effect")

# corrections
m <- MaxEnt(d, p, java=FALSE, fix=FALSE)
expect_equal(m@fix, integer(0))
ff <- MaxEnt(d, p)
expect_true(all(c(1, 2, 4, 5) %in% ff@fix))
# nearly the same model, but not identical
x <- predict(m, d)
y <- predict(ff, d)
expect_true(max(abs(x - y)) < 0.05)
expect_false(identical(x, y))
# and with convergence it should be the same model
long <- c("maximumiterations=20000", "convergencethreshold=1e-10")
expect_equal(predict(MaxEnt(d, p, args=long, java=FALSE, fix=FALSE), d), predict(MaxEnt(d, p, args=long, java=FALSE, fix=1), d), tolerance=0.001)
expect_true(MaxEnt(d, p, java=FALSE, fix=2)@results["Iterations", 1] > m@results["Iterations", 1])
expect_equal(MaxEnt(d, p, args="maximumiterations=50", java=FALSE, fix=2)@results["Iterations", 1], 50, check.attributes=FALSE)

# a value that is equal to a threshold
a <- c("noautofeature", "threshold", "nolinear", "noquadratic", "noproduct", "nohinge")
one <- data.frame(a=c(rep(1:4, c(1, 2, 3, 24)), rep(1:4, each=50)))
m1 <- MaxEnt(one, p, args=a, java=FALSE, fix=FALSE)
m2 <- MaxEnt(one, p, args=a, java=FALSE, fix=4)
v <- data.frame(a=c(3, 3.5, 4))
expect_equal(rank(predict(m1, v)), c(1, 2.5, 2.5))
expect_equal(rank(predict(m2, v)), c(1.5, 1.5, 3))

# arguments of predict
v <- d[1:3,]
v$a[1] <- 100
expect_equal(predict(ff, v, args="extrapolate=false") == 0, c(TRUE, FALSE, FALSE))
x <- predict(ff, d, args="outputformat=cumulative")
expect_equal(max(x), 100, tolerance=1e-6)
expect_equal(order(x), order(predict(ff, d, args="outputformat=raw")))
x <- MaxEnt(d, p, args="replicates=3", java=FALSE, fix=TRUE)
expect_equal(length(x@models), 3)
expect_equal(rowMeans(x@results[1:4, 1:3]), x@results[1:4, 4])

expect_error(MaxEnt(d, p, java=FALSE, fix=7), "can only have")

# SpatRaster
r <- rast(system.file("ex/bio.tif", package="predicts"))[[c(1, 7)]]
occ <- read.csv(system.file("ex/bradypus.csv", package="predicts"))[,-1]
set.seed(1)
bg <- spatSample(r, 500, na.rm=TRUE, xy=TRUE, values=FALSE)
m <- MaxEnt(r, occ, bg)
# the defaults
expect_false(m@java)
expect_true(length(m@fix) > 0)
x <- predict(m, r)
expect_equal(extract(x, bg)[,1], predict(m, extract(r, bg)), tolerance=1e-6)


# the bias cannot be a file name in args
for (j in c(TRUE, FALSE)) {
	expect_error(MaxEnt(r, occ, args="biasfile=xyz.tif", java=j), "Use argument 'biasfile'")
	expect_error(MaxEnt(r, occ, args=c("-P", "biasfile=xyz.tif"), java=j), "Use argument 'biasfile'")
	expect_error(MaxEnt(d, p, args="biasfile=xyz.tif", java=j), "Use argument 'biasfile'")
	expect_error(MaxEnt(r, occ, args="factorbiasout=xyz.tif", java=j), "Use argument 'biasfile'")
}
bias <- clamp(init(r[[1]], "x") + 100, 1)
expect_error(MaxEnt(r, occ, nbg=1000, args="factorbiasout"), "must be a SpatRaster")
expect_error(MaxEnt(r, occ, nbg=1000, biasfile=bias, args="biastype=5"), "must be 0, 3 or 7")
expect_error(MaxEnt(r, occ, nbg=1000, biasfile=bias, args=c("factorbiasout", "debiasaverages")), "one way")
expect_error(MaxEnt(d, p, bias=rep(1, 230)), "factorbiasout")
expect_error(MaxEnt(d, p, bias=1:2, args="factorbiasout"), "length")
expect_error(MaxEnt(d, p, bias=0:229, args="factorbiasout"), "positive")

# partial matching of "biasfile", and its use to sample the background
expect_inherits(MaxEnt(r, occ, nbg=1000, bias=bias), "MaxEnt_model")

# raster and data.frame input
m1 <- MaxEnt(r, occ, bg, biasfile=bias, args="factorbiasout")
v <- rbind(m1@presence, m1@absence)
bv <- c(extract(bias, unique(cellFromXY(r, as.matrix(occ))))[,1], extract(bias, bg)[,1])
m2 <- MaxEnt(v, rep(1:0, c(nrow(m1@presence), nrow(m1@absence))), bias=bv, args="biastype=3")
expect_equal(m1@lambdas, m2@lambdas)

# a constant bias makes no difference
b <- rep(3, 230)
x <- predict(MaxEnt(d, p, fix=FALSE), d)
expect_equal(predict(MaxEnt(d, p, bias=b, args="factorbiasout", fix=FALSE), d), x, tolerance=1e-6)
expect_equal(predict(MaxEnt(d, p, bias=b, args="debiasaverages", fix=22), d), x, tolerance=1e-6)
# because of a mistake in Java
expect_false(isTRUE(all.equal(predict(MaxEnt(d, p, bias=b, args="debiasaverages", fix=FALSE), d), x, tolerance=1e-3)))

# the bias (u) is removed, but not the effect of z
set.seed(1)
z <- data.frame(z=runif(2000), u=runif(2000))
b <- 0.05 + z$u^2
i <- sample(2000, 300, replace=TRUE, prob=b * exp(3 * z$z))
zz <- rbind(z[i,], z)
pz <- rep(1:0, c(300, 2000))
f <- function(...) cor(log(predict(MaxEnt(zz, pz, ...), z, args="raw")), z)
expect_true(f()[2] > 0.5)
for (a in c("factorbiasout", "debiasaverages", "priordistribution")) {
	x <- f(bias=c(b[i], b), args=a)
	expect_true(x[1] > 0.9)
	expect_true(abs(x[2]) < 0.2)
}

# polyhedral features
set.seed(1)
hump <- data.frame(a=c(rnorm(50, 0.5, 0.05), runif(500)))
a <- c("polyhedral", "nohinge", "nolinear")
m <- MaxEnt(hump, rep(1:0, c(50, 500)), args=a)
expect_true(any(grepl("^p", m@lambdas, fixed=TRUE)))
expect_equal(m@results["a.contribution", 1], 100, check.attributes=FALSE)
x <- predict(m, data.frame(a=c(0.1, 0.5, 0.9)))
expect_true(x[2] > 2 * max(x[c(1, 3)]))

# presences with some missing values
dn <- d[, c("a", "b")]
dn$a[1:5] <- NA
dn$b[5:8] <- NA
expect_equal(nrow(MaxEnt(dn, p)@presence), 22)
for (fx in c(TRUE, FALSE)) {
	m <- MaxEnt(dn, p, args="allowpartialdata", fix=fx)
	# one record only has missing values
	expect_equal(nrow(m@presence), 29)
	expect_equal(colSums(is.na(m@presence)), c(a=4, b=3))
	expect_equal(m@results["X.Training.samples", 1], 29, check.attributes=FALSE)
	expect_false(anyNA(predict(m, d)))
}
expect_inherits(MaxEnt(dn, p, args=c("allowpartialdata", "replicates=3", "-J", "-P")), "MaxEnt_model_replicates")
dn$b[1:30] <- NA
expect_error(MaxEnt(dn, p, args="allowpartialdata"), "no data for: b")


# compare with Java
if (!isTRUE(suppressWarnings(MaxEnt(silent=TRUE, java=TRUE)))) exit_file("MaxEnt is not available")

for (j in seq_along(args)) {
	m1 <- MaxEnt(d, p, args=args[[j]], java=TRUE)
	expect_true(m1@java)
	expect_equal(length(m1@fix), 0)
	m2 <- MaxEnt(d, p, args=args[[j]], java=FALSE, fix=FALSE)
	expect_equal(rownames(m1@results), rownames(m2@results))
	expect_equal(m1@results[stats, 1], m2@results[stats, 1])
	for (fmt in c("cloglog", "logistic", "raw")) {
		fmt <- paste0("outputformat=", fmt)
		expect_equal(predict(m1, d, args=fmt), predict(m2, d, args=fmt), tolerance=1e-6)
	}
}

# bias in Java can only be used with raster files
expect_error(MaxEnt(d, p, bias=rep(1, 230), args="factorbiasout", java=TRUE), "java=FALSE")
dn <- d
dn$a[1:5] <- NA
dn$b[5:8] <- NA
for (a in list("polyhedral", c("polyhedral", "nohinge"), "allowpartialdata")) {
	m1 <- MaxEnt(dn, p, args=a, java=TRUE)
	m2 <- MaxEnt(dn, p, args=a, java=FALSE, fix=FALSE)
	expect_equal(m1@results[stats, 1], m2@results[stats, 1])
	expect_equal(predict(m1, d), predict(m2, d), tolerance=1e-6)
}
