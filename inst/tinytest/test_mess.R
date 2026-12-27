
# expected values computed from the definition in Elith et al. (2010)
mess1 <- function(p, v) {
	sapply(p, function(x) {
		if (is.na(x)) return(NA)
		f <- 100 * mean(v <= x)
		if (f == 0) {
			100 * (x - min(v)) / (max(v) - min(v))
		} else if (f <= 50) {
			2 * f
		} else if (f < 100) {
			2 * (100 - f)
		} else {
			100 * (max(v) - x) / (max(v) - min(v))
		}
	})
}

# known values: below, at the median, above the median, and beyond the maximum
v <- data.frame(a=c(0, 10, 20, 30, 40))
x <- data.frame(a=c(-10, 5, 15, 25, 35, 40, 60))
expect_equal(mess(x, v), data.frame(mess=c(-25, 40, 80, 80, 40, 0, -50)))


set.seed(1)
r <- rast(nrows=10, ncols=10, nlyrs=3, vals=rnorm(300), names=c("a", "b", "c"))
r[5] <- NA
xy <- xyFromCell(r, c(1:4, 20:50))
pts <- vect(xy, crs=crs(r))
ref <- extract(r, xy)
d <- as.data.frame(values(r))
e <- sapply(1:3, function(i) mess1(d[,i], ref[,i]))
emin <- apply(e, 1, min)


## SpatRaster
# reference values as data.frame, matrix or points (#33)
for (v in list(ref, as.matrix(ref), pts)) {
	m <- mess(r, v)
	expect_equal(names(m), "mess")
	expect_equal(as.vector(values(m)), emin, tolerance=1e-6)

	m <- mess(r, v, full=TRUE)
	expect_equal(names(m), c("a_mess", "b_mess", "c_mess", "mess"))
	expect_equal(unname(values(m)), cbind(e, emin, deparse.level=0), tolerance=1e-6)
}

# single layer
for (v in list(ref[,1,drop=FALSE], as.matrix(ref[,1,drop=FALSE]), pts)) {
	m <- mess(r[[1]], v)
	expect_equal(names(m), "mess")
	expect_equal(as.vector(values(m)), e[,1], tolerance=1e-6)
}

# only points are accepted
expect_error(mess(r, as.polygons(ext(r), crs=crs(r))), "points geometry")

# single cell
r1 <- crop(r, ext(r, cells=1))
expect_equal(as.vector(values(mess(r1, ref))), emin[1], tolerance=1e-6)
expect_equal(as.vector(values(mess(r1, ref, full=TRUE))), c(e[1,], emin[1]), tolerance=1e-6)


## data.frame
# includes a row (5) with only missing values
expect_silent(m <- mess(d, ref))
expect_equal(m, data.frame(mess=emin))

m <- mess(d, ref, full=TRUE)
expect_equal(names(m), c("a_mess", "b_mess", "c_mess", "mess"))
expect_equal(unname(as.matrix(m)), cbind(e, emin, deparse.level=0))

# single column (#33)
expect_equal(mess(d[,1,drop=FALSE], ref[,1,drop=FALSE]), data.frame(mess=e[,1]))

# single row
expect_equal(mess(d[1,], ref)$mess, emin[1])
expect_equal(unlist(mess(d[1,], ref, full=TRUE), use.names=FALSE), c(e[1,], emin[1]))
