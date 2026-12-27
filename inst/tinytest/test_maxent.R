# the Java version

if (!isTRUE(suppressWarnings(MaxEnt(silent=TRUE, java=TRUE)))) exit_file("MaxEnt is not available")

set.seed(1)
d <- data.frame(a=c(rnorm(30, 2), rnorm(200)), b=rnorm(230))
p <- rep(1:0, c(30, 200))

# a single argument that is not "nodata=" (#32)
m <- MaxEnt(d, p, args="-P", java=TRUE)
expect_inherits(m, "MaxEnt_model")
# response curves were requested, so the argument was used
expect_true(file.exists(file.path(m@path, "plots", "species_a.png")))

expect_inherits(MaxEnt(d, p, args="replicates=2", java=TRUE), "MaxEnt_model_replicates")

# "nodata=" alone, and combined with another argument
expect_inherits(MaxEnt(d, p, args="nodata=-9999", java=TRUE), "MaxEnt_model")
expect_inherits(MaxEnt(d, p, args=c("nodata=-9999", "-P"), java=TRUE), "MaxEnt_model")

# with replicates, each model has its own results
m <- MaxEnt(d, p, args="replicates=3", java=TRUE)
expect_equal(length(m@models), 3)
for (i in 1:3) {
	expect_equal(m@models[[i]]@results[,1], m@results[,i])
	# compare with the entropy that MaxEnt wrote to the lambdas file of this replicate
	e <- grep("^entropy", m@models[[i]]@lambdas, value=TRUE)
	e <- as.numeric(sub("^entropy, *", "", e))
	expect_equal(m@models[[i]]@results["Entropy", 1], e, tolerance=0.0001, check.attributes=FALSE)
}
