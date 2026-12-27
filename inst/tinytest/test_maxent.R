
if (!isTRUE(suppressWarnings(MaxEnt(silent=TRUE)))) exit_file("MaxEnt is not available")

set.seed(1)
d <- data.frame(a=c(rnorm(30, 2), rnorm(200)), b=rnorm(230))
p <- rep(1:0, c(30, 200))

# a single argument that is not "nodata=" (#32)
m <- MaxEnt(d, p, args="-P")
expect_inherits(m, "MaxEnt_model")
# response curves were requested, so the argument was used
expect_true(file.exists(file.path(m@path, "plots", "species_a.png")))

expect_inherits(MaxEnt(d, p, args="replicates=2"), "MaxEnt_model_replicates")

# "nodata=" alone, and combined with another argument
expect_inherits(MaxEnt(d, p, args="nodata=-9999"), "MaxEnt_model")
expect_inherits(MaxEnt(d, p, args=c("nodata=-9999", "-P")), "MaxEnt_model")
