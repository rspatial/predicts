
# scale of the response is that of predict
set.seed(1)
d <- data.frame(a=rnorm(60), f=factor(rep(c("u", "v", "w"), 20)))
d$y <- as.integer(d$a + rnorm(60) > 0)
g <- glm(y ~ a + f, data=d, family=binomial)

pr <- partialResponse(g, var="a", plot=FALSE)$a
expect_equal(pr$p[3], mean(predict(g, transform(d, a=pr$a[3]))))
pr <- partialResponse(g, var="a", plot=FALSE, type="response")$a
expect_equal(pr$p[3], mean(predict(g, transform(d, a=pr$a[3]), type="response")))

# plotting numerical and categorical variables
pdf(NULL)
pr <- partialResponse(g, type="response")
dev.off()
expect_equal(pr, partialResponse(g, plot=FALSE, type="response"))
expect_equal(pr$f$f, levels(d$f))

pr2 <- partialResponse2(g, d, "a", "f", c("u", "w"), nsteps=5)
expect_equal(names(pr2), c("var1", "f_u", "f_w"))
x <- d
x$a <- pr2$var1[2]
x$f[] <- "w"
expect_equal(pr2$f_w[2], mean(predict(g, x)))
expect_error(partialResponse2(g, d, "a", "f", "z"))


if (!isTRUE(suppressWarnings(MaxEnt(silent=TRUE)))) exit_file("MaxEnt is not available")

p <- rep(1:0, c(30, 200))
d <- data.frame(a=c(rnorm(30, 2), rnorm(200)), b=rnorm(230), f=factor(rep_len(c("u", "v", "w"), 230)))
m <- MaxEnt(d, p)

# output format
pr <- partialResponse(m, var="a", plot=FALSE)$a
expect_equal(pr, partialResponse(m, var="a", plot=FALSE, args="outputformat=cloglog")$a)
x <- d
x$a <- pr$a[10]
raw <- partialResponse(m, var="a", plot=FALSE, args="outputformat=raw")$a
expect_equal(raw$p[10], mean(predict(m, x, args="outputformat=raw")))

# two variables, numerical and categorical
pr2 <- partialResponse2(m, d, "a", "b", c(-1, 1), nsteps=5)
x$a <- pr2$var1[3]
x$b <- 1
expect_equal(pr2$b_1[3], mean(predict(m, x)))
pr2 <- partialResponse2(m, d, "a", "f", c("u", "w"), nsteps=5, args="outputformat=logistic")
x <- d
x$a <- pr2$var1[3]
x$f[] <- "w"
expect_equal(pr2$f_w[3], mean(predict(m, x, args="outputformat=logistic")))
