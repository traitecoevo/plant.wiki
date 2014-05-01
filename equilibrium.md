
```r
library(tree)
```

```
## Loading required package: Rcpp
```

```r
library(parallel)
```


Try to establish what the equilubrium seed rain is.

```r
p <- new(Parameters)
p$add_strategy(new(Strategy))
p$seed_rain <- 1.1                       # Starting rain.
p$set_parameters(list(patch_area=1.0))   # See issue #13
p$set_control_parameters(fast.control()) # A bit faster

t.max <- p$disturbance$cdf(tree:::reference.pr.survival.eps)
times0 <- cohort.introduction.times(t.max)
schedule0 <- schedule.from.times(times0)

run <- function(seed_rain.in, p, schedule) {
  p$seed_rain <- seed_rain.in
  run.ebt(p, schedule)$fitnesses
}

run.new.schedule <- function(w, p, schedule, build.args=list()) {
  p$seed_rain <- w
  build.args <- modifyList(list(nsteps=20, eps=1e-3, verbose=FALSE),
                           build.args)
  res <- build.schedule(p, schedule, build.args$nsteps, build.args$eps,
                        progress=FALSE, verbose=build.args$verbose)
  unname(attr(res, "seed_rain")[,"out"])
}
```


# 1: Approach to equilibrium:

```r
res <- equilibrium.seed.rain(p, schedule0, 10, progress=TRUE,
                             build.args=list(verbose=TRUE))
```

```
## 1: Splitting {42} times (141)
## 2: Splitting {44} times (183)
## 3: Splitting {15} times (227)
## *** 1: {1.1} -> {602.4} (delta = {601.3})
## 1: Splitting {109} times (141)
## 2: Splitting {90} times (250)
## 3: Splitting {39} times (340)
## 4: Splitting {14} times (379)
## 5: Splitting {9} times (393)
## *** 2: {602.4} -> {503.9} (delta = {-98.53})
## 1: Splitting {108} times (141)
## 2: Splitting {101} times (249)
## 3: Splitting {29} times (350)
## 4: Splitting {11} times (379)
## 5: Splitting {11} times (390)
## 6: Splitting {3} times (401)
## *** 3: {503.9} -> {505.4} (delta = {1.526})
## *** 4: {505.4} -> {505.4} (delta = {-0.02615})
## *** 5: {505.4} -> {505.4} (delta = {0.0004544})
## *** 6: {505.4} -> {505.4} (delta = {-8.021e-06})
## *** 7: {505.4} -> {505.4} (delta = {2.944e-07})
## *** 8: {505.4} -> {505.4} (delta = {4.044e-08})
## *** 9: {505.4} -> {505.4} (delta = {7.751e-09})
## *** 10: {505.4} -> {505.4} (delta = {-1.681e-08})
```

```r
w.hat <- unname(res[["seed_rain"]][,"in"])
schedule1 <- res[["schedule"]]$copy()
```


Sanity and time check

```r
system.time(delta <- run(w.hat, p, schedule1) -
            unname(res[["seed_rain"]][,"out"]))
```

```
##    user  system elapsed 
##  12.059   0.007  12.070
```

```r
delta
```

```
## [1] 0
```


Plot the approach:

```r
approach <- t(sapply(attr(res, "progress"), "[[", "seed_rain"))
```


From a distance, these both hone in nicely on the equilibrium, and
rapidly, too.

```r
r <- range(approach)
plot(approach, type="n", las=1, xlim=r, ylim=r)
abline(0, 1, lty=2, col="grey")
cobweb(approach, pch=19, cex=.5, type="o")
```

![plot of chunk equilibrium_approach](figure/equilibrium_equilibrium_approach.png) 


Zoom in on the last few points:

```r
r <- w.hat + c(-1, 1) * 0.03
plot(approach, type="n", las=1, xlim=r, ylim=r)
abline(0, 1, lty=2, col="grey")
cobweb(approach, pch=19, cex=.5, type="o")
```

![plot of chunk equilibrium_approach_detail](figure/equilibrium_equilibrium_approach_detail.png) 


Zoom in on the last few points to see where the insability kicks
in:

```r
r <- w.hat + c(-1, 1) * 0.0000003
plot(approach, type="n", las=1, xlim=r, ylim=r)
abline(0, 1, lty=2, col="grey")
cobweb(approach, pch=19, cex=.5, type="o")
```

![plot of chunk equilibrium_approach_wow_such_detail](figure/equilibrium_equilibrium_approach_wow_such_detail.png) 


# 2: Near the equilibrium point:

Then, in the vinicity of the root we should look at what the curve
actually looks like, without adaptive refinement.

```r
dw <- 2 # range of input to vary (plus and minus this many seeds)
seed_rain.in  <- seq(w.hat - dw, w.hat + dw, length=31)
seed_rain.out <- unlist(mclapply(seed_rain.in, run, p, schedule1))

fit <- lm(seed_rain.out ~ seed_rain.in)
```


Here is input seeds vs output seeds:

```r
plot(seed_rain.in, seed_rain.out, xlab="Incoming seed rain",
     ylab="Outgoing seed rain", las=1)
abline(0, 1, lty=2, col="grey")
abline(fit, lty=2)
cobweb(approach)
```

![plot of chunk seeds_in_seeds_out](figure/equilibrium_seeds_in_seeds_out.png) 


See instability.R for more exploration of this:

```r
plot(seed_rain.in, resid(fit),
        xlab="Incoming seed rain", ylab="Residual seed rain",
        las=1, pch=1)
abline(h=0, v=w.hat)
```

![plot of chunk seeds_in_seeds_out_instability](figure/equilibrium_seeds_in_seeds_out_instability.png) 


# 3: Compare with the reference model

```r
get.seed_rain.out.reference <- function(path)
  unname(load.reference.output(path)$seed_rain_out)

equilibrium.seed.rain.reference <- function(p, nsteps, path,
                                            progress=FALSE,
                                            verbose=TRUE) {
  if (!evolve.is.installed())
    install.evolve()

  seed.rain <- p$seed_rain

  history <- list()
  for (i in seq_len(nsteps)) {
    seed.rain.out <- run.reference(seed.rain, p, path)
    res <- list(seed_rain=cbind("in"=seed.rain,
                  "out"=seed.rain.out))
    history <- c(history, list(res))
    seed_rain <- res[["seed_rain"]]
    change <- seed_rain[,"out"] - seed_rain[,"in"]

    seed.rain <- seed_rain[,"out"]
    if (verbose)
      message(sprintf("*** %d: %2.5f -> %2.5f (delta = %2.5f)", i,
                      seed_rain[,"in"], seed_rain[,"out"], change))
  }

  if (progress)
    attr(res, "progress") <- history
  res
}

run.reference <- function(w, p, path) {
  p <- p$copy()
  p$seed_rain <- w
  tree::run.reference(path, p, verbose=FALSE)
  get.seed_rain.out.reference(path)
}

p$seed_rain <- 1.1
path.r <- "ref-equilibrium"
res.r <- equilibrium.seed.rain.reference(p, 10, path.r, progress=TRUE)
```

```
## *** 1: 1.10000 -> 599.75200 (delta = 598.65200)
## *** 2: 599.75200 -> 499.72200 (delta = -100.03000)
## *** 3: 499.72200 -> 500.76900 (delta = 1.04700)
## *** 4: 500.76900 -> 500.63200 (delta = -0.13700)
## *** 5: 500.63200 -> 500.72900 (delta = 0.09700)
## *** 6: 500.72900 -> 500.76900 (delta = 0.04000)
## *** 7: 500.76900 -> 500.63200 (delta = -0.13700)
## *** 8: 500.63200 -> 500.72900 (delta = 0.09700)
## *** 9: 500.72900 -> 500.76900 (delta = 0.04000)
## *** 10: 500.76900 -> 500.63200 (delta = -0.13700)
```

```r

w.hat.r <- unname(res.r[["seed_rain"]][,"out"])
approach.r <- t(sapply(attr(res.r, "progress"), "[[", "seed_rain"))

cols <- c(t="black", r="red")
```



```r
r <- range(approach, approach.r)
plot(approach, type="n", las=1, xlim=r, ylim=r)
abline(0, 1, lty=2, col="grey")
cobweb(approach,   pch=19, cex=.5, type="o", col=cols[["t"]])
cobweb(approach.r, pch=19, cex=.5, type="o", col=cols[["r"]])
legend("bottomright", c("tree", "reference"), col=cols, lty=1)
```

![plot of chunk approach_reference](figure/equilibrium_approach_reference.png) 



```r
m <- (w.hat + w.hat.r)/2
d <- abs(w.hat - w.hat.r)
r <- m + c(-1, 1) * d * 1.1
plot(approach, type="n", las=1, xlim=r, ylim=r)
abline(0, 1, lty=2, col="grey")
cobweb(approach,   pch=19, cex=.5, type="o", col=cols[["t"]])
cobweb(approach.r, pch=19, cex=.5, type="o", col=cols[["r"]])
legend("bottomright", c("tree", "reference"), col=cols, lty=1)
```

![plot of chunk approach_reference_detail](figure/equilibrium_approach_reference_detail.png) 


Note that this *cannot* be run with mclapply because it's all done
through filesystem access and system calls.

```r
seed_rain.in.r <- seq(w.hat.r - dw, w.hat.r + dw,
                      length=length(seed_rain.in))
seed_rain.out.r <- sapply(seed_rain.in.r, run.reference, p, path.r)

fit.r <- lm(seed_rain.out.r ~ seed_rain.in.r)
```



```r
plot(seed_rain.in.r, seed_rain.out.r)
abline(0, 1)
abline(fit.r, lty=2)
```

![plot of chunk seeds_in_seeds_out_reference](figure/equilibrium_seeds_in_seeds_out_reference.png) 


Compared against tree:

```r
matplot(cbind(seed_rain.in,  seed_rain.in.r),
        cbind(seed_rain.out, seed_rain.out.r),
        xlab="Incoming seed rain", ylab="Outgoing seed rain",
        las=1, pch=1, col=cols)
abline(0, 1)
abline(fit,   lty=2, col=cols[["t"]])
abline(fit.r, lty=2, col=cols[["r"]])
legend("bottomleft", c("tree", "reference"), col=cols, lty=1)
```

![plot of chunk seeds_in_seeds_out_reference_tree](figure/equilibrium_seeds_in_seeds_out_reference_tree.png) 



```r
matplot(cbind(seed_rain.in, seed_rain.in.r),
        cbind(resid(fit),   resid(fit.r)),
        xlab="Incoming seed rain", ylab="Residual seed rain",
        las=1, pch=1, col=cols)
abline(h=0, v=c(w.hat, w.hat.r))
legend("bottomleft", c("tree", "reference"), col=cols, lty=1)
```

![plot of chunk seeds_in_seeds_out_instability_reference_tree](figure/equilibrium_seeds_in_seeds_out_instability_reference_tree.png) 


# 4. Global function shape

```r
seed_rain.in.global <- seq(1, max(approach, approach.r),
                           length.out=51)
```



```r
seed_rain.out.global <-
  unlist(mclapply(seed_rain.in.global, run.new.schedule, p, schedule0))
seed_rain.out.global.r <-
  unlist(lapply(seed_rain.in.global, run.reference, p, path.r))
```



```r
matplot(seed_rain.in.global,
        cbind(seed_rain.out.global, seed_rain.out.global.r),
        las=1, type="l", col=cols, lty=1,
        xlab="Incoming seed rain", ylab="Outgoing seed rain")
abline(0, 1, lty=2, col="grey")
abline(fit,   lty=2, col=cols[["t"]])
abline(fit.r, lty=2, col=cols[["r"]])
cobweb(approach,   col=cols[["t"]], lty=3)
cobweb(approach.r, col=cols[["r"]], lty=3)
```

![plot of chunk seeds_in_seeds_out_global](figure/equilibrium_seeds_in_seeds_out_global.png) 


# 5. Multiple species at once:

```r
p <- new(Parameters)
p$add_strategy(new(Strategy, list(lma=0.0648406, hmat=26.3098)))
p$add_strategy(new(Strategy, list(lma=0.1977910, hmat=27.8790)))
p$seed_rain <- c(1.1, 1.1)               # Starting rain.
p$set_parameters(list(patch_area=1.0))   # See issue #13
p$set_control_parameters(fast.control()) # A bit faster

times0 <- cohort.introduction.times(t.max)
schedule0 <- schedule.from.times(times0, 2L)

res <- equilibrium.seed.rain(p, schedule0, 10,
                             build.args=list(verbose=TRUE),
                             progress=TRUE, verbose=TRUE)
```

```
## 1: Splitting {38,25} times (141,141)
## 2: Splitting {33,23} times (179,166)
## 3: Splitting {8,14} times (212,189)
## 4: Splitting {1,0} times (220,203)
## *** 1: {1.1,1.1} -> {18.53,0.2006} (delta = {17.43,-0.8994})
## 1: Splitting {61,13} times (141,141)
## 2: Splitting {61,15} times (202,154)
## 3: Splitting {9,15} times (263,169)
## 4: Splitting {3,12} times (272,184)
## *** 2: {18.53,0.2006} -> {15.41,0.08604} (delta = {-3.117,-0.1146})
## 1: Splitting {6,6} times (275,196)
## *** 3: {15.41,0.08604} -> {15.54,0.08979} (delta = {0.1282,0.003753})
## *** 4: {15.54,0.08979} -> {15.54,0.08961} (delta = {-0.005821,-0.0001797})
## *** 5: {15.54,0.08961} -> {15.54,0.08962} (delta = {0.0002666,8.511e-06})
## *** 6: {15.54,0.08962} -> {15.54,0.08962} (delta = {-1.312e-05,3.098e-07})
## *** 7: {15.54,0.08962} -> {15.54,0.08962} (delta = {6.402e-07,1.374e-08})
## *** 8: {15.54,0.08962} -> {15.54,0.08962} (delta = {-3.807e-08,-9.891e-10})
## *** 9: {15.54,0.08962} -> {15.54,0.08962} (delta = {4.989e-09,3.702e-11})
## *** 10: {15.54,0.08962} -> {15.54,0.08962} (delta = {-3.565e-09,-1.43e-10})
```

```r
w.hat <- res[["seed_rain"]][,"out"]

progress.seed_rain <- lapply(attr(res, "progress"), "[[", "seed_rain")
approach <- lapply(seq_len(p$size), function(i)
                   t(sapply(progress.seed_rain, function(x) x[i,])))
```


From a distance, these both hone in nicely on the equilibrium, and
rapidly, too.

```r
r <- range(unlist(approach))
plot(approach[[1]], type="n", las=1, xlim=r, ylim=r)
abline(0, 1, lty=2, col="grey")
cols <- c("black", "red")
for (i in seq_along(approach))
  cobweb(approach[[i]], pch=19, cex=.5, type="o", col=cols[[i]])
```

![plot of chunk approach_two_species](figure/equilibrium_approach_two_species.png) 


TODO: Add the reference approach here too.

TODO: Review the list of control parameters and see which are
causing the problems.

TODO: There is still some major-ish instability in the lhs of the
global plot.  The might give some clues about where the remaining
problems are.  See also the little jig in the vicinity of the
equilibrium point, above.

TODO: Cohort merging, still.
