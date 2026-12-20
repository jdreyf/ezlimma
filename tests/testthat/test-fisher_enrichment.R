context("fisher enrich")

# sim to test fisher_enrichment
test_that("sim_fisher", {
  alpha <- 0.25
  fet <- sim_fisher(G=G, grp=grp, feat.tab=eztt, nsim=100, alpha=alpha, verbose=FALSE)
  
  # sim also tests with stopifnot
  expect_lte(fet[1, 1], alpha)
  expect_gte(fet[1, 2], fet[1, 1])
})

test_that("non-sim_fisher", {
  eztt.o <- eztt[order(eztt$Last3vsFirst3.p),]
  sig.set <- list(top=rownames(eztt.o)[1:50])
  fe.lst <- fisher_enrichment(sig.set = sig.set, G=G, feat.tab = eztt)
  fe <- fe.lst[order(fe.lst$top.p),]
  expect_equal(rownames(fe)[1], "pwy1")
  
  ss2 <- list(bottom=rownames(eztt.o)[51:100])
  fe2 <- fisher_enrichment(sig.set = ss2, G=G, feat.tab = eztt)
  expect_true("bottom.p" %in% colnames(fe2))
})

test_that("sim_fisher doesn't change the session's random numbers", {
  set.seed(5)
  expected <- rnorm(3)
  set.seed(5)
  x <- rnorm(1)
  fet <- sim_fisher(G=G, grp=grp, feat.tab=eztt, nsim=3, verbose=FALSE)
  expect_equal(c(x, rnorm(2)), expected)
  expect_equal(sim_fisher(G=G, grp=grp, feat.tab=eztt, nsim=3, verbose=FALSE), fet)
})
