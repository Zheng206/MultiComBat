test_that("stage2 preserves omitted PCs and PCA centering", {
  set.seed(71)
  n <- 80
  site <- factor(rep(c("A", "B"), each = n / 2))
  R1 <- matrix(rnorm(n * 8), n, 8) + 10
  R2 <- matrix(rnorm(n * 6), n, 6) - 4
  R1[site == "B", 1:2] <- R1[site == "B", 1:2] + 3
  colnames(R1) <- paste0("a", 1:8)
  colnames(R2) <- paste0("b", 1:6)
  blocks <- list(R1, R2)
  out <- suppressWarnings(stage2_variantA(blocks, list(site, site),
    var_thresh = 0.8, min_rblock = 2, max_rblock = 2))
  for (t in seq_along(blocks)) {
    L <- out$coupling$L_list[[t]]
    change <- as.matrix(out$R_h_list[[t]]) - blocks[[t]]
    expect_equal(unname(change - change %*% L %*% t(L)),
                 matrix(0, n, ncol(blocks[[t]])), tolerance = 1e-8)
    expected <- sweep((out$G_star - out$coupling$G) %*%
      out$coupling$A_list[[t]], 2, out$coupling$sc_list[[t]], "*")
    expect_equal(unname(change %*% L), unname(expected), tolerance = 1e-8)
  }
})

test_that("reconstruct_block handles a single retained PC", {
  G <- matrix(c(-1, 0, 1), ncol = 1)
  A <- matrix(1, 1, 1)
  H <- matrix(0, 3, 1)
  L <- matrix(c(1, 0), 2, 1)
  expect_equal(reconstruct_block(G, A, H, L, 2.5),
               (G * 2.5) %*% t(L))
})
