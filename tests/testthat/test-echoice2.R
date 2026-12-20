test_that("lndMvnc matches exact multivariate normal log-density for correlated Sigma", {
  S <- matrix(c(2.0, 1.2, -0.4,
                1.2, 1.5,  0.3,
               -0.4, 0.3,  1.0), 3, 3)
  L <- chol(S)
  x <- c(0.7, -1.1, 0.4)
  mu <- c(0.1, 0.2, -0.3)
  exact <- -1.5 * log(2 * pi) - 0.5 * as.numeric(determinant(S, logarithm = TRUE)$modulus) -
    0.5 * as.numeric(t(x - mu) %*% solve(S) %*% (x - mu))
  expect_equal(echoice2:::lndMvnc(x, mu, L), exact, tolerance = 1e-12)
})

test_that("vdl_ssQ computes quadratic nalt^2 term accurately", {
  data(icecream)
  ic5 <- dplyr::filter(icecream, id <= 5)
  dat <- ic5 %>% vd_long_tidy() %>% vd_prepare()
  xf <- dat$xfr[1]:dat$xto[1]
  lf <- dat$lfr[1]:dat$lto[1]
  p_beta <- ncol(dat$AA)
  p_ssq <- p_beta + 5L
  set.seed(7)
  theta <- c(rnorm(p_beta, sd = 0.1), log(0.05), log(0.1), log(0.8), log(0.5),
             log(max(dat$sumpxs[lf]) + 5.0))

  # R reference for vdl_ssQ with quadratic term tau * nalt^2
  beta <- theta[seq_len(p_beta)]
  tau <- exp(theta[p_ssq - 4L])
  xi <- exp(theta[p_ssq - 3L])
  sigma <- exp(theta[p_ssq - 2L])
  gamma <- exp(theta[p_ssq - 1L])
  bud <- exp(theta[p_ssq])
  nalts_1 <- dat$nalts[lf]
  sumpxs_1 <- dat$sumpxs[lf]
  X1 <- dat$XX[xf]
  P1 <- dat$PP[xf]
  A1 <- dat$AA[xf, , drop = FALSE]
  ll_ref <- 0
  pos <- 1L
  for (tt in seq_along(nalts_1)) {
    na <- nalts_1[tt]
    osg <- bud - sumpxs_1[tt]
    shift <- log(xi * na + 1 + tau * (na^2)) - log(osg)
    jac <- 0
    for (kk in seq_len(na)) {
      ab <- sum(A1[pos, ] * beta)
      x <- X1[pos]
      pr <- P1[pos]
      if (x > 0) {
        lngx1 <- log(gamma * x + 1)
        gt <- -ab + log(pr) + lngx1 + shift
        ll_ref <- ll_ref - exp(-gt / sigma) - gt / sigma - log(sigma) + log(gamma) - lngx1
        jac <- jac + (gamma * x + 1) * pr / (osg * gamma)
      } else {
        gt <- -ab + log(pr) + shift
        ll_ref <- ll_ref - exp(-gt / sigma)
      }
      pos <- pos + 1L
    }
    ll_ref <- ll_ref + log(jac + 1)
  }

  ll_cpp <- echoice2:::vdl_ssQ(theta, nalts_1, sumpxs_1, X1, P1, A1, dat$ntasks[1], p_ssq)
  expect_equal(ll_cpp, ll_ref, tolerance = 1e-12)
})

test_that("Fast likelihood kernels match standalone functions and *LLs returns N x R", {
  data(icecream)
  data(icecream_discrete)
  ic10 <- dplyr::filter(icecream, id <= 10)
  icd10 <- dplyr::filter(icecream_discrete, id <= 10)
  est_tmp <- vd_est_vdm_screen(ic10, R = 10, keep = 5, cores = 2, price_screen = FALSE)
  dat <- est_tmp$dat
  N <- length(dat$xfr)
  p_vd <- ncol(dat$AA) + 3L
  set.seed(101)
  Th <- matrix(rnorm(p_vd * N, sd = 0.2), p_vd, N)
  for (n in seq_len(N)) {
    Th[p_vd, n] <- log(max(dat$sumpxs[dat$lfr[n]:dat$lto[n]]) + 2.0)
  }

  ll_fast_e <- echoice2:::vd2LL(Th, dat$XX, dat$PP, dat$AA, dat$nalts, dat$sumpxs,
    dat$ntasks, dat$xfr - 1L, dat$xto - 1L, dat$lfr - 1L, dat$lto - 1L, p_vd, N, 2L)
  ll_ref_e <- sapply(seq_len(N), function(n) {
    xf <- dat$xfr[n]:dat$xto[n]
    lf <- dat$lfr[n]:dat$lto[n]
    echoice2:::vdl_e(Th[, n], dat$nalts[lf], dat$sumpxs[lf],
      dat$XX[xf], dat$PP[xf], dat$AA[xf, , drop = FALSE], dat$ntasks[n], p_vd)
  })
  expect_equal(as.numeric(ll_fast_e), ll_ref_e, tolerance = 1e-11)

  ll_fast_n <- echoice2:::vdnLL(Th, dat$XX, dat$PP, dat$AA, dat$nalts, dat$sumpxs,
    dat$ntasks, dat$xfr - 1L, dat$xto - 1L, dat$lfr - 1L, dat$lto - 1L, p_vd, N, 2L)
  ll_ref_n <- sapply(seq_len(N), function(n) {
    xf <- dat$xfr[n]:dat$xto[n]
    lf <- dat$lfr[n]:dat$lto[n]
    echoice2:::vdl_n(Th[, n], dat$nalts[lf], dat$sumpxs[lf],
      dat$XX[xf], dat$PP[xf], dat$AA[xf, , drop = FALSE], dat$ntasks[n], p_vd)
  })
  expect_equal(as.numeric(ll_fast_n), ll_ref_n, tolerance = 1e-11)

  Af <- dat$Af
  tau_mat <- matrix(0L, ncol(Af), N)
  tau_mat[1, ] <- 1L
  tau_prs <- rep(log(3.0), N)
  ll_fast_sre <- echoice2:::vdsreLL(Th, tau_mat, dat$XX, dat$PP, dat$AA, Af,
    dat$nalts, dat$sumpxs, dat$ntasks, dat$xfr - 1L, dat$xto - 1L, dat$lfr - 1L, dat$lto - 1L, p_vd, N, 2L)
  ll_ref_sre <- sapply(seq_len(N), function(n) {
    xf <- dat$xfr[n]:dat$xto[n]
    lf <- dat$lfr[n]:dat$lto[n]
    echoice2:::vdl_sr_e(Th[, n], tau_mat[, n], dat$nalts[lf], dat$sumpxs[lf],
      dat$XX[xf], dat$PP[xf], dat$AA[xf, , drop = FALSE], Af[xf, , drop = FALSE], dat$ntasks[n], p_vd)
  })
  expect_equal(as.numeric(ll_fast_sre), ll_ref_sre, tolerance = 1e-11)

  ll_fast_srpre <- echoice2:::vdsrpreLL(Th, tau_mat, tau_prs, dat$XX, dat$PP, dat$AA, Af,
    dat$nalts, dat$sumpxs, dat$ntasks, dat$xfr - 1L, dat$xto - 1L, dat$lfr - 1L, dat$lto - 1L, p_vd, N, 2L)
  ll_ref_srpre <- sapply(seq_len(N), function(n) {
    xf <- dat$xfr[n]:dat$xto[n]
    lf <- dat$lfr[n]:dat$lto[n]
    echoice2:::vdl_srpr_e(Th[, n], tau_mat[, n], tau_prs[n], dat$nalts[lf], dat$sumpxs[lf],
      dat$XX[xf], dat$PP[xf], dat$AA[xf, , drop = FALSE], Af[xf, , drop = FALSE], dat$ntasks[n], p_vd)
  })
  expect_equal(as.numeric(ll_fast_srpre), ll_ref_srpre, tolerance = 1e-11)

  Th_cube <- array(Th, dim = c(p_vd, N, 4))
  ll_mat <- echoice2:::vd2LLs(Th_cube, dat$XX, dat$PP, dat$AA, dat$nalts, dat$sumpxs,
    dat$ntasks, dat$xfr - 1L, dat$xto - 1L, dat$lfr - 1L, dat$lto - 1L, p_vd, N, 2L)
  expect_equal(dim(ll_mat), c(N, 4L))
  expect_true(all(is.finite(ll_mat)))

  # Discrete choice *LLs dim check
  est_dd_tmp <- dd_est_hmnl(icd10, R = 10, keep = 5, cores = 2)
  dd_ll <- dd_LL(est_dd_tmp, icd10, fromdraw = 1)
  expect_equal(dim(dd_ll), c(10L, 2L))
  expect_true(all(is.finite(dd_ll)))
})

test_that("Results are bitwise identical regardless of core count (estimation & demand)", {
  data(icecream)
  data(icecream_discrete)
  ic10 <- dplyr::filter(icecream, id <= 10)
  icd10 <- dplyr::filter(icecream_discrete, id <= 10)

  # Volumetric estimation: cores=1 vs cores=2 (CRAN-safe <= 2 cores)
  set.seed(42)
  e1 <- vd_est_vdm(ic10, R = 200, keep = 5, cores = 1)
  set.seed(42)
  e2 <- vd_est_vdm(ic10, R = 200, keep = 5, cores = 2)
  expect_true(sd(e1$thetaDraw[1, 1, ]) > 0)
  expect_identical(e1$MUDraw, e2$MUDraw)
  expect_identical(e1$thetaDraw, e2$thetaDraw)

  # Volumetric demand simulation: cores=1 vs cores=2
  set.seed(99)
  d1 <- vd_dem_vdm(ic10, est = e1, cores = 1)
  set.seed(99)
  d2 <- vd_dem_vdm(ic10, est = e1, cores = 2)
  expect_identical(d1$.demdraws, d2$.demdraws)

  # Discrete choice estimation & demand simulation: cores=1 vs cores=2
  set.seed(42)
  dd1 <- dd_est_hmnl(icd10, R = 200, keep = 5, cores = 1)
  set.seed(42)
  dd2 <- dd_est_hmnl(icd10, R = 200, keep = 5, cores = 2)
  expect_identical(dd1$MUDraw, dd2$MUDraw)
  expect_identical(dd1$thetaDraw, dd2$thetaDraw)

  set.seed(99)
  dm1 <- dd_dem(icd10, est = dd1, cores = 1)
  set.seed(99)
  dm2 <- dd_dem(icd10, est = dd1, cores = 2)
  expect_identical(dm1$.demdraws, dm2$.demdraws)
})

test_that("All screening samplers execute past ir > 1000 with exact LL bookkeeping", {
  data(icecream)
  data(icecream_discrete)
  ic8 <- dplyr::filter(icecream, id <= 8)
  icd8 <- dplyr::filter(icecream_discrete, id <= 8)

  check_vd_scr <- function(est, error_dist, price_screen) {
    dat <- est$dat
    N <- length(dat$xfr)
    p_vd <- nrow(est$thetaDraw)
    last <- dim(est$thetaDraw)[3]
    # Screening updates begin after ir > 1000
    expect_true(all(is.finite(est$loglike)))
    expect_true(sd(est$deltaDraw[, 1]) > 0)
    if (price_screen) {
      expect_true(all(is.finite(est$tau_pr_draw)))
      expect_true(sd(est$prscreenMuSigDraw[, 1]) > 0)
    }
    # Recompute final draw LL using standalone reference functions
    ll_recomp <- sapply(seq_len(N), function(n) {
      xf <- dat$xfr[n]:dat$xto[n]
      lf <- dat$lfr[n]:dat$lto[n]
      th <- est$thetaDraw[, n, last]
      ta <- as.integer(est$tauDraw[, n, last])
      if (!price_screen && error_dist == "EV1") {
        echoice2:::vdl_sr_e(th, ta, dat$nalts[lf], dat$sumpxs[lf],
          dat$XX[xf], dat$PP[xf], dat$AA[xf, , drop = FALSE], dat$Af[xf, , drop = FALSE], dat$ntasks[n], p_vd)
      } else if (!price_screen && error_dist == "Normal") {
        echoice2:::vdl_sr_n(th, ta, dat$nalts[lf], dat$sumpxs[lf],
          dat$XX[xf], dat$PP[xf], dat$AA[xf, , drop = FALSE], dat$Af[xf, , drop = FALSE], dat$ntasks[n], p_vd)
      } else if (price_screen && error_dist == "EV1") {
        echoice2:::vdl_srpr_e(th, ta, est$tau_pr_draw[n, last], dat$nalts[lf], dat$sumpxs[lf],
          dat$XX[xf], dat$PP[xf], dat$AA[xf, , drop = FALSE], dat$Af[xf, , drop = FALSE], dat$ntasks[n], p_vd)
      } else {
        echoice2:::vdl_srpr_n(th, ta, est$tau_pr_draw[n, last], dat$nalts[lf], dat$sumpxs[lf],
          dat$XX[xf], dat$PP[xf], dat$AA[xf, , drop = FALSE], dat$Af[xf, , drop = FALSE], dat$ntasks[n], p_vd)
      }
    })
    expect_equal(as.numeric(est$loglike[last]), sum(ll_recomp), tolerance = 1e-10)
    expect_equal(as.numeric(est$loglikeM[, last]), ll_recomp, tolerance = 1e-10)
  }

  check_dd_scr <- function(est, price_screen) {
    dat <- est$dat
    N <- length(dat$xfr)
    p_dd <- nrow(est$thetaDraw)
    last <- dim(est$thetaDraw)[3]
    expect_true(all(is.finite(est$loglike)))
    expect_true(sd(est$deltaDraw[, 1]) > 0)
    if (price_screen) {
      expect_true(all(is.finite(est$tau_pr_draw)))
      expect_true(sd(est$prscreenMuSigDraw[, 1]) > 0)
    }
    ll_recomp <- sapply(seq_len(N), function(n) {
      xf <- dat$xfr[n]:dat$xto[n]
      lf <- dat$lfr[n]:dat$lto[n]
      th <- est$thetaDraw[, n, last]
      ta <- as.integer(est$tauDraw[, n, last])
      if (!price_screen) {
        echoice2:::ddlsr(th, ta, dat$nalts[lf], dat$XX[xf], dat$PP[xf],
          dat$AA[xf, , drop = FALSE], dat$Af[xf, , drop = FALSE], dat$ntasks[n], p_dd)
      } else {
        echoice2:::ddlsrpr(th, ta, est$tau_pr_draw[n, last], dat$nalts[lf], dat$XX[xf], dat$PP[xf],
          dat$AA[xf, , drop = FALSE], dat$Af[xf, , drop = FALSE], dat$ntasks[n], p_dd)
      }
    })
    expect_equal(as.numeric(est$loglike[last]), sum(ll_recomp), tolerance = 1e-10)
  }

  set.seed(11)
  est_vdsr_e1 <- vd_est_vdm_screen(ic8, R = 1100, keep = 50, cores = 1, error_dist = "EV1", price_screen = FALSE)
  set.seed(11)
  est_vdsr_e2 <- vd_est_vdm_screen(ic8, R = 1100, keep = 50, cores = 2, error_dist = "EV1", price_screen = FALSE)
  expect_identical(est_vdsr_e1$MUDraw, est_vdsr_e2$MUDraw)
  expect_identical(est_vdsr_e1$tauDraw, est_vdsr_e2$tauDraw)
  check_vd_scr(est_vdsr_e2, "EV1", FALSE)

  set.seed(12)
  est_vdsr_n <- vd_est_vdm_screen(ic8, R = 1100, keep = 50, cores = 2, error_dist = "Normal", price_screen = FALSE)
  check_vd_scr(est_vdsr_n, "Normal", FALSE)

  set.seed(13)
  est_vdsrpr_e <- vd_est_vdm_screen(ic8, R = 1100, keep = 50, cores = 2, error_dist = "EV1", price_screen = TRUE)
  check_vd_scr(est_vdsrpr_e, "EV1", TRUE)

  set.seed(14)
  est_vdsrpr_n <- vd_est_vdm_screen(ic8, R = 1100, keep = 50, cores = 2, error_dist = "Normal", price_screen = TRUE)
  check_vd_scr(est_vdsrpr_n, "Normal", TRUE)

  set.seed(15)
  est_ddsr <- dd_est_hmnl_screen(icd8, R = 1100, keep = 50, cores = 2, price_screen = FALSE)
  check_dd_scr(est_ddsr, FALSE)

  set.seed(16)
  est_ddsrpr <- dd_est_hmnl_screen(icd8, R = 1100, keep = 50, cores = 2, price_screen = TRUE)
  check_dd_scr(est_ddsrpr, TRUE)
})

test_that("mh_tuner adapts rejection rate and set-size / Normal models run cleanly", {
  data(icecream)
  data(icecream_discrete)
  ic10 <- dplyr::filter(icecream, id <= 10)
  icd15 <- dplyr::filter(icecream_discrete, id <= 15)

  # DD starts near ~0.35 RR and should tune up toward [0.6, 0.8] after ir >= 500
  set.seed(21)
  est_dd <- dd_est_hmnl(icd15, R = 1200, keep = 20, cores = 2)
  rr_early <- mean(est_dd$reject[10:20])
  rr_late <- mean(est_dd$reject[50:60])
  expect_gt(rr_late, rr_early + 0.1)

  est_vdn <- vd_est_vdm(ic10, R = 50, keep = 5, cores = 2, error_dist = "Normal")
  est_ss1 <- vd_est_vdm_ss(ic10, order = 1, R = 50, keep = 5, cores = 2)
  est_ss2 <- vd_est_vdm_ss(ic10, order = 2, R = 50, keep = 5, cores = 2)
  expect_true(all(is.finite(est_vdn$loglike)))
  expect_true(all(is.finite(est_ss1$loglike)))
  expect_true(all(is.finite(est_ss2$loglike)))

  # Quadratic set-size demand prediction (both stochastic and pre-generated epsilon)
  set.seed(31)
  dem_ss2_1 <- vd_dem_vdm_ss(ic10, est = est_ss2, cores = 1)
  set.seed(31)
  dem_ss2_2 <- vd_dem_vdm_ss(ic10, est = est_ss2, cores = 2)
  expect_identical(dem_ss2_1$.demdraws, dem_ss2_2$.demdraws)
  expect_true(all(vapply(dem_ss2_1$.demdraws, function(v) all(is.finite(v)), logical(1))))

  eps_ss2 <- ec_gen_err_ev1(ic10, est_ss2)
  dem_ss2_eps <- vd_dem_vdm_ss(ic10, est = est_ss2, epsilon_not = eps_ss2, cores = 2)
  expect_true(all(vapply(dem_ss2_eps$.demdraws, function(v) all(is.finite(v)), logical(1))))
})

test_that("Results are bitwise identical at cores = 4 (skipped on CRAN)", {
  skip_on_cran()
  data(icecream)
  ic10 <- dplyr::filter(icecream, id <= 10)
  set.seed(42)
  e1 <- vd_est_vdm(ic10, R = 200, keep = 5, cores = 1)
  set.seed(42)
  e4 <- vd_est_vdm(ic10, R = 200, keep = 5, cores = 4)
  expect_identical(e1$MUDraw, e4$MUDraw)
  expect_identical(e1$thetaDraw, e4$thetaDraw)
})
