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

  # DD RWMH starts near ~0.35 RR and should tune up toward [0.6, 0.8] after ir >= 500
  set.seed(21)
  est_dd <- dd_est_hmnl(icd15, R = 1200, keep = 20, cores = 2, sampler = "rwmh")
  rr_early <- mean(est_dd$reject[10:20])
  rr_late <- mean(est_dd$reject[50:60])
  expect_gt(rr_late, rr_early + 0.1)

  # All three samplers run cleanly with exact metadata and valid min_osg enforcement
  for (s in c("hmc", "barker", "rwmh")) {
    set.seed(51)
    ev <- vd_est_vdm(ic10, R = 60, keep = 10, cores = 2, sampler = s, min_osg = 0.05)
    expect_identical(ev$sampler, s)
    expect_identical(ev$min_osg, 0.05)
    expect_true(all(is.finite(ev$loglike)))
    maxsp <- vapply(seq_along(ev$dat$xfr), function(n) {
      max(ev$dat$sumpxs[ev$dat$lfr[n]:ev$dat$lto[n]])
    }, numeric(1))
    min_E <- apply(exp(ev$thetaDraw[nrow(ev$thetaDraw), , , drop = FALSE]), 2, min)
    expect_true(all(min_E > maxsp + 0.05 - 1e-12))

    set.seed(52)
    ed <- dd_est_hmnl(icd15, R = 60, keep = 10, cores = 2, sampler = s)
    expect_identical(ed$sampler, s)
    expect_true(all(is.finite(ed$loglike)))
  }

  expect_error(vd_est_vdm(ic10, R = 10, keep = 1, cores = 1, min_osg = -0.1), "min_osg")
  ev0 <- vd_est_vdm(ic10, R = 40, keep = 10, cores = 2, sampler = "rwmh", min_osg = 0)
  expect_true(all(is.finite(ev0$loglike)))

  # Repeatability guard for dd_est_hmnl_screen with price_screen = TRUE
  set.seed(77)
  ds1 <- dd_est_hmnl_screen(dplyr::filter(icecream_discrete, id <= 8),
                            price_screen = TRUE, R = 1100, keep = 50, cores = 1)
  set.seed(77)
  ds2 <- dd_est_hmnl_screen(dplyr::filter(icecream_discrete, id <= 8),
                            price_screen = TRUE, R = 1100, keep = 50, cores = 2)
  expect_identical(ds1$MUDraw, ds2$MUDraw)
  expect_identical(ds1$tau_pr_draw, ds2$tau_pr_draw)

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


test_that("Analytical gradients match central finite differences across all 11 models", {
  data(icecream)
  data(icecream_discrete)
  ic5 <- dplyr::filter(icecream, id <= 5)
  icd5 <- dplyr::filter(icecream_discrete, id <= 5)

  est_vd <- vd_est_vdm_screen(ic5, R = 10, keep = 5, cores = 1, price_screen = FALSE)
  vd_dat <- est_vd$dat
  est_dd <- dd_est_hmnl_screen(icd5, R = 10, keep = 5, cores = 1, price_screen = FALSE)
  dd_dat <- est_dd$dat

  check_fd <- function(model, th, XX, PP, AA, AAf, taui, tau_pr, nalts, sumpxs, ntask, tol = 1e-5) {
    res <- echoice2:::ec_test_ll_grad(model, th, XX, PP, AA, AAf, taui, tau_pr, nalts, sumpxs, ntask)
    g_an <- as.numeric(res$grad)
    eps <- 1e-6
    g_fd <- numeric(length(th))
    for (j in seq_along(th)) {
      tp <- th; tp[j] <- tp[j] + eps
      tm <- th; tm[j] <- tm[j] - eps
      lp <- echoice2:::ec_test_ll_grad(model, tp, XX, PP, AA, AAf, taui, tau_pr, nalts, sumpxs, ntask)$ll
      lm <- echoice2:::ec_test_ll_grad(model, tm, XX, PP, AA, AAf, taui, tau_pr, nalts, sumpxs, ntask)$ll
      g_fd[j] <- (lp - lm) / (2 * eps)
    }
    max_rel <- max(abs(g_an - g_fd) / pmax(1.0, abs(g_fd)))
    expect_lt(max_rel, tol)
  }

  # Discrete respondent 1
  xf_d <- dd_dat$xfr[1]:dd_dat$xto[1]
  lf_d <- dd_dat$lfr[1]:dd_dat$lto[1]
  Af_d <- dd_dat$Af[xf_d, , drop = FALSE]
  tau_d <- rep(0L, ncol(Af_d))
  # Screen one attribute that is never chosen by respondent 1
  chosen_d <- dd_dat$XX[xf_d] > 0
  for (k in seq_len(ncol(Af_d))) {
    if (!any(Af_d[chosen_d, k] > 0)) { tau_d[k] <- 1L; break }
  }
  tau_pr_d <- log(max(dd_dat$PP[xf_d][chosen_d]) + 0.5)
  set.seed(101)
  th_dd <- rnorm(ncol(dd_dat$AA) + 1L, sd = 0.2)
  for (m in c("dd", "dd_sr", "dd_srpr")) {
    check_fd(m, th_dd, dd_dat$XX[xf_d], dd_dat$PP[xf_d], dd_dat$AA[xf_d, , drop = FALSE],
             Af_d, tau_d, tau_pr_d, dd_dat$nalts[lf_d], numeric(0), dd_dat$ntasks[1])
  }

  # Volumetric respondent 1
  xf_v <- vd_dat$xfr[1]:vd_dat$xto[1]
  lf_v <- vd_dat$lfr[1]:vd_dat$lto[1]
  Af_v <- vd_dat$Af[xf_v, , drop = FALSE]
  tau_v <- rep(0L, ncol(Af_v))
  chosen_v <- vd_dat$XX[xf_v] > 0
  for (k in seq_len(ncol(Af_v))) {
    if (!any(Af_v[chosen_v, k] > 0)) { tau_v[k] <- 1L; break }
  }
  tau_pr_v <- log(max(vd_dat$PP[xf_v][chosen_v]) + 0.5)
  maxsp_v <- max(vd_dat$sumpxs[lf_v])
  p_beta <- ncol(vd_dat$AA)
  set.seed(102)
  th_vd <- c(rnorm(p_beta, sd = 0.15), log(0.7), log(0.4), log(maxsp_v + 4.0))
  for (m in c("vd_e", "vd_n", "vd_sr_e", "vd_sr_n", "vd_srpr_e", "vd_srpr_n")) {
    check_fd(m, th_vd, vd_dat$XX[xf_v], vd_dat$PP[xf_v], vd_dat$AA[xf_v, , drop = FALSE],
             Af_v, tau_v, tau_pr_v, vd_dat$nalts[lf_v], vd_dat$sumpxs[lf_v], vd_dat$ntasks[1])
  }
  th_ss1 <- c(rnorm(p_beta, sd = 0.15), log(0.15), log(0.7), log(0.4), log(maxsp_v + 4.0))
  check_fd("vd_ss", th_ss1, vd_dat$XX[xf_v], vd_dat$PP[xf_v], vd_dat$AA[xf_v, , drop = FALSE],
           Af_v, tau_v, tau_pr_v, vd_dat$nalts[lf_v], vd_dat$sumpxs[lf_v], vd_dat$ntasks[1])
  th_ss2 <- c(rnorm(p_beta, sd = 0.15), log(0.05), log(0.15), log(0.7), log(0.4), log(maxsp_v + 4.0))
  check_fd("vd_ssq", th_ss2, vd_dat$XX[xf_v], vd_dat$PP[xf_v], vd_dat$AA[xf_v, , drop = FALSE],
           Af_v, tau_v, tau_pr_v, vd_dat$nalts[lf_v], vd_dat$sumpxs[lf_v], vd_dat$ntasks[1])
})

test_that("Cached 1D budget step matches full likelihood differences across EV1, Normal, screening, and set-size", {
  data(icecream)
  ic5 <- dplyr::filter(icecream, id <= 5)
  est_vd <- vd_est_vdm_screen(ic5, R = 10, keep = 5, cores = 1, price_screen = FALSE)
  vd_dat <- est_vd$dat
  xf_v <- vd_dat$xfr[1]:vd_dat$xto[1]
  lf_v <- vd_dat$lfr[1]:vd_dat$lto[1]
  Af_v <- vd_dat$Af[xf_v, , drop = FALSE]
  tau_v <- rep(0L, ncol(Af_v))
  chosen_v <- vd_dat$XX[xf_v] > 0
  for (k in seq_len(ncol(Af_v))) {
    if (!any(Af_v[chosen_v, k] > 0)) { tau_v[k] <- 1L; break }
  }
  tau_pr_v <- log(max(vd_dat$PP[xf_v][chosen_v]) + 0.5)
  maxsp_v <- max(vd_dat$sumpxs[lf_v])
  p_beta <- ncol(vd_dat$AA)
  set.seed(103)
  th_vd <- c(rnorm(p_beta, sd = 0.15), log(0.7), log(0.4), log(maxsp_v + 3.0))
  logE_new <- log(maxsp_v + 8.5)

  for (m in c("vd_e", "vd_n", "vd_srpr_e", "vd_srpr_n")) {
    out <- echoice2:::ec_test_vd_bud1d(m, th_vd, logE_new, vd_dat$XX[xf_v], vd_dat$PP[xf_v],
                                       vd_dat$AA[xf_v, , drop = FALSE], Af_v, tau_v, tau_pr_v,
                                       vd_dat$nalts[lf_v], vd_dat$sumpxs[lf_v], vd_dat$ntasks[1])
    expect_equal(out$df_cached, out$dll_full, tolerance = 1e-11)
  }
  th_ss1 <- c(rnorm(p_beta, sd = 0.15), log(0.15), log(0.7), log(0.4), log(maxsp_v + 3.0))
  out1 <- echoice2:::ec_test_vd_bud1d("vd_ss", th_ss1, logE_new, vd_dat$XX[xf_v], vd_dat$PP[xf_v],
                                      vd_dat$AA[xf_v, , drop = FALSE], Af_v, tau_v, tau_pr_v,
                                      vd_dat$nalts[lf_v], vd_dat$sumpxs[lf_v], vd_dat$ntasks[1])
  expect_equal(out1$df_cached, out1$dll_full, tolerance = 1e-11)

  th_ss2 <- c(rnorm(p_beta, sd = 0.15), log(0.05), log(0.15), log(0.7), log(0.4), log(maxsp_v + 3.0))
  out2 <- echoice2:::ec_test_vd_bud1d("vd_ssq", th_ss2, logE_new, vd_dat$XX[xf_v], vd_dat$PP[xf_v],
                                      vd_dat$AA[xf_v, , drop = FALSE], Af_v, tau_v, tau_pr_v,
                                      vd_dat$nalts[lf_v], vd_dat$sumpxs[lf_v], vd_dat$ntasks[1])
  expect_equal(out2$df_cached, out2$dll_full, tolerance = 1e-11)
})

test_that("vd_LL_vdmss matches tracked log-likelihood for both linear and quadratic set-size models", {
  data(icecream)
  ic8 <- dplyr::filter(icecream, id <= 8)
  set.seed(61)
  est_ss1 <- vd_est_vdm_ss(ic8, order = 1, R = 40, keep = 10, cores = 2)
  ll1 <- vd_LL_vdmss(est_ss1, ic8, fromdraw = 1)
  expect_equal(dim(ll1), c(8L, 4L))
  expect_equal(colSums(ll1), as.numeric(est_ss1$loglike), tolerance = 1e-10)

  set.seed(62)
  est_ss2 <- vd_est_vdm_ss(ic8, order = 2, R = 40, keep = 10, cores = 2)
  ll2 <- vd_LL_vdmss(est_ss2, ic8, fromdraw = 1)
  expect_equal(dim(ll2), c(8L, 4L))
  expect_equal(colSums(ll2), as.numeric(est_ss2$loglike), tolerance = 1e-10)
})

test_that("Cross-core bitwise identity holds for all three samplers (hmc, barker, rwmh)", {
  data(icecream)
  data(icecream_discrete)
  ic8 <- dplyr::filter(icecream, id <= 8)
  icd8 <- dplyr::filter(icecream_discrete, id <= 8)
  ic5 <- dplyr::filter(icecream, id <= 5)
  icd5 <- dplyr::filter(icecream_discrete, id <= 5)

  for (s in c("hmc", "barker", "rwmh")) {
    set.seed(81)
    v1 <- vd_est_vdm(ic8, R = 80, keep = 10, cores = 1, sampler = s)
    set.seed(81)
    v2 <- vd_est_vdm(ic8, R = 80, keep = 10, cores = 2, sampler = s)
    expect_identical(v1$MUDraw, v2$MUDraw)
    expect_identical(v1$thetaDraw, v2$thetaDraw)

    set.seed(82)
    d1 <- dd_est_hmnl(icd8, R = 80, keep = 10, cores = 1, sampler = s)
    set.seed(82)
    d2 <- dd_est_hmnl(icd8, R = 80, keep = 10, cores = 2, sampler = s)
    expect_identical(d1$MUDraw, d2$MUDraw)
    expect_identical(d1$thetaDraw, d2$thetaDraw)
  }

  # Screening + price cross-core identity past ir > 1000 for barker and rwmh too
  for (s in c("barker", "rwmh")) {
    set.seed(83)
    vs1 <- vd_est_vdm_screen(ic5, R = 1050, keep = 50, cores = 1, price_screen = TRUE, sampler = s)
    set.seed(83)
    vs2 <- vd_est_vdm_screen(ic5, R = 1050, keep = 50, cores = 2, price_screen = TRUE, sampler = s)
    expect_identical(vs1$MUDraw, vs2$MUDraw)
    expect_identical(vs1$tauDraw, vs2$tauDraw)
    expect_identical(vs1$tau_pr_draw, vs2$tau_pr_draw)

    set.seed(84)
    ds1 <- dd_est_hmnl_screen(icd5, R = 1050, keep = 50, cores = 1, price_screen = TRUE, sampler = s)
    set.seed(84)
    ds2 <- dd_est_hmnl_screen(icd5, R = 1050, keep = 50, cores = 2, price_screen = TRUE, sampler = s)
    expect_identical(ds1$MUDraw, ds2$MUDraw)
    expect_identical(ds1$tauDraw, ds2$tauDraw)
    expect_identical(ds1$tau_pr_draw, ds2$tau_pr_draw)
  }
})

test_that("HMC, Barker, and RWMH agree on DD log-likelihood (CRAN-safe)", {
  data(icecream_discrete)
  icd12 <- dplyr::filter(icecream_discrete, id <= 12)

  set.seed(301)
  h <- dd_est_hmnl(icd12, R = 4500, keep = 5, cores = 2, sampler = "hmc")
  set.seed(302)
  b <- dd_est_hmnl(icd12, R = 5500, keep = 5, cores = 2, sampler = "barker")
  set.seed(303)
  r <- dd_est_hmnl(icd12, R = 15000, keep = 10, cores = 2, sampler = "rwmh")

  check_ll_pair <- function(a, b_fit, ba, bb) {
    lla <- a$loglike[ba:length(a$loglike)]
    llb <- b_fit$loglike[bb:length(b_fit$loglike)]
    expect_lt(abs(mean(lla) - mean(llb)) / sd(lla), 1.2)
  }

  check_ll_pair(h, r, 601L, 1101L)
  check_ll_pair(b, r, 601L, 1101L)
  check_ll_pair(h, b, 601L, 601L)
})

test_that("HMC, Barker, and RWMH target the same posterior on DD and VD (skipped on CRAN)", {
  skip_on_cran()
  data(icecream)
  data(icecream_discrete)
  icd30 <- dplyr::filter(icecream_discrete, id <= 30)
  ic20  <- dplyr::filter(icecream, id <= 20)

  check_pair_strict <- function(a, b_fit, ba, bb) {
    lla <- a$loglike[ba:length(a$loglike)]
    llb <- b_fit$loglike[bb:length(b_fit$loglike)]
    expect_lt(abs(mean(lla) - mean(llb)) / sd(lla), 1.2)

    ma <- colMeans(a$MUDraw[ba:nrow(a$MUDraw), , drop = FALSE])
    sa <- apply(a$MUDraw[ba:nrow(a$MUDraw), , drop = FALSE], 2, sd)
    mb <- colMeans(b_fit$MUDraw[bb:nrow(b_fit$MUDraw), , drop = FALSE])
    sb <- apply(b_fit$MUDraw[bb:nrow(b_fit$MUDraw), , drop = FALSE], 2, sd)
    expect_lt(max(abs(ma - mb) / sa), 2.5)
    expect_lt(max(abs(log(sa / sb))), 0.85)
  }

  # Discrete HMNL agreement across all 3 samplers
  set.seed(201)
  dd_hmc <- dd_est_hmnl(icd30, R = 6000, keep = 5, cores = 2, sampler = "hmc")
  set.seed(202)
  dd_brk <- dd_est_hmnl(icd30, R = 8000, keep = 5, cores = 2, sampler = "barker")
  set.seed(203)
  dd_rw  <- dd_est_hmnl(icd30, R = 20000, keep = 10, cores = 2, sampler = "rwmh")
  check_pair_strict(dd_hmc, dd_rw,  601L, 1101L)
  check_pair_strict(dd_brk, dd_rw,  601L, 1101L)
  check_pair_strict(dd_hmc, dd_brk, 601L, 601L)

  # Volumetric EV1 agreement at well-separated budget floor (min_osg = 0.5)
  set.seed(204)
  vd_hmc <- vd_est_vdm(ic20, R = 6000, keep = 5, cores = 2, sampler = "hmc", min_osg = 0.5)
  set.seed(205)
  vd_brk <- vd_est_vdm(ic20, R = 8000, keep = 5, cores = 2, sampler = "barker", min_osg = 0.5)
  set.seed(206)
  vd_rw  <- vd_est_vdm(ic20, R = 20000, keep = 10, cores = 2, sampler = "rwmh", min_osg = 0.5)
  check_pair_strict(vd_hmc, vd_rw,  601L, 1101L)
  check_pair_strict(vd_brk, vd_rw,  601L, 1101L)
  check_pair_strict(vd_hmc, vd_brk, 601L, 601L)
})


test_that("ec_demcurve excludes x from grouping and forwards epsilon_not", {
  data(icecream)
  ic10 <- dplyr::filter(icecream, id <= 10)
  set.seed(91)
  est <- vd_est_vdm(ic10, R = 60, keep = 10, cores = 2)
  eps <- ec_gen_err_ev1(ic10, est)
  focal <- ic10$Brand == "Store"

  dem2 <- function(...) vd_dem_vdm(..., cores = 2)
  dc1 <- ec_demcurve(ic10, focal, c(0.75, 1.0, 1.25), dem2, est, epsilon_not = eps)
  dc2 <- ec_demcurve(ic10, focal, c(0.75, 1.0, 1.25), dem2, est, epsilon_not = eps)
  expect_false("x" %in% names(dc1[[1]]))
  expect_identical(dc1, dc2)

  # Focal brand total demand should decrease monotonically with price under fixed epsilon_not
  store_dem <- vapply(dc1, function(df) sum(df[["E(demand)"]][df$Brand == "Store"]), numeric(1))
  expect_gt(store_dem[1], store_dem[2])
  expect_gt(store_dem[2], store_dem[3])
})


test_that("Legacy prediction, likelihood, screening, thinning and trace handle ids, order and burnin", {
  data(icecream)
  data(icecream_discrete)
  ic10 <- dplyr::filter(icecream, id <= 10)
  icd10 <- dplyr::filter(icecream_discrete, id <= 10)
  quiet <- function(expr) { utils::capture.output(out <- suppressMessages(expr)); out }

  set.seed(111)
  ev_sp <- quiet(vd_est_vdm_screen(ic10, R = 1100, keep = 50, cores = 2, price_screen = TRUE))
  ev_ss <- quiet(vd_est_vdm_ss(ic10, order = 2, R = 60, keep = 10, cores = 2))
  ed    <- quiet(dd_est_hmnl(icd10, R = 60, keep = 10, cores = 2))
  ed_sp <- quiet(dd_est_hmnl_screen(icd10, R = 1100, keep = 50, cores = 2, price_screen = TRUE))

  # Respondent id matching (subset and single respondent)
  full_dd <- quiet(dd_dem(icd10, ed, prob = TRUE, cores = 2))
  sub_dd  <- quiet(dd_dem(dplyr::filter(icd10, id %in% c(4, 9)), ed, prob = TRUE, cores = 2))
  expect_equal(sub_dd$.demdraws, full_dd$.demdraws[full_dd$id %in% c(4, 9)])

  full_ddsr <- quiet(dd_dem_sr(icd10, ed_sp, prob = TRUE, cores = 2))
  sub_ddsr  <- quiet(dd_dem_sr(dplyr::filter(icd10, id == 7), ed_sp, prob = TRUE, cores = 2))
  expect_equal(sub_ddsr$.demdraws, full_ddsr$.demdraws[full_ddsr$id == 7])

  full_scr <- quiet(ec_screenprob_sr(ic10, ev_sp, cores = 2))
  sub_scr  <- quiet(ec_screenprob_sr(dplyr::filter(ic10, id %in% c(5, 10)), ev_sp, cores = 2))
  expect_equal(sub_scr$.screendraws, full_scr$.screendraws[full_scr$id %in% c(5, 10)])

  # Unsorted rows (including epsilon_not and Af alignment)
  set.seed(112)
  o <- sample(nrow(ic10))
  eps <- ec_gen_err_ev1(ic10, ev_sp)
  p_ord <- quiet(vd_dem_vdm_screen(ic10, ev_sp, epsilon_not = eps, cores = 2))
  p_shf <- quiet(vd_dem_vdm_screen(ic10[o, ], ev_sp, epsilon_not = eps[o, ], cores = 2))
  expect_equal(p_shf$.demdraws, p_ord$.demdraws[o])

  eps_ss <- ec_gen_err_ev1(ic10, ev_ss)
  p_ss_ord <- quiet(vd_dem_vdm_ss(ic10, ev_ss, epsilon_not = eps_ss, cores = 2))
  p_ss_shf <- quiet(vd_dem_vdm_ss(ic10[o, ], ev_ss, epsilon_not = eps_ss[o, ], cores = 2))
  expect_equal(p_ss_shf$.demdraws, p_ss_ord$.demdraws[o])

  # Legacy *_LL_* with subset, single respondent, and unsorted rows
  ll_full <- quiet(vd_LL_vdm_screen(ev_sp, ic10))
  ll_sub  <- quiet(vd_LL_vdm_screen(ev_sp, dplyr::filter(ic10, id == 7)))
  ll_shf  <- quiet(vd_LL_vdm_screen(ev_sp, ic10[o, ]))
  expect_equal(ll_sub, ll_full[7, , drop = FALSE])
  expect_equal(ll_shf, ll_full)

  ll_dd_full <- quiet(dd_LL_sr(ed_sp, icd10))
  ll_dd_sub  <- quiet(dd_LL_sr(ed_sp, dplyr::filter(icd10, id %in% c(3, 10))))
  expect_equal(ll_dd_sub, ll_dd_full[c(3, 10), , drop = FALSE])

  expect_error(quiet(dd_dem(dplyr::mutate(icd10, id = id + 100L), ed, cores = 2)), "no estimates")

  # vd_thin_draw thins price-screening draws and loglikeM cleanly
  th <- suppressMessages(vd_thin_draw(ev_sp, 0.5))
  expect_equal(ncol(th$tau_pr_draw), dim(th$thetaDraw)[3])
  expect_equal(nrow(th$prscreenMuSigDraw), dim(th$thetaDraw)[3])
  expect_equal(ncol(th$loglikeM), dim(th$thetaDraw)[3])

  # ec_trace_MU respects burnin and warns (instead of erroring) on short runs
  tr <- ec_trace_MU(ev_sp, burnin = 10)
  expect_gt(min(tr$data$draw), 10)
  expect_warning(tr_short <- ec_trace_MU(ev_sp), "showing all draws")
  expect_equal(nrow(tr_short$data), nrow(ev_sp$MUDraw) * ncol(ev_sp$MUDraw))
  expect_no_error(ggplot2::ggplot_build(tr_short))
  expect_warning(tr_scr_short <- ec_trace_screen(ev_sp), "showing all draws")
  expect_no_error(ggplot2::ggplot_build(tr_scr_short))

  # 1:N positional fallback for gapped respondent ids (e.g. pizza ids 2..172)
  ic_gap <- dplyr::mutate(ic10, id = ifelse(id == 1L, 2L, id + 2L))
  set.seed(113)
  ev_gap <- quiet(vd_est_vdm(ic_gap, R = 40, keep = 5, cores = 2))
  eps_gap <- ec_gen_err_ev1(ic_gap, ev_gap)
  p_orig <- quiet(vd_dem_vdm(ic_gap, ev_gap, epsilon_not = eps_gap, cores = 2))
  ic_1n <- dplyr::mutate(ic_gap, id = match(id, sort(unique(id))))
  expect_message(
    p_1n <- { utils::capture.output(tmp <- vd_dem_vdm(ic_1n, ev_gap, epsilon_not = eps_gap, cores = 2)); tmp },
    "by position"
  )
  expect_equal(p_1n$.demdraws, p_orig$.demdraws)
  expect_error(quiet(vd_dem_vdm(dplyr::filter(ic_1n, id <= 3), ev_gap, cores = 2)), "no estimates")

  # Mixed-case character alt ordering matches dplyr::arrange (C-locale radix)
  alt_map <- c("a", "B", "c", "D", "e", "F", "g", "H", "i", "J", "k", "L")
  icd_mc <- dplyr::mutate(icd10, alt = alt_map[alt])
  set.seed(114)
  o_mc <- sample(nrow(icd_mc))
  p_mc_ord <- quiet(dd_dem(icd_mc, ed, prob = TRUE, cores = 2))
  p_mc_shf <- quiet(dd_dem(icd_mc[o_mc, ], ed, prob = TRUE, cores = 2))
  expect_equal(p_mc_shf$.demdraws, p_mc_ord$.demdraws[o_mc])
})
