test_that("placebo() makes binary placebos for a binary treatment, with a message", {
  args <- c(list(fm = binary_fixture_fm, df = binary_fixture_data()), fixture_args,
            list(Parallel = FALSE, avc = fixture_avc))
  expect_message(plbo <- suppressWarnings(do.call(placebo, args)), "binary placebos")
  expect_identical(names(plbo), names(run_binary(placebo, Parallel = FALSE, nSim = 5)))
  expect_true(plbo$Spatial_Params$R2 > 0 && plbo$Spatial_Params$R2 < 1)
  expect_s4_class(placebo_table(plbo), "tinytable")
})

test_that("placebo_synth() makes the same binary placebos as placebo(), with a message", {
  args <- c(list(fm = binary_fixture_fm, df = binary_fixture_data()), fixture_args,
            list(Parallel = FALSE, avc = fixture_avc, progress = FALSE))
  expect_message(ps <- suppressWarnings(do.call(placebo_synth, args)), "binary placebos")
  expect_identical(ps$Placebo, run_binary(placebo, Parallel = FALSE, avc = fixture_avc))
  expect_identical(ps$Synth, run_binary(synth, Parallel = FALSE, avc = fixture_avc))
})

test_that("placebo() gives no binary message for a continuous treatment", {
  expect_no_message(suppressWarnings(placebo(irr_g ~ alt + britdum, binary_fixture_data(), 4, 4,
                                             nSim = 5, max_clus = 4, Parallel = FALSE)),
                    message = "binary")
})

test_that("is_binary() needs both 0 and 1 and nothing else", {
  expect_true(is_binary(c(0, 1, 1)))
  expect_true(is_binary(c(TRUE, FALSE)))
  expect_false(is_binary(c(1, 1)))
  expect_false(is_binary(c(0, 1, 2)))
  expect_false(is_binary(c(0, 0.5, 1)))
})

test_that("Noise_Sim() makes binary placebos from a logit trend", {
  d <- binary_fixture_data()
  d$explan_var <- d$britdum
  fit <- glm(explan_var ~ X + Y, data = d, family = "binomial")
  sim <- quietly(Noise_Sim(d, fit, 10, TRUE, FALSE, binary = TRUE))$Sim
  expect_identical(dim(sim), c(nrow(d), 10L))
  expect_true(all(sim %in% c(0, 1)))
  # Placebos are 1 where the linear predictor plus noise is positive.
  noise <- quietly(Noise_Sim(d, fit, 10, TRUE, FALSE, trend = FALSE))$Sim
  expect_identical(unname(sim), unname(ifelse(predict(fit) + noise > 0, 1, 0)))
})

test_that("placebo() with a binary treatment leaves the user's random numbers unchanged", {
  set.seed(42)
  before <- .Random.seed
  run_binary(placebo, Parallel = FALSE, nSim = 5)
  expect_identical(.Random.seed, before)
})
