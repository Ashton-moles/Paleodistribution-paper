# Sanity tests for the Metabolic Index functions (05_metabolic_index.R, section 13).
# Run from the repository root:  testthat::test_dir("tests/testthat")
# These check physical plausibility and the unit chain (mol/kg -> umol/kg -> uatm -> matm -> atm),
# the place where a silent factor-of-1000 error would otherwise go unnoticed.

# testthat runs from tests/testthat, so find the repository root first
root <- normalizePath(".")
while (!dir.exists(file.path(root, "R scripts")) && dirname(root) != root) root <- dirname(root)
lines <- readLines(file.path(root, "R scripts", "pipeline", "05_metabolic_index.R"))
start <- grep("^# SECTION 13", lines)[1]
end   <- grep("^# SECTION 14", lines)[1] - 1
# The pressure helper `press()` needs the AquaEnv package, which is not required for these tests.
env <- new.env()
eval(parse(text = lines[start:end]), envir = env)

test_that("air-saturated surface water has a pO2 near 200 matm", {
  O2sat_umol <- env$O2sat_new(S = 35, t = 15)             # umol/kg at saturation
  p <- env$pO2_(O2 = O2sat_umol / 1e6, t = 15, S = 35, p = 0)  # input is mol/kg
  expect_equal(attr(p, "unit"), "uatm")
  expect_gt(as.numeric(p) / 1000, 190)                     # matm
  expect_lt(as.numeric(p) / 1000, 215)
})

test_that("pO2 scales linearly with dissolved oxygen", {
  half <- env$pO2_(O2 = 100e-6, t = 15, S = 35, p = 0)
  full <- env$pO2_(O2 = 200e-6, t = 15, S = 35, p = 0)
  expect_equal(as.numeric(full) / as.numeric(half), 2, tolerance = 1e-8)
})

test_that("Phi equals Ao * pO2 (atm) at the reference temperature", {
  phi <- env$metabolic_index(Ao = 40, pO2 = 200, Eo = 0.6, t = 15, t_ref = 15)   # pO2 in matm
  expect_equal(phi, 40 * 0.2, tolerance = 1e-10)
})

test_that("Phi falls with warming and with oxygen loss", {
  base <- env$metabolic_index(Ao = 40, pO2 = 200, Eo = 0.6, t = 15, t_ref = 15)
  warm <- env$metabolic_index(Ao = 40, pO2 = 200, Eo = 0.6, t = 25, t_ref = 15)
  low  <- env$metabolic_index(Ao = 40, pO2 = 100, Eo = 0.6, t = 15, t_ref = 15)
  expect_lt(warm, base)
  expect_equal(low, base / 2, tolerance = 1e-10)
})
