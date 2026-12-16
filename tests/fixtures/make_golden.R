# Generates tests/fixtures/golden_phi.csv: reference outputs of the R Metabolic Index functions
# (05_metabolic_index.R, section 13) on a grid of inputs. The Python port is tested against this file.
# Run from the repository root:  Rscript tests/fixtures/make_golden.R
lines <- readLines("R scripts/pipeline/05_metabolic_index.R")
env <- new.env()
eval(parse(text = lines[grep("^# SECTION 13", lines)[1]:(grep("^# SECTION 14", lines)[1] - 1)]), envir = env)
g <- expand.grid(O2_mol_kg = c(5, 50, 150, 250) * 1e-6, S = c(30, 35), t = c(2, 10, 20, 30), p_bar = c(0, 5, 50))
g$pO2_uatm <- mapply(function(o, s, t, p) as.numeric(env$pO2_(o, t, s, p)), g$O2_mol_kg, g$S, g$t, g$p_bar)
g$theta_C  <- mapply(function(s, t, p) as.numeric(env$theta(s, t, p)), g$S, g$t, g$p_bar)
g$pO2_matm <- mapply(function(pp, p, t) as.numeric(env$p_corr_pp(pp, p, t)) / 1000, g$pO2_uatm, g$p_bar, g$t)
g$Ao <- 40; g$Eo <- 0.6; g$t_ref <- 15
g$phi <- mapply(function(ao, po, eo, t, tr) env$metabolic_index(ao, po, eo, t, tr), g$Ao, g$pO2_matm, g$Eo, g$t, g$t_ref)
write.csv(g, "tests/fixtures/golden_phi.csv", row.names = FALSE)
cat("wrote", nrow(g), "rows\n")
