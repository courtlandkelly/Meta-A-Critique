# =============================================================================
# 05_toy_data.R
# Part 5: generate the toy dataset from Rocci et al. (2021), using Courtland's
# generator R/helper_scripts/depth_toy_sim.R.
#
# Input:  Data/Roccietal_GC-SOM-MA_data.csv
# Output: Output/05_toy_data/
#           study_params.csv          one row per toy study (baseline SOC, effect size, depth scheme, n, CV)
#           truth_1cm.csv             true control and treatment profiles, 1 cm layers, 0-200 cm
#           observed_increments.csv   what each study "reports": increment means, SDs, bulk density, stocks
#           truth_effects.csv         answer key: true effects at 10, 30, 50 and 100 cm
#           depth_scheme_library.csv  depth schemes studies can be assigned
#           toy_depth_sim.rds         all of the above in one R file
#           fig1_depth_schemes.png, fig2_truth_vs_reported.png   diagnostic figures
#
# NUMBER OF STUDIES: the generator's default is 80 (n_studies in its `cfg`
# list). We use 150, so that about 65-70 studies report exactly 0-10 cm.
# The generator file itself is NOT edited: this script reads it, changes only
# that one setting, and runs it. If the n_studies line in depth_toy_sim.R
# changes, the stopifnot() check below stops with an error instead of
# silently running the default.
#
# The generator uses set.seed(42), so the toy dataset is the same every run.
# Afterwards the dataset is in memory as `sim` (sim$study_params,
# sim$truth_all, sim$observed, sim$truth_effects), and simulate_dataset() is
# available to make more.
#
# Called from the master Rmd; can also be run on its own.
# =============================================================================

library(here)

n_studies_toy <- 150

# The generator uses these two settings if they already exist
rocci_path <- here("Data", "Roccietal_GC-SOM-MA_data.csv")
out_dir    <- here("Output", "05_toy_data")

gen_code <- readLines(here("R", "helper_scripts", "depth_toy_sim.R"))
i <- grep("^\\s*n_studies\\s*=\\s*80\\s*,", gen_code)
stopifnot(length(i) == 1)                       # exactly one 'n_studies = 80,' line expected
gen_code[i] <- sub("80", n_studies_toy, gen_code[i])
eval(parse(text = gen_code), envir = globalenv())

# Remove out_dir so it can't redirect a later script that also runs the generator
rm(out_dir, gen_code, i)
