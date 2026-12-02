## Updated SOC depth methods, written by hand

## Setup ####

## Step 1: Generate high resolution truth dataset ####
#replicate tillage effect

set.seed(42)
n_sites <- 50
depths  <- 1:100

site_params <- tibble(
  site_id   = paste0("site_", 1:n_sites),
  a         = rnorm(n_sites, mean = 25,    sd = 5),
  b         = rnorm(n_sites, mean = 0.035, sd = 0.005),
  eps_0_5   = rnorm(n_sites, mean = 0, sd = 0.5),
  eps_5_25  = rnorm(n_sites, mean = 0, sd = 0.5),
  eps_25_40 = rnorm(n_sites, mean = 0, sd = 0.3)
)

syn_depth <- crossing(site_params, depth_cm = depths) %>%
  mutate(
    soc_conc_ctrl  = a * exp(-b * depth_cm),
    bd             = 1.2 + 0.004 * depth_cm,
    trt_effect     = case_when(
      depth_cm <=  5 ~  5.0 + eps_0_5,
      depth_cm <= 25 ~ -1.5 + eps_5_25,
      depth_cm <= 40 ~ -0.3 + eps_25_40,
      TRUE           ~  0
    ),
    soc_conc_trt   = soc_conc_ctrl + trt_effect,
    soc_stock_ctrl = soc_conc_ctrl * bd * 0.01,
    soc_stock_trt  = soc_conc_trt  * bd * 0.01
  )

## Step 2: Recombine synthetic depth dataset into different depth increments ####

## Step 3: 


