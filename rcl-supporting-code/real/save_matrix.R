library(tidyverse)
# library(rcl)
library(glasso)
library(glmnet)

source("rcl.R")
source("cv_rcl.R")
source("simselex.R")

seed <- 4022
set.seed(seed)

select <- dplyr::select

# define glasso estimator function for the rcl.
inv_fun <- function(M, rho, ...){
  return( glasso::glasso(M, rho=rho)$wi )
}

# modify this path to the appropriate path on your computer
# setwd("~/Paper1_Biometrics/Data Analysis Files")
y <- read.csv("asa24_tn.d071919.csv")
dat <- readRDS("preprocessed_dat_log.rds") %>% arrange(SUBJECT_ID)

# metabolites with estimated measurement error variance > 2, whch are filtered
# out
# metabs_noisy <- c(21, 58, 63, 76, 96, 116, 183, 190, 195, 203, 234, 247, 249,
#                   274, 348, 362, 371, 395)
# dat <- dat[, setdiff(1:ncol(dat), metabs_noisy+2)]

merge_dat <- merge(dat, y, by.x="SUBJECT_ID", by.y="iid")

# nutrients to include
nutrients_inc <- c("tn_acar_asa24", "tn_alc_asa24", "tn_atoc_asa24", "tn_b12_add_asa24",
                   "tn_bcar_asa24", "tn_caff_asa24", "tn_calc_asa24", "tn_carb_asa24",
                   "tn_chole_asa24", "tn_choln_asa24", "tn_copp_asa24", "tn_cryp_asa24",
                   "tn_fdfe_asa24", "tn_fibe_asa24", "tn_iron_asa24", "tn_lyco_asa24",
                   "tn_lz_asa24", "tn_magn_asa24", "tn_mfat_asa24", "tn_mois_asa24",
                   "tn_niac_asa24", "tn_pfat_asa24", "tn_phos_asa24", "tn_pota_asa24",
                   "tn_prot_asa24", "tn_sele_asa24", "tn_sfat_asa24", "tn_sodi_asa24",
                   "tn_sugr_asa24", "tn_theo_asa24", "tn_vara_asa24", "tn_vb12_asa24",
                   "tn_vb1_asa24", "tn_vb2_asa24", "tn_vb6_asa24", "tn_vc_asa24",
                   "tn_vitd_asa24", "tn_vite_add_asa24", "tn_vk_asa24", "tn_zinc_asa24")
inc_col <- c("SUBJECT_ID", "task", nutrients_inc)

# average 24HR over month 0 to 6
y <- merge_dat %>% filter(VISIT==1) %>% select(all_of(inc_col)) %>%
  filter(task <= 3) %>%
  arrange(SUBJECT_ID) %>%
  group_by(SUBJECT_ID) %>%
  summarise(across( .cols=starts_with("tn_"),
                    .fns=list(mean=mean),
                    .names="{.col}")
  )

# remove subjects without both metabolite data and 24HR data.
dat <- dat %>% filter(SUBJECT_ID %in% y$SUBJECT_ID) %>%
  arrange(SUBJECT_ID)

# remove unidentified metabolites
# unidentified <- grep("^X_[0-9]+$", colnames(dat))
# dat <- dat[, -unidentified]


y <- select(y, -SUBJECT_ID)

W <- split(select(dat, -c(SUBJECT_ID, VISIT)), dat$SUBJECT_ID)

# run data analysis with glasso with rho=0.2 (as with the simulation study).
rho <- 0.2
n <- length(W)
p <- ncol(W[[1]])
k <- rep(2, times=length(unique(dat$SUBJECT_ID)))

# For subjects with only 1 replicate, fill in the other with the same value as
# the first replicate. This allows us to easily apply the RC method without
# affecting the results.
for (i in 1:n){
  for (j in 1:p){
    W[[i]][which(is.na(W[[i]][,j])), j] <- mean(W[[i]][,j], na.rm=TRUE)
  }
}

# average of replicates
W_bar <- t(sapply(W, colMeans, na.rm=TRUE, simplify=TRUE))

# estimate Sig_u, a diagonal matrix
SCov_u <- lapply(1:n,
                 function(i) cov(W[[i]]) )
SCov_u <- diag(diag( Reduce('+', SCov_u) / (sum(k) - n) ))

# estimate other quantities
mu_w_hat <- colSums( diag(k) %*% W_bar ) / sum(k)

S_w <- glasso::glasso( cov(W_bar), rho=rho )
SCov_w <- S_w$w
SCov_x <- SCov_w - SCov_u/2

Lambda_hat <- S_w$wi %*% SCov_x

y0 <- c(as.matrix(y[,"tn_caff_asa24"]))

# Run Naive, RC, and CS Lasso and obtain coefficient estimates for each
me_list <- list(
  k=k,
  y=y0,
  W=W
)

# Estimate empirical covariance matrice of Sig_u and Sig_x
# We save the matrix described in Web Table 6
# For matrices with $\rho=0.05$, saved as files "Sig_u.csv" and "Sig_x.csv"
# For matrices with $\rho=04$, saved as "Sig_u2.csv" and "Sig_x2.csv"
# These files are used to conduct simulations in Web Table 6


rho <- 0.05 # Sig_x, Sig_u

SCov_u_saved <- lapply(1:n,
                 function(i) cov(W[[i]]) )
SCov_u_saved <- Reduce('+', SCov_u_saved) / (sum(k) - n)

SCov_u_saved <- glasso::glasso( SCov_u_saved, rho = rho)$w

# Plot a heatmap for the resultant matrix
A <- cov2cor(SCov_u_saved)
cols <- colorRampPalette(c("blue", "white", "red"))(100)

breaks <- seq(-1, 1, length.out = length(cols) + 1)
# Plot
heatmap(A,
        Rowv = NA, Colv = NA,
        col = cols,
        scale = "none",
        breaks = breaks,
        main = "Covariance Matrix Heatmap",
        margins = c(6, 6))
write.csv(SCov_u_saved, file = "Sig_u.csv")


S_w <- glasso::glasso( cov(W_bar), rho=rho )
SCov_w <- S_w$w
SCov_x <- SCov_w - SCov_u_saved/2

# Plot a heatmap for the resultant matrix
B <- cov2cor(SCov_x)
heatmap(B,
        Rowv = NA, Colv = NA,
        col = cols,
        scale = "none",
        breaks = breaks,
        main = "Covariance Matrix Heatmap",
        margins = c(6, 6))
write.csv(SCov_x, file = "Sig_x.csv")

rho <- 0.4 # Sig_x2, Sig_u2

SCov_u_saved <- lapply(1:n,
                 function(i) cov(W[[i]]) )
SCov_u_saved <- Reduce('+', SCov_u_saved) / (sum(k) - n)

SCov_u_saved <- glasso::glasso( SCov_u_saved, rho = rho)$w

# Plot a heatmap for the resultant matrix
A <- cov2cor(SCov_u_saved)
cols <- colorRampPalette(c("blue", "white", "red"))(100)

breaks <- seq(-1, 1, length.out = length(cols) + 1)
# Plot
heatmap(A,
        Rowv = NA, Colv = NA,
        col = cols,
        scale = "none",
        breaks = breaks,
        main = "Covariance Matrix Heatmap",
        margins = c(6, 6))
write.csv(SCov_u_saved, file = "Sig_u2.csv")


S_w <- glasso::glasso( cov(W_bar), rho=rho )
SCov_w <- S_w$w
SCov_x <- SCov_w - SCov_u_saved/2

# Plot a heatmap for the resultant matrix
B <- cov2cor(SCov_x)
heatmap(B,
        Rowv = NA, Colv = NA,
        col = cols,
        scale = "none",
        breaks = breaks,
        main = "Covariance Matrix Heatmap",
        margins = c(6, 6))
write.csv(SCov_x, file = "Sig_x2.csv")

