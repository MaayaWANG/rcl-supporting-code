setwd("supporting_code/results_modrate")

files <- list.files(pattern = "^seed[0-9]+\\.csv$")
f1 <- read.csv(files[1])

# files2 <- list.files(path = "../results_sim", 
# 		     pattern = "^seed[0-9]+\\.csv$",
# 		     full.names = TRUE)
# files2

opt_df <- f1[, 2:12]

nlam <- 100

rowSDs <- function(df){
  apply(df, 1, sd)
}


n <- length(files)
print(n)
d <- nrow(f1)
print(d)

df_lam <- as.data.frame(matrix(0, d, 2 * nlam))

l1err <- matrix(rep(NA, d * n), d, n)
l1err_S0 <- matrix(rep(NA, d * n), d, n)
l1preerr_nv <- matrix(rep(NA, d * n), d, n)
l1preerr_ms <- matrix(rep(NA, d * n), d, n)
l1preerr_cc <- matrix(rep(NA, d * n), d, n)
gof <- matrix(rep(NA, d * n), d, n)
gof_adj <- matrix(rep(NA, d * n), d, n)
time <- matrix(rep(NA, d * n), d, n)

for (i in 1:n){
  f <- read.csv(files[i])

  df_lam <- df_lam + f[, 13:212] / n

  # f2 <- read.csv(files2[i])
  # df_lam[c(6, 13), ] <- df_lam[c(6, 13), ] + f2[, 13:212] / n

  l1err[, i] <- f[, 213]
  l1err_S0[, i] <- f[, 214]
  l1preerr_nv[, i] <- f[, 215]
  l1preerr_ms[, i] <- f[, 216]
  l1preerr_cc[, i] <- f[, 217]
  gof[, i] <- f[, 218]
  gof_adj[, i] <- f[, 219]
  time[, i] <- f[, 220]
}

sum_df <- data.frame(l1err = rowMeans(l1err),
		     l1err_sd = rowSDs(l1err), 
		     l1err_S0 = rowMeans(l1err_S0),
	   	     l1err_S0_sd = rowSDs(l1err_S0),
		     l1preerr_nv = rowMeans(l1preerr_nv),
		     l1preerr_nv_sd = rowSDs(l1preerr_nv),
		     l1preerr_ms = rowMeans(l1preerr_ms),
		     l1preerr_ms_sd = rowSDs(l1preerr_ms),
		     l1preerr_cc = rowMeans(l1preerr_cc),
		     l1preerr_cc_sd = rowSDs(l1preerr_cc),
   		     gof = rowMeans(gof), gof_sd = rowSDs(gof),
		     gof_adj = rowMeans(gof_adj), gof_adj_sd = rowSDs(gof_adj),
		     time = rowMeans(time), time_sd = rowSDs(time))
#opt_df
#sum_df

sum_df <- cbind(opt_df, df_lam, sum_df)
write.csv(sum_df, "sumres.csv")


