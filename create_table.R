library(dplyr)
library(tidyr)
library(knitr)
library(kableExtra)


read_results <- function(filename, methods, mode){
  df <- read.csv(filename)[, -1]
  if (mode == 1){
    df[, 10] <- methods
  } else{
    df <- rbind(df[1:6, ], rep(0, ncol(df)), df[7:nrow(df), ])
    df <- rbind(df[1:15, ], rep(0, ncol(df)), df[16:nrow(df), ])

    df[7, 8] <- "Sig_x.csv"
    df[16, 8] <- "Sig_x2.csv"
    df[, 10] <- methods
  }   
  df <- df[, c(8, 10, 212:227)]
  # Combine mean (sd)
  df <- df %>%
    mutate(
      l1err = sprintf("%.3f (%.3f)", l1err, l1err_sd),
      l1err_S0 = sprintf("%.3f (%.3f)", l1err_S0, l1err_S0_sd),
      l1preerr_nv = sprintf("%.3f (%.3f)", l1preerr_nv, l1preerr_nv_sd),
      l1preerr_ms = sprintf("%.3f (%.3f)", l1preerr_ms, l1preerr_ms_sd),
      l1preerr_cc = sprintf("%.3f (%.3f)", l1preerr_cc, l1preerr_cc_sd),
      gof = sprintf("%.3f (%.3f)", gof, gof_sd),
      gof_adj = sprintf("%.3f (%.3f)", gof_adj, gof_adj_sd),
      time = sprintf("%.3f", time),
    )

  # Pivot wider
  df_wide <- df %>%
    dplyr::select(V8, V10, l1err, l1err_S0, 
          l1preerr_nv, l1preerr_ms, l1preerr_cc,
          gof, gof_adj, time) %>%
    pivot_wider(
      names_from = V8,
      values_from = c(l1err, l1err_S0, 
          l1preerr_nv, l1preerr_ms, l1preerr_cc,
          gof, gof_adj, time)
    )

  if (mode == 1){ 
    # Reorder columns
    df_wide <- df_wide %>%
      dplyr::select(V10, starts_with("l1err_diag"), starts_with("l1err_S0_diag"),
            starts_with("l1preerr_nv_diag"), starts_with("l1preerr_ms_diag"),
            starts_with("l1preerr_cc_diag"), starts_with("gof_diag"),
            starts_with("gof_adj_diag"), starts_with("time_diag"),
            starts_with("l1err_block"), starts_with("l1err_S0_block"),
            starts_with("l1preerr_nv_block"), starts_with("l1preerr_ms_block"),
            starts_with("l1preerr_cc_block"), starts_with("gof_block"),
            starts_with("gof_adj_block"), starts_with("time_block"))


    # Rename columns for table
    colnames(df_wide) <- c("Method", "l", "l(S)", 
            "l1preerr_nv", "l1preerr_ms", "l1preerr_cc",
            "gof", "gof_adj", "time",
            "l", "l(S)", 
            "l1preerr_nv", "l1preerr_ms", "l1preerr_cc",
            "gof", "gof_adj", "time")

    return(df_wide)
  } else{
    df_wide <- df_wide %>%
    dplyr:::select(V10, starts_with("l1err_block"), starts_with("l1err_S0_block"),
            starts_with("l1preerr_nv_block"), starts_with("l1preerr_ms_block"),
            starts_with("l1preerr_cc_block"), starts_with("gof_block"),
            starts_with("gof_adj_block"), starts_with("time_block"),
            starts_with("l1err_Sig_x.csv"), starts_with("l1err_S0_Sig_x.csv"),
            starts_with("l1preerr_nv_Sig_x.csv"), starts_with("l1preerr_ms_Sig_x.csv"),
            starts_with("l1preerr_cc_Sig_x.csv"), starts_with("gof_Sig_x.csv"),
            starts_with("gof_adj_Sig_x.csv"), starts_with("time_Sig_x.csv"),
            starts_with("l1err_Sig_x2.csv"), starts_with("l1err_S0_Sig_x2.csv"),
            starts_with("l1preerr_nv_Sig_x2.csv"), starts_with("l1preerr_ms_Sig_x2.csv"),
            starts_with("l1preerr_cc_Sig_x2.csv"), starts_with("gof_Sig_x2.csv"),
            starts_with("gof_adj_Sig_x2.csv"), starts_with("time_Sig_x2.csv"))

    # Rename columns for table
    colnames(df_wide) <- c("Method", "l", "l(S)", 
            "l1preerr_nv", "l1preerr_ms", "l1preerr_cc",
            "gof", "gof_adj", "time",
            "l", "l(S)", 
            "l1preerr_nv", "l1preerr_ms", "l1preerr_cc",
            "gof", "gof_adj", "time",
            "l", "l(S)", 
            "l1preerr_nv", "l1preerr_ms", "l1preerr_cc",
            "gof", "gof_adj", "time")

    return(df_wide)
  }
}

# Create Table 1  in the main paper
filename <- "supporting_code/results/sumres_g.csv"
methods <- c("CS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True",
             "CS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True")

df_wide_g <- read_results(filename, methods, mode = 1)

filename <- "supporting_code/results/sumres_l.csv"
df_wide_l <- read_results(filename, methods, mode = 1)

#####################################################################
##### Create Table 1 for linear regression
#####################################################################
col.err <- c(1, 2, 3, 6, 10, 11, 14)
col.pre <- c(1, 4, 5, 6, 12, 13, 14)
col.gof <- c(1, 7, 8, 9, 15, 16, 17)

a <- c(7, 2, 3, 5, 4, 1, 6) #without coco
df_wide_g[a, col.err] %>%
  kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
  add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide_g[a, col.pre] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide_g[a, col.gof] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

######################################################################
##### Create Table 1 for logistic regression
######################################################################
df_wide_l[a, col.err] %>%
  kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
  add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide_l[a, col.pre] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide_l[a, col.gof] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))


# # Save csv file
# df.err.g <- df_wide_g[a, col.err]
# df.err.l <- df_wide_l[a, col.err]

# df.err <- cbind(df.err.g, df.err.l[, -1])
# colnames(df.err) <- NULL
# write.csv(df.err, "est.csv", row.names = FALSE, quote = FALSE)

# # df.pre.g <- df_wide_g[a, c(1, 6, 9, 14, 17)]
# # df.pre.l <- df_wide_l[a, c(1, 6, 9, 14, 17)]

# # df.pre <- cbind(df.pre.g, df.pre.l[, -1])
# # colnames(df.pre) <- NULL
# # write.csv(df.pre, "pre.csv", row.names = FALSE, quote = FALSE)

#######################################################################
##### Create Table 2 and Web Table 6
#######################################################################
filename <- "supporting_code/results/sumres_blc.csv"
methods <- c("Coco", "CS", "GMUS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True",
             "Coco", "CS", "GMUS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True",
             "Coco", "CS", "GMUS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True")

df_wide <- read_results(filename, methods, mode = 2)

#######################################################################
##### Create Table 2
#######################################################################
#a <- c(7, 2, 3, 5, 4, 1, 6) #without coco and GMUS
a <- c(9, 4, 5, 7, 6, 2, 1, 3, 8) #with coco and GMUS
df_wide[a, c(1, 2, 3, 6, 8, 9)] %>%
  kable("latex", booktabs = TRUE, escape = FALSE, align = "c")

######################################################################
##### Create Web Table 6
######################################################################
df_wide[a, c(1, 10, 11, 14, 16, 17, 18, 19, 22, 24, 25)] %>%
  kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
  add_header_above(c(" " = 1, "Empirical" = 2, "Empirical2" = 2))

# df_wide[a, c(1, 7, 8, 9, 15, 16, 17, 23, 24, 25)] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Block" = 2, "Empirical" = 2, "Empirical" = 2))


# # Save csv file
# col.err <- c(1, 2, 3, 6, 8, 9)
# df.err <- df_wide[a, col.err]

# colnames(df.err) <- NULL
# write.csv(df.err, "est_blc.csv", row.names = FALSE, quote = FALSE)


# a <- c(9, 4, 5, 6, 2, 1, 3, 8) #with coco and GMUS
# col.err <- c(1, 10, 11, 14, 16, 17, 18, 19, 22, 24, 25)
# df.err <- df_wide[a, col.err]

# colnames(df.err) <- NULL
# write.csv(df.err, "est_emp.csv", row.names = FALSE, quote = FALSE)

######################################################################
##### Create Web Table 3
######################################################################

filename <- "supporting_code/results/sumres_lr.csv"
methods <- c("CS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True",
             "CS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True")

df_wide_lr <- read_results(filename, methods, mode = 1)

filename <- "sumres_mr.csv"
df_wide_mr <- read_results(filename, methods, mode = 1)

# Create grouped LaTeX table
col.err <- c(1, 2, 3, 6, 10, 11, 14)
col.pre <- c(1, 4, 5, 6, 12, 13, 14)
col.gof <- c(1, 7, 8, 9, 15, 16, 17)

###################################################################
##### Create Web Table 3 for noise-to-signal ratio = 0.25
###################################################################
a <- c(7, 2, 3, 5, 4)
df_wide_lr[a, col.err] %>%
  kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
  add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide_lr[a, col.pre] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide_lr[a, col.gof] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df.err <- df_wide_lr[a, col.err]

# colnames(df.err) <- NULL
# write.csv(df.err, "est_lr.csv", row.names = FALSE, quote = FALSE)

###################################################################
##### Create Web Table 3 for noise-to-signal ratio = 0.5
###################################################################
a <- c(7, 2, 3, 5, 4)
df_wide_mr[a, col.err] %>%
  kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
  add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide_mr[a, col.pre] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide_mr[a, col.gof] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df.err <- df_wide_mr[a, col.err]

# colnames(df.err) <- NULL
# write.csv(df.err, "est_mr.csv", row.names = FALSE, quote = FALSE)

######################################################################
##### Create Web Table 4
######################################################################
df <- read.csv("supporting_code/results/sumres_cs.csv")[, -1]

df[, 10] <- c("CS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True",
              "CS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True")

df <- df[, c(8, 10, 212:227)]
# Combine mean (sd)
df <- df %>%
  mutate(
    l1err = sprintf("%.3f (%.3f)", l1err, l1err_sd),
    l1err_S0 = sprintf("%.3f (%.3f)", l1err_S0, l1err_S0_sd),
    l1preerr_nv = sprintf("%.3f (%.3f)", l1preerr_nv, l1preerr_nv_sd),
    l1preerr_ms = sprintf("%.3f (%.3f)", l1preerr_ms, l1preerr_ms_sd),
    l1preerr_cc = sprintf("%.3f (%.3f)", l1preerr_cc, l1preerr_cc_sd),
    gof = sprintf("%.3f (%.3f)", gof, gof_sd),
    gof_adj = sprintf("%.3f (%.3f)", gof_adj, gof_adj_sd),
    time = sprintf("%.3f", time),
  )

df$V8 <- c(rep("binomial", 7), rep("gaussian", 7))

# Pivot wider
df_wide <- df %>%
  dplyr::select(V8, V10, l1err, l1err_S0, 
         l1preerr_nv, l1preerr_ms, l1preerr_cc,
         gof, gof_adj, time) %>%
  pivot_wider(
    names_from = V8,
    values_from = c(l1err, l1err_S0, 
         l1preerr_nv, l1preerr_ms, l1preerr_cc,
         gof, gof_adj, time)
  )

# Reorder columns
df_wide <- df_wide %>%
  dplyr::select(V10, starts_with("l1err_gaussian"), starts_with("l1err_S0_gaussian"),
         starts_with("l1preerr_nv_gaussian"), starts_with("l1preerr_ms_gaussian"),
         starts_with("l1preerr_cc_gaussian"), starts_with("gof_gaussian"),
         starts_with("gof_adj_gaussian"), starts_with("time_gaussian"),
         starts_with("l1err_binomial"), starts_with("l1err_S0_binomial"),
         starts_with("l1preerr_nv_binomial"), starts_with("l1preerr_ms_binomial"),
         starts_with("l1preerr_cc_binomial"), starts_with("gof_binomial"),
         starts_with("gof_adj_binomial"), starts_with("time_binomial"))


# Rename columns for table
colnames(df_wide) <- c("Method", "l", "l(S)", 
         "l1preerr_nv", "l1preerr_ms", "l1preerr_cc",
         "gof", "gof_adj", "time",
         "l", "l(S)", 
         "l1preerr_nv", "l1preerr_ms", "l1preerr_cc",
         "gof", "gof_adj", "time")



# Create grouped LaTeX table
col.err <- c(1, 2, 3, 6, 10, 11, 14)
col.pre <- c(1, 4, 5, 6, 12, 13, 14)
col.gof <- c(1, 7, 8, 9, 15, 16, 17)

#######################################################################
##### Create Web Table 4
#######################################################################
a <- c(7, 2, 3, 5, 4, 1, 6)
df_wide[a, col.err] %>%
  kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
  add_header_above(c(" " = 1, "Linear" = 2, "Logistic" = 2))

# df_wide[a, col.pre] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df_wide[a, col.gof] %>%
#   kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
#   add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df.err <- df_wide[a, col.err]

# colnames(df.err) <- NULL
# write.csv(df.err, "est_cs.csv", row.names = FALSE, quote = FALSE)

######################################################################
##### Create Web Table 5
######################################################################

filename <- "supporting_code/results/sumres_mis.csv"
methods <- c("CS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True",
             "CS", "Naive", "RC (glasso)", "RC (known)", "RC (tapering)", "SIMSELEX", "True")

df_wide <- read_results(filename, methods, mode = 1)

a <- c(7, 2, 3, 5, 4, 1, 6) #without coco
col.err <- c(1, 2, 3, 6, 8, 9, 10, 11, 14, 16, 17)

df_wide[a, col.err] %>%
  kable("latex", booktabs = TRUE, escape = FALSE, align = "c") %>%
  add_header_above(c(" " = 1, "Diagonal" = 2, "Block" = 2))

# df.err <- df_wide[a, col.err]

# colnames(df.err) <- NULL
# write.csv(df.err, "est_mis.csv", row.names = FALSE, quote = FALSE)


