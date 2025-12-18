This zip file contains all R code required to reproduce the figures and tables
of this article, as well as those in its supporting information. While code to
analyze the data used in the data analysis section is provided, the data itself
is not provided. Below are descriptions of each of the files in this folder.

# Files in the main folder

We first illustrate each file in the main folder

## main.R

This script should be run to perform the simulation study in the
article. Ensure that the working directory is set to the location of this folder
on your computer. This script will produce a csv file, results.csv. 

The file will implement True Lasso, Naive Lasso, RC Lasso (glasso), RC Lasso
(tapering), RC Lasso (known), CS Lasso, and SIMSELEX methods. It can be used for
results in Table 1, Web Table 3, Web Table 4, Web Table 5 with corresponding
option files.

## main_CoCo_GMUS.R

This script should be run to perform the simulation study in the
article. Ensure that the working directory is set to the location of this folder
on your computer. This script will produce a csv file, results.csv. 

The file will implement True Lasso, Naive Lasso, RC Lasso (glasso), RC Lasso
(tapering), RC Lasso (known), CS Lasso, CoCoLasso, GMUS, and SIMSELEX methods. It can be used for
results in Table 2 and Web Table 6 with corresponding option files.

## create_table.R

This file create all the tables in the main paper and Web Supplementary.
Ensure that the working directory and the file names for results are set to be
correct. 

## plot_main.R

This script should be run to generate Figure 1. It also produces data frames
which can be used to recreate Table 1. Ensure that the working directory is set
to the location of this folder on your computer.

## main_paramsearch.R

This script should be run to perform the simulation studies in Section 5.3 of
the article. Ensure that the working directory is set to the location of this
folder on your computer. This script should be used to produce 3 csv files:
param_search_tnsr.csv, param_search_rho.csv, and param_search_beta.csv. To
produce each of these, the appropriate lines of the script must be changed to
'tnsr', 'rho', or 'beta', as specified in the comments in the script. These csv
files will be used to generate Figure 3.

## plot_paramsearch.R

Analogous to plot_main.R, except that it is used to generate Figure 3 of the
article. Ensure that the working directory is set to the location of this folder
on your computer.

## main_mu_Z.R

Analogous to main.R, except that it is used to run the simulations of Section S1
of the Supporting Information.

## plot_mu_Z.csv

Analogous to plot_main.R, except that it is used to generate Figure S1.1 and
Table S1.1 of the Supporting Information. Ensure that the working directory is
set to the location of this folder on your computer.

## elbow_sim.R

Analogous to main.R, except that it is used to run the simulations to generate
the elbow plots in Figure S2.1 of the Supporting Information.

## webtable1.R

This script can be used to generate Web Table 1.

# Files in folder */supporting_code/*

*/supporting code/* contains main functions for implementation and options for
different tables and figures

## Files for implementation

### run_sim.R

This file contains a function (run_sim) used to run many of the simulation
studies discussed in the article. It also contains a function (get_elbow) used
to obtain the elbow plots for the implementation of CS Lasso for logistic
regression, discussed in the supporting information. Finally, it contains a
helper function (choose_matrix) used to generate diagonal, block-diagonal
covariance matrices with AR-1 structured blocks and block-diagonal covariance
matrices with CS structured blocks, which are used frequently in the simulations
of this article. The choose_matrix function also support manually input matrices
that saved as csv files.

### run_sim_mis.R

Analogous to run_sim.R, except that it is used specifically for the simulations
of  Web Table 5 in the Web Supplementary materials.

### run_sim_mu_Z.R

Analogous to run_sim.R, except that it is used to run the simulations of Section S1 of the Supporting Information.

### run_sim_param_search.R

Analogous to run_sim.R, except that it is used specifically for the simulations of Section 5.3 of the article.

### simselex.R

R code to implement SIMSELEX method. The code is based on the Matlab code
provided by (Nghiem and Potgieter, 2019).

## Option files

### options_gaussian.csv 

This file provides the parameters used for the simulation study in Section 4.1
of the article, specifically for Table 1 and Figure 1. It produces results of
linear regression in Table 1 and Figure 1 along with main.R.

### options_logistic.csv 

This file provides the parameters used for the simulation study in Section 4.1
of the article, specifically for Table 1 and Figure 1. It produces results of
logistic regression in Table 1 and Figure 1 when using with main.R.


### options_block.csv

This file provides parameters used for the simulation study in Section 4.4 and
Web Supplementary, specifically for Table 2 and Web Table 6. It produces results
in Table 2 and Web Table 6 when using with main_CoCo_GMUS.R.

### options_cs.csv

This file provides parameters used for the simulation study in Web
Supplementary, specifically Web Table 4. It produces results in Web Table 4 when
using with main.R.

### options_lowrate.csv

This file provides parameters used for the simulation study in Web
Supplementary, specifically Web Table 3. It produces results of Noise-to-signal
ratio = 0.25 in Web Table 3 when using with main.R.

### options_modrate.csv

This file provides parameters used for the simulation study in Web
Supplementary, specifically Web Table 3. It produces results of Noise-to-signal
ratio = 0.5 in Web Table 3 when using with main.R.

### options_beta.csv

This file provides the parameters used for the simulation study in Section 5.3 of the article, specifically for Figure 3, subplot (a).

### options_tnsr.csv

This file provides the parameters used for the simulation study in Section 5.3 of the article, specifically for Figure 3, subplot (b).

### options_rho.csv

This file provides the parameters used for the simulation study in Section 5.3 of the article, specifically for Figure 3, subplot (c).

### options_mu_Z.csv

This file provides the parameters used for the simulation study in Section S1 of the Supporting Information.

### elbow_options.R

This file provides the parameters used for the simulation study in Section S2 of the Supporting Information.

### Sig_u.csv and Sig_x.csv

Empirical covariance matrices ($\rho=0.05$) used in simulation of Web Table 6. 

### Sig_u2.csv and Sig_x2.csv

Empirical covariance matrices ($\rho=0.4$) used in simulation of Web Table 6. 

# Files in folder */parallel/*

This contains the parallel version of main.R and main_CoCo_GMUS.R (main_bsub.R
and main_CoCo_GMUS_bsub.R). Instead of run 500 itertations, the parallel version
computes one iteration with an assigned random seed. The file sumresult.R
summarize the results over 500 random seeds.

# Files in folder */real/*

## data_analysis_filtering.R

Contains code to preprocess metabolomics and dietary recall data used in the
data analysis section of the article. This code produces an RDS file,
preprocessed_dat_log.rds. This will be used to generate the results of Table 3.

## rcl_analysis.R

Runs Naive Lasso, RC Lasso, CS Lasso and SIMSELEX on preprocessed metabolomics
and dietary recall data to produce the results of Table 3.

## save_matrix.R

The file to compute empirical covariance matrices Sig_u.csv, Sig_x.csv,
Sig_u2.csv, and Sig_x2.csv based on real data.

## cv_rcl.R, rcl.R, simselex.R

Supporting files for real data analysis that implement RC Lasso and SIMESELEX.

