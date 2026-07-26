
## 🚗 Non-Parametric Analysis of Fuel Efficiency & Engine Power 

An empirical non-parametric statistical study exploring the non-linear relationship between engine horsepower ($X$) 
and fuel efficiency ($Y$, miles per gallon) across $n = 392$ automobile models from the 
Auto dataset (ISLR2).

## 🎯 Executive Summary & Objectives

Parametric models often impose overly restrictive assumptions that risk misspecification bias when analyzing real-world
complex systems. This project applies non-parametric regression and density estimation 
techniques to let the data determine the structural shape of fuel efficiency curves without
assuming a predetermined functional form.

### Key Questions 

Marginal Distributions: 

What structural insights do non-parametric density estimates reveal about vehicle
horsepower distributions?

Model Selection:

How do kernel-based smoothing methods perform against penalised splines in 
capturing non-linear relationships?

Bandwidth Optimization: 

How sensitive are local estimators to bandwidth parameter selection ($h$)?

## 📊 Key FindingsBimodal Fleet Segmentation: 

Kernel Density Estimation (KDE) identified a distinct bimodal distribution in 
horsepower (peaks at ~75–90 hp for economy cars and ~150 hp for muscle cars), capturing the
1970s–1980s automotive market segmentation.

Strong Non-Linearity: Fuel efficiency drops steeply
and concavely as horsepower increases from 46 hp to 120 hp, leveling off significantly above 
150 hp.

Methodological Convergence: 

All three non-parametric techniques converged on virtually
identical fitted curves:

Nadaraya-Watson Estimator (NWE): $\text{RMSE} = 4.1867\text{ mpg}$ ($h = 11.7\text{ hp}$)

Local Polynomial Estimator (LPE, $p=1$): $\text{RMSE} = 4.2431\text{ mpg}$ ($h = 10.0\text{ hp}$ 
via LOO-CV)

P-Splines (GCV): $\text{RMSE} = 4.2458\text{ mpg}$ ($\text{edf} = 7.4$)

Boundary & Sparsity Robustness: 

LPE and P-splines mitigated edge bias in sparse regions
(high-horsepower muscle cars $> 150\text{ hp}$).

## 🔬 Mathematical Formulations

$$
\text{KDE: } \hat{f}(x) = \frac{1}{nh} \sum_{i=1}^{n} K\left(\frac{X_i - x}{h}\right)
$$
$$
\text{NWE: } \hat{m}(x) = \frac{\sum_{i=1}^{n} K_h(X_i - x) Y_i}{\sum_{i=1}^{n} K_h(X_i - x)}
$$
$$
\text{LPE: } \hat{\beta} = \arg\min_{\beta} \sum_{i=1}^{n} \left(Y_i - \sum_{k=0}^{p} \beta_k (X_i - x)^k \right)^2 K_h(X_i - x)
$$


## 📂 Repository Structure.

├── README.md

├── scripts/

│   └── 01_nonparametric_analysis.R            # Standalone R script

├── reports/

│   ├── nonparametric_analysis_report.Rmd      # R Markdown source report

│   └── Nonparametric_Analysis_Report.pdf      # Compiled PDF report

└── plots/                                     # Exported high-res figures

    ├── fig1_scatterplot.png
    
    ├── fig2_kde_distributions.png
    
    ├── fig3_lpe_bandwidth_selection.png
    
    ├── fig4_nwe_bandwidth_effect.png
    
    ├── fig5_nonparametric_fits.png
    
    └── fig6_residual_analysis.png


## 📄 Rendering the Report Locally

You can render the R Markdown report directly to PDF or HTML from
R or RStudio:

Via R Terminal/ Script:rmarkdown::render("reports/nonparametric_analysis_report.Rmd")

Via RStudio: Open reports/nonparametric_analysis_report.Rmd and click the Knit button.


## 🛠️ Stack & ToolsLanguage:

R & R Markdown (knitr, rmarkdown)Packages: ISLR2,
KernSmooth, mgcv, stats

Methodologies: Kernel Density Estimation, 
Nadaraya-Watson Smoothing, Local Polynomial Regression, P-Splines, 
Leave-One-Out Cross-Validation (LOO-CV), Generalized Cross-Validation (GCV).

## 👥 Author & Academic Context

Developed as part of the Density Estimation and Non-Parametric 
Regression course at Hasselt University (UHasselt).

### Author: 
Joffre Sanchez C.