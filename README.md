> Project for *Statistics for Data Science* — M.Sc. Data Science, A.Y. 2024/25

# Statistical Paradises and Paradoxes in Big Data

**Course:** Statistics for Data Science
**University:** Università di Pisa — Master's in Data Science & Business Informatics
**Academic Year:** 2024/25
**Authors:** Federica Braghin, Chiara Capodagli, Francesco Secoli

# Statistical Paradises and Paradoxes in Big Data (https://doi.org/10.1214/18-AOAS1161SF)

This R script investigates the reliability of survey data in the context of the 2016 US election, focusing on the CCES survey (https://cces.gov.harvard.edu/). It compares survey estimates to official results, quantifying how selection bias and data defects can undermine the value of large datasets.

## Package needed

To run this analysis, simply make sure you have the `ggplot2` package installed. All other functions use only base R.


## Data Source

The analysis uses the `g2016.rda` (https://www.rdocumentation.org/packages/ddi/versions/0.1.0/topics/g2016) dataset, which contains both survey and official election results at the state and national level.

## Main Features

- **Data Defect Correlation (DDC):**  
	Measures the correlation between survey participation and the variable of interest (e.g., voting for Trump). A high DDC means the survey is systematically missing or over-representing certain groups, leading to bias.

- **Sample Efficiency:**  
	Calculates the effective sample size after accounting for bias. Even with thousands of respondents, the true information content can be much lower if selection bias is present.

- **Systematic Bias Regression:**  
	Uses regression to show how bias (measured by DDC) increases with population size, illustrating the Law of Large Populations: more data does not always mean better data.

- **State-level Analysis:**  
	All metrics are computed for each state, allowing for a granular view of where and how survey bias manifests.

## Key Functions

- `ddi(rho)`:  
	Returns the average squared correlation between selection and outcome, quantifying data quality.

- `dropout_odds(f)`:  
	Calculates the odds of a unit not responding, based on the fraction of the population sampled.

- `ddi_srs(N)`:  
	Provides a benchmark for data quality under ideal random sampling.

- `z_llp(N, rho)`:  
	Computes the expected bias magnitude as population size increases, per Meng's Law of Large Populations.

- `design_effect(N, DI)`:  
	Quantifies how much the variance or bias is inflated due to data defects.

- `n_eff_star(DI, f)`:  
	Estimates the effective sample size, showing how much information is lost due to bias.

- `rho_from_truth(G_hat, G_true, f, sigmaG)`:  
	Estimates the selection bias by comparing survey results to ground truth.

- `ddc(mu, muhat, N, n)`:  
	Calculates DDC for binary outcomes (e.g., vote share).

## Presentation

A full walkthrough of the methodology and results, including all plots, 
is available in [`slides.pdf`](slides.pdf).
## How to Run

1. Install R (≥ 4.0)
2. Install required packages:
```r
   install.packages("ggplot2")
   install.packages("ddi")
```
3. Run `code.R` — the 6 plots are saved automatically in the working directory
