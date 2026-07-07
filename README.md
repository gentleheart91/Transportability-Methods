# Transportability Methods

## Overview

This repository contains the R code used to evaluate transportability methods for estimating treatment effects across temporally evolving populations using real-world data.

The analyses compare established transportability approaches, including inverse odds of selection weighting (IOSW), inverse probability of treatment weighting (IPTW), parametric outcome modeling, Super Learner, and Bayesian Additive Regression Trees (BART), within a target trial emulation framework.

The accompanying manuscript evaluates how changes in patient characteristics, treatment practices, and population overlap over time influence the performance of transportability methods.

---

## Repository Contents

* **1_Cohort creation.R** – Cohort construction and application of study eligibility criteria.
* **2_Exposure definition.R** – Identification and definition of treatment exposure.
* **3_Outcome definition.R** – Definition of study outcomes.
* **4_Covariates definition.R** – Construction of baseline covariates.
* **5_Descriptive analysis.R** – Baseline characteristics and descriptive analyses.
* **6_IPTW.R** – Within-population analyses using inverse probability of treatment weighting.
* **7_Incidence rate calculation.R** – Estimation of incidence rates, incidence rate ratios, and incidence rate differences.
* **8_plots.R** – Generation of manuscript figures and visualizations.
* **9_IOSW.R** – Forward transportability analyses using inverse odds of selection weighting.
* **10_Outcome modeling.R** – Transportability analyses using parametric outcome models, Super Learner, and Bayesian Additive Regression Trees (BART).
* **11_confidence interval.R** – Bootstrap and Bayesian uncertainty estimation.
* **12_Resticted_pop_definition.R** – Sensitivity analyses using alternative study population definitions.
* **13_IOSW_Reverse_Analysis.R** – Reverse temporal transportability analyses.

---

## Data Availability

This repository **does not contain patient-level data**.

The analyses were conducted using data from the Clinical Practice Research Datalink (CPRD) Aurum, linked with Hospital Episode Statistics (HES) and Office for National Statistics (ONS) mortality records. These data are subject to data sharing agreements with the CPRD's RDG and do not permit sharing with third parties.

This repository provides the analytical code required to reproduce the study workflow, assuming appropriate access to the underlying data sources.

---

## Associated Manuscript

The manuscript associated with this repository is currently under review.

The citation and DOI will be added here following publication.

---

## Citation

If you use or build upon this code, please cite the associated publication once available.

