# CBC4-AP Research Calculator and Model Parameters

Open-source research calculator, full-development standalone and joint Score + CBC4 parameters, and Python code for calculating predicted risks accompanying the study:

> **Four Routine Blood Count Measures Improve Prediction of 14-Day Adverse Hospital Course in Acute Pancreatitis Across Five Electronic Health Record Cohorts**

## Live Interactive Research Calculator

- Browser-based calculator: [https://sjzz114514.github.io/cbc4-ap-calculator/](https://sjzz114514.github.io/cbc4-ap-calculator/)

## Research Use Notice

This repository is intended strictly for **academic reproduction, external benchmarking, and methodological research**. It is **not** a certified medical device and must **not** be used for clinical diagnosis, triage, or individual treatment decisions without local calibration verification, site-specific updating, and prospective multicenter evaluation. The calculator outputs continuous linear predictors and risk probabilities only (without conformal prediction sets).

## Included Files

| File | Description |
|---|---|
| `CBC4_AP_Research_Calculator.html` (`index.html`) | Browser-based research calculator supporting standalone CBC4 and joint Score + CBC4 modes (`BISAP5`, `BISAP4`, `BISAP3`, `SIRS`), optional user-supplied D14 two-parameter local recalibration (`b₀ + b₁ · LP`), median imputation notices, and input range validation. |
| `cbc4_ap_frozen_parameters.json` | MIMIC-IV full-development standalone CBC4 parameters (3-knot restricted cubic spline ridge logistic models for 14-day adverse course, 28-day mortality, and in-hospital mortality; linear ridge logistic model for new organ deterioration from 24 hours through day 7). |
| `cbc4_joint_model_parameters.json` | MIMIC-IV full-development joint Score + CBC4 parameters (17 models spanning `BISAP5`, `BISAP4`, `BISAP3`, `SIRS`, and `SIRS-RR` paired with CBC4 across clinical and organ outcomes). |
| `cbc4_ap_frozen_formula.py` | Python module (`predict_cbc4`, `predict_joint_cbc4`) with median imputation, integer score validation, physiological range checks, and built-in reference verification tests. |

## Source Data

All five underlying clinical databases are deidentified public EHR repositories hosted on [PhysioNet](https://physionet.org/) under Credentialed Health Data Use Agreements (v1.5.0): MIMIC-IV v3.1 (doi:10.13026/kpb9-mt58), eICU-CRD v2.0 (doi:10.13026/C2WM1R), NWICU v0.1.0 (doi:10.13026/s84w-1829), MIMIC-III Clinical Database CareVue subset v1.4 (doi:10.13026/8a4q-w170), and the Zigong Fourth People's Hospital ICU database v1.1 (doi:10.13026/xpt9-z726). Only aggregate spline-regression coefficients and population quantile knots are distributed in this repository; no patient-level data are included. Distribution of derived model weights remains subject to PhysioNet derived-model sharing guidance.
