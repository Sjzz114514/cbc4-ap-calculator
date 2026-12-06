# CBC4-AP Research Calculator and Frozen Standalone Parameters

Open-source research prototype, locked model parameters, and Python replay module accompanying the multicohort study:

> **A Minimal First-24-Hour Complete Blood Count Panel to Augment Clinical Severity Scores in Acute Pancreatitis: Development, Multicohort External Validation, and Local Updating**

## Research Use Notice

This repository is provided strictly for **transparent academic reproduction, external benchmarking, and methodological validation**. It is **not** a certified medical device and must **not** be used for clinical diagnosis, triage, or individual treatment decisions without local calibration verification, hospital-specific updating, and prospective clinical evaluation.

## Included Files

| File | Description |
|---|---|
| `CBC4_AP_Research_Calculator.html` (`index.html`) | Self-contained, zero-dependency browser-based research calculator implementing locked standalone CBC4 equations (WBC, RBC, PLT, RDW-CV) across four clinical horizons, with optional user-supplied site-level two-parameter local logistic updating (`α + β · LP_frozen`) for day-14 adverse hospital course and explicit missing-value median-imputation notices. |
| `cbc4_ap_frozen_parameters.json` | Exact locked MIMIC-IV full-development standalone CBC4 parameters (training medians, 3-knot restricted cubic spline knots, standardization centers/scales, intercepts, and standardized ridge coefficients). |
| `cbc4_ap_frozen_formula.py` | Standalone Python replay module reproducing locked R predictions to machine precision (`<10⁻¹⁵` maximum absolute probability discrepancy). |

## Quick Start

### 1. Browser Calculator (Zero Installation)
Open `CBC4_AP_Research_Calculator.html` directly in any modern browser (Chrome, Edge, Firefox, or Safari), or use the GitHub Pages live viewer if enabled.

### 2. Python Replay
```python
from cbc4_ap_frozen_formula import predict_cbc4

result = predict_cbc4(wbc=12.5, rbc=3.6, plt=160.0, rdw=15.2, endpoint="adverse14")
print(result)
```
Supported `endpoint` keys: `"adverse14"`, `"death28_allcause"`, `"hospital_death"`, and `"Ob_composite2"` (days 1–7 new-onset ventilatory support, vasopressor support, or KDIGO AKI stage ≥2). Optional site-level D14 two-parameter updating is supported via `local_b0` and `local_b1`.

## Source Data & Full Analysis Pipeline

All five source databases analyzed in the study (MIMIC-IV v3.1, eICU-CRD v2.0, NWICU v0.1.0, MIMIC-III CareVue v1.4, and Zigong Infection-ICU v1.1) are publicly accessible to credentialed researchers via [PhysioNet](https://physionet.org/) under PhysioNet Credentialed Health Data Use Agreements (version 1.5.0). No patient-level data are stored in this repository.

Full multicohort extraction, model development, external validation, and sensitivity analysis scripts will be archived in this repository upon final publication (and are available to journal editors and peer reviewers upon request during peer review).

## License

Released under the [MIT License](LICENSE).
