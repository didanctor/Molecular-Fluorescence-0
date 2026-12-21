# Molecular Fluorescence: Concentration, Spatial Attenuation, and Excitation Dependence
This repository contains the experimental data, analysis code, and LaTeX manuscript for a molecular fluorescence experiment conducted at Tel Aviv University. The experiment studies the fluorescence of fluorescein, rhodamine 6G, and rhodamine B as a function of concentration, position along the excitation beam, and excitation intensity. The analysis includes spectral integration, linear and nonlinear fitting, uncertainty propagation, and spatial image processing. The code produces fluorescence spectra, fitted curves, residual plots, fit parameters, and statistical measures used in the analysis.
`main.tex` | Typesets the manuscript in REVTeX 4.2 format.| | `main.pdf` after compilation in Overleaf.
`README.md` | Describes the repository and its files.| | This project guide. 
`README.txt` | Contains the earlier revision notes.| | Plain-text notes on changes and missing files. |

## Notebook Structure (`FluorescenceLab (2).ipynb`)

The notebook implements the data-processing, fitting, and plotting pipeline for **Part A** (concentration dependence) and **Part C** (excitation-intensity dependence), reading input data from `Liel_Idan.zip`.

### Part A — Concentration Dependence
- **Cell 1 — Spectra, Smoothing, and Integrated Fluorescence ($F$):** Plots emission spectra across all concentrations for each of the three solutes (raw data and smoothed curves using `medfilt` and `savgol_filter`), and generates three scatter plots of integrated fluorescence intensity $F$ (computed via trapezoidal integration of the spectra) versus concentration $c$.
- **Cell 2 — Full-Range Nonlinear Fits ($S_1$ and $S_2$):** Fits $F(c)$ across the full concentration range using the $S_1$ and $S_2$ models, outputting three fit plots, three corresponding residual plots, fitted parameters, and goodness-of-fit metrics.
- **Cell 3 — Emission Peak Wavelength ($\lambda_{\max}$):** Identifies the emission peak wavelength for each spectrum using `find_peaks` and generates three scatter plots of $\lambda_{\max}$ versus concentration $c$ with linear interpolation.
- **Cell 4 — Low-Concentration Linear Fits:** Performs linear fits of $F$ versus $c$ over the five lowest concentrations for each solute, outputting a fit plot, three corresponding residual plots, and fit parameters/metrics.

Part B — Spatial Fluorescence Attenuation

The spatial analysis uses 33 beam photographs to investigate fluorescence attenuation along the excitation beam.

The photographs and corresponding fit plots are organized into four directories:

- **01_green/** — Green excitation.
- **02_blue/** — Blue excitation.
- **03_white/** — White excitation.
- **04_candidate_blue_repeats_unverified/** — Photographs with unverified excitation or concentration assignments.
Each directory contains the original photographs, individual fit plots, and a combined PDF report.
The analysis extracts background-corrected green-channel intensity profiles, excludes saturated regions, and compares exponential and entrance-corrected exponential models using residuals, R², and AICc.

### Part C — Excitation-Intensity Dependence
- **Cell 5 — LED Spectra and Integrated Excitation Intensity ($I_0$):** Plots measured LED excitation spectra across knob settings $n$ (raw data and smoothed curves) and a scatter plot of total integrated intensity $I_0$ versus $n$ (analogous to Cell 1).
- **Cell 6 — Fluorescence Spectra and Linear Fit ($F$ vs. $I_0$):** Plots fluorescence emission spectra across knob settings $n$, together with a linear fit plot of $F$ versus $I_0$, a corresponding residual plot, and fit parameters/metrics.

