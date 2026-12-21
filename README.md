# Molecular Fluorescence: Beer-Lambert law, Spatial Attenuation, and Excitation Dependence
This repository contains the experimental data, analysis code, and LaTeX manuscript for a molecular fluorescence experiment conducted at Tel Aviv University. The experiment studies the fluorescence of fluorescein, rhodamine 6G, and rhodamine B as a function of concentration, position along the excitation beam, and excitation intensity. The analysis includes spectral integration, linear and nonlinear fitting, uncertainty propagation, and spatial image processing. The code produces fluorescence spectra, fitted curves, residual plots, fit parameters, and statistical measures used in the analysis.
`main.tex` | Typesets the manuscript in REVTeX 4.2 format.|Figures and bibliography.| compiled manuscript (main.pdf) after compilation in Overleaf.
`README.md` | Describes the repository and its files.| ---- | This project guide. 
ֿ`Liel_Idan.zipֿ`| Experimental spectral data for Parts A and C|—|Raw spectral measurements.
`FluorescenceLab (2).ipynb`|Main analysis notebook for Parts A and C|`Liel_Idan.zip`|Spectra, fitted curves, residuals, and statistical metrics.
|`FluorescenceLab.ipynb`|Earlier version of the analysis notebook|Spectral data.|Preliminary analysis results|
`fluorescencelab (1).py`|Python export of the fluorescence analysis|Spectral data|Analysis results and plots.
`START_HERE.txt`| Notes on spatial data organization and photograph assignments|—|Data organization guide.
`review.py`|Preliminary spatial-profile analysis and model comparison|Beam photographs|Example profiles and fit results.

## Notebook Structure (`FluorescenceLab (2).ipynb`)

The notebook implements the data-processing, fitting, and plotting pipeline for **Part A** (concentration dependence) and **Part C** (excitation-intensity dependence), reading input data from `Liel_Idan.zip`.

### Part A — Concentration Dependence
- **Cell 1 — Spectra, Smoothing, and Integrated Fluorescence ($F$):** Plots emission spectra across all concentrations for each of the three solutes (raw data and smoothed curves using `medfilt` and `savgol_filter`), and generates three scatter plots of integrated fluorescence intensity $F$ (computed via trapezoidal integration of the spectra) versus concentration $c$.
- **Cell 2 — Full-Range Nonlinear Fits ($S_1$ and $S_2$):** Fits $F(c)$ across the full concentration range using the $S_1$ and $S_2$ models, outputting three fit plots, three corresponding residual plots, fitted parameters, and goodness-of-fit metrics.
- **Cell 3 — Emission Peak Wavelength ($\lambda_{\max}$):** Identifies the emission peak wavelength for each spectrum using `find_peaks` and generates three scatter plots of $\lambda_{\max}$ versus concentration $c$ with linear interpolation.
- **Cell 4 — Low-Concentration Linear Fits:** Performs linear fits of $F$ versus $c$ over the five lowest concentrations for each solute, outputting a fit plot, three corresponding residual plots, and fit parameters/metrics.


### Part C — Excitation-Intensity Dependence
- **Cell 5 — LED Spectra and Integrated Excitation Intensity ($I_0$):** Plots measured LED excitation spectra across knob settings $n$ (raw data and smoothed curves) and a scatter plot of total integrated intensity $I_0$ versus $n$ (analogous to Cell 1).
- **Cell 6 — Fluorescence Spectra and Linear Fit ($F$ vs. $I_0$):** Plots fluorescence emission spectra across knob settings $n$, together with a linear fit plot of $F$ versus $I_0$, a corresponding residual plot, and fit parameters/metrics.
## Spatial Fluorescence Attenuation

The spatial analysis uses 33 beam photographs to investigate fluorescence attenuation along the excitation beam.

The photographs and corresponding fit plots are organized into four directories:

- **01_green/** — Green excitation.
- **02_blue/** — Blue excitation.
- **03_white/** — White excitation.
- **04_candidate_blue_repeats_unverified/** — Photographs with unverified excitation or concentration assignments.
Each directory contains the original photographs, individual fit plots, and a combined PDF report.
The analysis extracts background-corrected green-channel intensity profiles, excludes saturated regions, and compares exponential and entrance-corrected exponential models using residuals, R², and AICc.

The analysis extracts background-corrected green-channel intensity profiles, applies an approximate inverse sRGB correction, and excludes intervals with excessive pixel saturation. We compare three spatial models: a simple exponential decay, a logistic entrance-corrected exponential, and an exponentially modified Gaussian (EMG). We compare models using residuals, $R^2$, and the corrected Akaike information criterion (AICc).
Reproducing the Analysis

## Requirements

Python 3

NumPy

Pandas

SciPy

Matplotlib

Pillow

Jupyter Notebook or Google Colab

Install the required packages: 
pip install numpy pandas scipy matplotlib pillow jupyter

### Parts A and C

Open FluorescenceLab (2).ipynb, place Liel_Idan.zip in the expected input directory, adjust the file paths if necessary, and execute the notebook cells in order.

### Part B

The extracted spatial profiles and initial fitting results are provided in the analysis/ directory.

To reproduce the extended three-model analysis and generate the corresponding manuscript figures, run the following commands from the repository root:

python analysis/partb_analysis.py
python analysis/partb_figures.py

To repeat the initial image-processing stage, provide analysis/run.py with a ZIP archive containing the original beam photographs:

python analysis/run.py beam_photos.zip --workers 4
## Experimental and Analysis Limitations
The generated CSV files and figures can then be used to reproduce the extended spatial analysis.
The spectral measurements are normalized by exposure time, assuming a linear detector response. The uncertainty estimates are approximate and rely on spectral background fluctuations rather than repeated measurements. The spatial attenuation coefficients are reported in inverse pixels because the spatial scale and camera response were not independently calibrated. Photographs with unverified experimental assignments are retained separately and are not treated as confirmed concentration measurements.
