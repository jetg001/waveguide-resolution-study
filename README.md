#Resolution Floors in Waveguide Imaging and the Role of Prior Information

Author:
Jordan Tierney
MATH/PHGN 598B Final Project
Colorado School of Mines

##Overview:
This repository contains MATLAB code, figures, and manuscript sources for a study of inverse scattering in two-dimensional acoustic waveguides.

The project investigates:

- Scaling of imaging-kernel width with propagating modes
- Support recovery using sampling-type imaging functional
- Four-parameter nonlinear least-squares inversion
- The influence of prior information and conditioning on reconstruction

##Repository Structure:

recon_test.m
    Generates Figure 1

reconstruction_study.m
    Generates Figures 2-4 and saves study results

forward/
    Forward-model and waveguide routines

inverse/
    Imaging and nonlinear inversion routines

analysis/
    Resolution and error-analysis routines

utils/
    Supporting numerical utilities

paper/
    Manuscript source, references, and PDF

figures/
    Generated paper figures

results/
    Saved MAT files

##Requirements:

MATLAB R2024b

Required Toolboxes:
- Optimization Toolbox
- Signal Processing Toolbox

##Reproducing Results:

1. Run recon_test.m
   Generates Figure 1

2. Run reconstruction_study.m
   Generates Figures 2-4 and saves the numerical-study results

Outputs:

figures/
    fig1_reconstructions.png
    fig2_error_vs_J.png
    fig3_width_vs_J.png
    fig4_jacobian_spectra.ong

results/
    trackB_nls_results.mat

##Scientific Summary:

The study examines whether increasing modal bandwidth
J = floor(kh/pi)
continues to improve reconstruction accuracy in an acoustic waveguide.

The imaging kernel narrows approximately as h/J, support recovery eventually reaches a plateau. A four-parameter nonlinear least-squares inversion continues to improve because it incorporates prior geometric information and remains reasonably well-conditioned.

##Reproducibility:

All experiments used fixed random seeds.

Global seed:
rng(1)

Trial seeds:
rng(10000*ni + 1000j + trial)

##Acknowledgements:

The waveguide formulation, model radiation condition, Lippmann-Schwinger framwework, FFT-based solver, and associated numerical infrastructure were developed during the 2025 SUMaR REU project on direct and inverse scattering in acoustic waveguides.

The analysis, inversion studies, manuscript preparation, and documentation were completed for the MATH/PHGN 598B final project.
