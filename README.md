# Resource-bounded controllability benchmarking of open quantum systems

This repository contains the numerical results, plotting code and
validation code associated with the manuscript and supplementary material.

## Manuscript data

The manuscript_data folder contains the numerical data used to generate
the figures and tables presented in the manuscript and supplementary
material.

To generate the figures, open Paper2_manuscript_figures.ipynb from
the manuscript_data directory and run all cells in order.

The notebook generates Figures 2–4 and Figures S1–S3 using the
saved numerical results. The plotting layouts differ slightly from
those presented in the manuscript.

## CPTP projection verification

The verification folder contains the code and data used to verify
the implementation of the CPTP projection.

Open Paper2_verification.ipynb from the verification directory and
run all cells in order.

The notebook reconstructs the Choi matrices from the graybox model
outputs and applies Dykstra's projection algorithm. The reconstruction
and projection are independently evaluated using QuTiP and SciPy.

The results are compared for the 57 validation cases presented in
the supplementary material. The changes in the overlap-based scores
before and after the CPTP projection are also evaluated.

The notebook also reproduces the bootstrap confidence intervals and
Monte Carlo standard errors reported in the supplementary material.

## MATLAB validation

The matlab_validation folder contains the MATLAB code, input data
and simulation results used for the independent numerical validation
of the selected control pulses.

The simulations can be run from the matlab_validation directory
using the following commands in MATLAB:

### Closed system (g0)

```matlab
validation_g0_cptp
```

### Classical noise (g1CN)

```matlab
validation_noisy_CPTP_VERIFIED('g1CN', true, 'analytic_unitary_midpoint')
```

### Quantum and classical noise (g2QNCN)

```matlab
validation_noisy_CPTP_VERIFIED('g2QNCN', true, 'expm')
```

The simulation results are already provided in the repository.
To repeat the noisy simulations, remove the previously generated
simulation outputs from a separate copy of the directory.

An alternative implementation using MATLAB's expm directly for both
noisy regimes is provided in validation_noisy_expm.m. The archived
classical-noise results were generated using the analytical matrix
exponential implementation.

## Python packages

The following Python packages are required to run the notebooks:

- NumPy
- SciPy
- pandas
- Matplotlib
- QuTiP
- Jupyter

## Data availability

The repository contains the saved numerical results used in the
manuscript and supplementary material. The full candidate pulse
arrays and graybox model training datasets are not included.