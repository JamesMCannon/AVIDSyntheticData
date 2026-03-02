# Imaging-EPP-with-VLF

[![DOI](https://zenodo.org/badge/490022241.svg)](https://zenodo.org/badge/latestdoi/490022241)

Mirrorred code originally used for the paper "A Method for Imaging Energetic Particle Precipitation with Subionospheric VLF Signals".

This repository contains source code and scripts in the [Julia](https://julialang.org/) programming language. Several registered, unregistered-but-public, and private repositories are dependencies for running the scripts and installing this package. Ideally the entire code base would be under MIT license, but I have not obtained permission to make GPILowerIonosphere.jl public. Contact Forrest.Gasdia@colorado.edu for additional information.

This package primarily creates synthetic data mimicking that collected by the Array for VLF Imaging of the D-region (AVID). From Forrest's package, the LETKF and plotting scripts have been removed to simplify this as just a ``truth'' data generation package. While the LETKF (as SubionosphericInversionAlgorithms) has been removed as a dependency, EPPIonization.jl and thus the private Julia implementation of GPI are required dependencies.
