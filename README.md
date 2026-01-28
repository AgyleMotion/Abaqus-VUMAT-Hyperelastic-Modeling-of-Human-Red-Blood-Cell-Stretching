# Hyperelastic Modeling of Human Red Blood Cell Stretching Using Abaqus VUMAT

This repository contains an Abaqus/Explicit **VUMAT subroutine** implementing the Skalak hyperelastic constitutive model for large-deformation mechanics of human red blood cells (RBCs).

The implementation is intended for membrane or shell-based RBC models and captures nonlinear elastic behavior under stretching.



## Overview
- Solver: Abaqus/Explicit
- Subroutine: VUMAT
- Constitutive model: Skalak hyperelastic membrane model
- Application: Large-deformation stretching of human red blood cells


## Usage
1. Place the VUMAT source file in your Abaqus working directory.
2. Compile and run with:
   ```bash
   abaqus job=your_job_name user=vumat_skalak.for
