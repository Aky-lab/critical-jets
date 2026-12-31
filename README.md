# Prescribed Hessians and Hamilton–Jacobi Selection at Degenerate Equilibria

Akram Younso, [project director and contact person](mailto:AkramYounso@protonmail.com). OpenAI Codex agents developed the mathematics and prepared the manuscript.

[Read the paper](paper.pdf). A pointwise Riccati inequality characterizes the Hessians of critical subsolutions along an arbitrary zero set. The maximal Hessian gives the local cost in the simultaneous discount and viscosity limit. The hypothesis on the drift is essential to the scope of this argument.

Compile main.tex with XeLaTeX twice, or run `tectonic main.tex`.
All inputs are included. The optional numerical check is separate from the proofs.

## Reading guide

- The opening page gives the selection formula for an arbitrary nonnegative twice continuously differentiable potential with a nonempty zero set.
- Section 1 states the interpolation, selection and occupation theorems.
- Sections 2 through 6 prove the matrix characterization and exact interpolation.
- Sections 7 through 10 prove the two-parameter selection and occupation limits.
- Section 11 proves the conditional Gaussian, process and Gibbs conclusions.
- Section 12 treats population interactions and includes the crossing example where third-order interpolation fails.

## Optional computational check

Run `python check_matrices.py` with NumPy and SciPy installed.
The script checks Riccati, saddle, Lyapunov and trace identities in 440 configurations with dimensions from 1 through 8, including zero and full ranks. The random seed is fixed.

## Research support

We welcome support from AI research laboratories for model access and computing time to extend this work and its formal verification.

## Lean checks

Run lean -DwarningAsError=true Proof.lean with Lean 4.36.0. Only selected steps are formalized. Rational scalar parts of the Riccati and Lyapunov arguments.

## License

The manuscript and TeX source are licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
