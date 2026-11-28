# least-quadratic-nonresidue-grh
Computational study of the least quadratic non-residue for all primes up to 10^10, compared with GRH-conditional bounds.
# How Conservative Is the GRH Bound on the Least Quadratic Non-Residue?

A computational investigation of the least quadratic non-residue n(p) for all
odd primes p up to 10^10, compared with bounds that hold assuming the
Generalized Riemann Hypothesis (GRH).

Report DOI: https://doi.org/10.5281/zenodo.24613901

## Summary
- n(p) was computed exactly for all 455,052,510 odd primes up to 10^10.
- The largest value found is n(p) = 101, at p = 7,979,490,791.
- The best known explicit GRH bound, (ln p)^2, exceeds the record values by a
  factor of roughly 3.5 to 5 over the range tested.
- Small values of n(p) match the density 2^(-k) from quadratic reciprocity;
  large values are rarer than predicted, with a deficit that shrinks as p grows.

This is a numerical investigation. It does not prove a new theorem and draws
no conclusions beyond p <= 10^10. It has not been peer reviewed.

## Running the code
Requires Python 3 and NumPy.

    python3 nonresidue_search.py 1e9     # about 15 seconds
    python3 nonresidue_search.py 1e10    # about 3 minutes on one core

The program prints the histogram of n(p) and the list of record-setting primes.

## Files
- `main.tex`, `figs/`: LaTeX source and figures for the report
- `nonresidue_search.py`: the program used for all computations
- the compiled PDF report

## Acknowledgment
Code, figures, and drafting were produced with the assistance of Claude
(Anthropic's AI model), under the author's direction.

## License
Code: MIT. Report: CC BY 4.0.
