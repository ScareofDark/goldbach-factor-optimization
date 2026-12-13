# Studies on the binary Goldbach problem

**Authors**  ScareofDark, Shenlin, uouoi, Kun, CZillion, Folium Perillae

These four working papers received substantial assistance from OpenAI Codex. They have not undergone independent peer review. None proves the binary Goldbach conjecture.

| Paper | Files |
| --- | --- |
| Individual coefficients in the binary prime equation N=p+kq | [PDF](individual-coefficients/paper.pdf) · [LaTeX](individual-coefficients/main.tex) |
| A variance formula for binary Goldbach representations in residue classes and with variable coefficients | [PDF](goldbach-variance/paper.pdf) · [LaTeX](goldbach-variance/main.tex) |
| A mean-square parity barrier for target-dependent divisor weights on Goldbach pairs | [PDF](parity-barrier/paper.pdf) · [LaTeX](parity-barrier/main.tex) |
| Refining linear programs for factor patterns in the binary Goldbach problem | [PDF](paper.pdf) · [LaTeX](main.tex) |

To build any paper, run `pdflatex -no-shell-escape main.tex` twice in its directory. The factor-pattern paper and its verification scripts remain in the repository root.

## Factor-pattern bounds

For the continuous optimization problem in the fourth paper, **0.1278686 < C∞ < 0.196025**. These bounds apply to a factor-pattern model. They do not establish a positive lower bound for Goldbach representations.

## Reproducing the calculations

Run from the repository root with Python 3.10 or later. The first three checks use only the standard library. Install NumPy for the other two. The tested versions were Python 3.13.14 and NumPy 2.5.2.

    python -B certificate.py
    python -B bounds.py
    python -B dual.py
    python -B compare.py
    python -B audit.py

certificate.py constructs the 13 words, 91 rows and 23 columns and checks the proposed basis with fractions. Display numbers use rounded input masses. bounds.py checks the scalar tails, one-cut interval, upper bound calculation and stability margins. Both bounds.py and compare.py run the base certificate on import.

compare.py uses 0 in a grid list to encode the single cut 1/3. Other integers are thousandths. It prints word counts and approximate displays of certified lower and upper endpoints. A floating simplex generates candidates. Rational checks certify an error below 1e-7 from each target in the paper. The integration checks are specific to these grids and may reject other grids. The numerical marginal and quadrature checks are diagnostics.

audit.py imports none of the other scripts. It integrates all ordered cells using a radial parametrization of triangles and solves the stated basis numerically. It also tests the centered identity on a basis of symmetric forms with integer entries. The numerical comparison is not an interval proof.

dual.py reads dual.txt, whose columns are three sorted interval indices and an integer coefficient scaled by 10^7. Missing entries are zero. It verifies the continuous upper bound without a solver. The certified mass is 179329411/400000000. The optional NumPy script search.py regenerates candidate coefficients in the current directory. Run it in a separate directory to preserve the supplied witness. Floating pivot choices may differ across installations. To check a new candidate, copy dual.py beside it and run that copy.

Expected results include an inverse norm of 13/2, a four-cut value near 0.127380149888345 and a seven-cut value near 0.12786878. A failed check raises an exception. The scripts do not establish analytic convergence, number-theoretic error estimates or novelty.
