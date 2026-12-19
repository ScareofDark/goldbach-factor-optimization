# Shifted prime sums and the distribution of Goldbach primes in residue classes

[Main paper](paper.pdf) · [LaTeX](main.tex) · [Eight registered statements](PROOF_STATUS.md) · [Two-frequency supplement](supplement.pdf) · [Supplement source](supplement.tex)

**Working paper 05, 19 December 2026.** ScareofDark, Shenlin, uouoi, Kun, CZillion and Folium Perillae. These AI-assisted arguments await independent mathematical review. We make no claim of priority.

For an even target $N$, consider the primes $p$ such that $N-p$ is prime. How evenly do these primes occupy the residue classes that local divisibility permits? The proposed estimates allow exceptional targets. A level of distribution measures how far a sum over moduli extends.

| Part | Choice of weight and class | Proposed range | Assumptions and limits |
|---|---|---|---|
| Theorem 1 and Corollary 2 | Fixed smooth product weight, maximizing over admissible classes at each modulus and target | $\theta<5/24$, classical alternative $\theta<1/5$ | Akeno v2 major arcs and sieve, plus Maynard–Pandey–Radziwiłł v1 for the stronger exponent. The stronger range gives ten factors. |
| Theorem 5 | Interval cutoff, adaptive class | $\theta<1/4$ | Assumes (Z). The polynomial argument gives nine factors. |
| Theorem 6 | One modulus and a fixed pair of classes | Relative saving below $1/3$ | Assumes (Z). The exceptional set may depend on the pair and modulus. |
| Theorem 8 | One coefficient $k$ in $N=p+kq$, maximal cutoff | $1\le k\le X$ | Assumes (Z). The estimate is a mean square for each coefficient. |
| Supplement | Two frequencies, fixed smooth product weight, adaptive class | $\theta<1/3$ | Separate proposed derivation without (Z). The proposed application gives seven factors. |

The factor counts refer to $\Omega(2p_1p_2+1)$ with multiplicities, for at least one representation of almost every multiple of six. Section 5 states (Z) explicitly as the zero-free half-plane for Dirichlet $L$-functions, excluding the principal pole. We did not rebuild the cited external formalization. None of the distribution exponents is an exponent for the number of Goldbach exceptions.

### Review priorities

1. Check Lemma 3 with repeated fractions, negative numerators and non-coprime shifts. For Lemma 4 retain the distance to the best approximant on each dyadic block.
2. Compare Section 3 with Akeno v2, Lemmas 3.11–3.13, especially the admissible weights and the order of removing prime powers. Section 4 rederives the sieve parameter range.
3. Inspect Lemma 7 for nonprimitive characters, modulus bounds and interval endpoints. The zero assumption enters here.
4. In the supplement, check the conductor restriction and the hybrid estimate in equations (9)–(18). Its proposed theorem, corollary and lemma use separate numbering and are outside the eight statements of the main text. The supplement is part of paper 05.

### Reproduction

Run from the repository root.

    uv run --frozen python -B scripts/run.py check --paper 05-level-of-distribution
    uv run --frozen python -B scripts/registry.py --impact LD-L01
    uv run --frozen python -B scripts/registry.py --impact LD-L03

The build compiles both documents. [Finite examples](checks/check.py) include a floating-point diagnostic. [Additional tests](checks/additional.py) use rational bounds. [Two-frequency checks](checks/arc_check.py) and [negative controls](checks/review_checks.py) exercise finite projections, character sums and sieve parameters. [Shifted.lean](Shifted.lean) checks four finite statements used in Lemma 3 with Lean 4.33.1 and Std. See the [research reproduction guide](../../research/README.md) for the optional Lean check. Neither these tests nor the repository's integrity checks establish an analytic estimate.
