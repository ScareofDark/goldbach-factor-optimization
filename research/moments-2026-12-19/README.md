# A finite test that can fail at larger scales

[Analytic argument and thresholds](threshold.md) · [Rational enclosures](constants.json) · [Scan results](scan.txt) · [Five Lean statements](Threshold.lean)

[Ordered cells](cells.md) extends the proposed comparison to a single long interval in an admissible progression of polylogarithmic modulus. It also explains why a family of overlapping intervals can supply more information. [Finite tests](cells.py) cover 48,620 ordered tables, 28,842 complete residue sums and a nested-cell counterexample. See the [counts](cells.json).

[Weights on integer positions](capacity.md) adds the constraint that each endpoint weight is bounded by its logarithm. The exact criterion is finite. The proposed 1801/1802 boundary for a common triple multiplier depends on the uniform cell estimates. [Five more Lean checks](Capacity.lean) cover moment preservation, the fourth-moment discrepancy, competing inequalities, the half-weight choice and scaling by a given square root.

The [30030 example](capacity.md) exhibits 41 selected pairs on actual integer positions. The [endpoint list](witness.json) and [rational test](witness.py) show how the third-order data can survive deletion of the only selected prime pair.

Use the notation of the [three-moment table](../paired-2026-12-17/README.md). Let $A$ be the ordered log-weighted mass of odd prime pairs. Let $D$ count pairs of odd squarefree triples $pqr$ with $p<q<r$ and $q^3>pqr$ on both sides, using the same weights. No lower cutoff on $p$ is imposed in this scan. Adding one only decreases $D$.

For **every even $6\le N\le 2^{27}$**, the computation gives $D<0.776 A$ and hence $A-D/4>0.806 A>0$. This is a check on a particular cubic test. The algorithm explicitly uses the prime indicator. It would be circular to infer a new asymptotic Goldbach estimate from that input.

| Checked quantity | Value |
|---|---:|
| Even targets | 67,108,862 |
| Largest certified upper ratio, rounded up | 0.775313 |
| Target of that largest upper ratio | 131,085,824 |
| Numerator upper integer at that target | 9,032,454,508,659,720 |
| Denominator lower integer at that target | 11,650,080,673,779,820 |

The extremum refers to the conservative rounded ratio. We do not assert uniqueness for the underlying exact logarithmic ratio.

### How to reproduce the computation

On GNU/Linux or WSL with a 64-bit GMP build, MPFR development headers and g++ supporting C++20, run from the repository root.

    python -B research/moments-2026-12-19/constants.py
    bash research/moments-2026-12-19/replay.sh 16
    bash research/moments-2026-12-19/replay.sh 27

The second command tests a small prefix. The third compares the full scan to the checked-in text and compares both coefficient arrays against a second algorithm. Allow several GiB of RAM and over 1 GiB of temporary disk. Both implementations were developed in this project.

* [Modular convolution](scan.cpp) uses MPFR in both directions to check $\lfloor8192\log p\rfloor$. Prime weights round down. For triples, add three to the sum of the three floors. Squaring these two arrays separately gives lower and upper integers on the same scale $8192^2$. An odd argument $2i+1$ occupies index $i$, so $N$ uses index $N/2-1$. The square has degree at most $2^{27}-2$. Each coefficient is bounded by $2^{26}(20\cdot8192)^2$, smaller than the product of the two transform primes. The program checks primality, root order and coefficient bounds and compares ratios by integer cross multiplication.
* [Packed integer squaring](replay.cpp) independently enumerates increasing prime triples, uses a positive log series at scale $2^{60}$ and squares base-$2^{64}$ integers with GMP. Each coefficient fits in one limb. For the series variable $0\le z\le1/3$, the remainder after $z^{39}$ is at most $2z^{41}/(41(1-z^2))<2^{-60}$. The code checks that both endpoints give the same floor. It compares all 67,108,864 coefficients in each array, including the two indices below the target range.

The [candidate asymptotic argument](threshold.md) predicts the opposite sign for almost all sufficiently large targets in the uncut model. The value around $99.46$ is a boundary in the **cutoff parameter** $k$ in $p^k>pqr$. It predicts no particular first failing target $N$. The analytic estimates have not been independently reviewed or formalized.
