# Shifted prime sums and the distribution of Goldbach primes in residue classes

[Register](../../references/README.md) · [Source](main.tex) · [References](references.bib)

Evidence links cover selected calculations only. A dash means no entry is recorded.

| ID | PDF | Statement | Uses | External keys | Checks | Human review |
|---|---|---|---|---|---|---|
| [LD-T01](main.tex#L51) | Theorem 1 | Smooth weights, adaptive classes, level below 5/24 (classical fallback below 1/5) | LD-L02 | A, MPR | [additional.py](checks/additional.py) | pending |
| [LD-C01](main.tex#L73) | Corollary 2 | Polynomial sieve on locally admissible targets, ten factors for 2xy + 1 | LD-T01 | A | [check.py](checks/check.py), [additional.py](checks/additional.py) | pending |
| [LD-L01](main.tex#L98) | Lemma 3 | Multiplicity and spacing of rational approximations | — | A | [check.py](checks/check.py), [additional.py](checks/additional.py) | pending |
| [LD-L02](main.tex#L131) | Lemma 4 | Second moment on translated rational grids | LD-L01 | MPR | [additional.py](checks/additional.py) | pending |
| [LD-T02](main.tex#L331) | Theorem 5 | (Z) Adaptive classes with interval maximum below 1/4 and a nine-factor application | LD-L03, LD-C01 | A, Lean | [check.py](checks/check.py), [additional.py](checks/additional.py) | pending |
| [LD-T03](main.tex#L340) | Theorem 6 | (Z) Fixed pair of reduced classes with relative savings below 1/3 | LD-L03 | Sal, Lean | [check.py](checks/check.py) | pending |
| [LD-L03](main.tex#L368) | Lemma 7 | (Z) Fourier model in a progression for moduli at most X^(1/3) | — | Dav, Lean | — | pending |
| [LD-T04](main.tex#L540) | Theorem 8 | (Z) Maximal mean square for each integer coefficient k | LD-L03 | Lean | [additional.py](checks/additional.py) | pending |

## Dependencies

~~~mermaid
flowchart LR
  LD_T01["LD-T01"]
  LD_L02 --> LD_T01
  LD_C01["LD-C01"]
  LD_T01 --> LD_C01
  LD_L01["LD-L01"]
  LD_L02["LD-L02"]
  LD_L01 --> LD_L02
  LD_T02["LD-T02"]
  LD_L03 --> LD_T02
  LD_C01 --> LD_T02
  LD_T03["LD-T03"]
  LD_L03 --> LD_T03
  LD_L03["LD-L03"]
  LD_T04["LD-T04"]
  LD_L03 --> LD_T04
~~~
