# Factor pattern optimization

[Register](../../references/README.md) · [Source](main.tex) · [References](references.bib)

Evidence links cover selected calculations only. A dash means no entry is recorded.

| ID | PDF | Statement | Uses | External keys | Checks | Human review |
|---|---|---|---|---|---|---|
| [FO-T01](main.tex#L124) | Theorem 1 | Unique optimum on the four-cut grid | — | — | [certificate.py](src/certificate.py), [bounds.py](src/bounds.py), [audit.py](src/audit.py) | pending |
| [FO-T02](main.tex#L348) | Theorem 2 | Attainment, monotonicity and mesh convergence | — | — | [bounds.py](src/bounds.py) | pending |
| [FO-P01](main.tex#L484) | Proposition 3 | Jump at the third cut | FO-T01 | — | [compare.py](src/compare.py) | pending |
| [FO-T03](main.tex#L535) | Theorem 4 | Dual representation of the continuous optimum | FO-T02 | Sion | [dual.py](src/dual.py), [bounds.py](src/bounds.py) | pending |
| [FO-P02](main.tex#L668) | Proposition 5 | Weighted arithmetic decomposition | — | — | [audit.py](src/audit.py) | pending |
| [FO-C01](main.tex#L688) | Corollary 6 | Conditional transfer for the optimizer | FO-T01, FO-P02 | — | — | pending |
| [FO-P03](main.tex#L739) | Proposition 7 | Perturbation bound and stability of the optimizer | FO-T01 | — | [bounds.py](src/bounds.py) | pending |
| [FO-P04](main.tex#L823) | Proposition 8 | Exact cancellation in the parity model | FO-P02 | — | — | pending |

## Dependencies

~~~mermaid
flowchart LR
  FO_T01["FO-T01"]
  FO_T02["FO-T02"]
  FO_P01["FO-P01"]
  FO_T01 --> FO_P01
  FO_T03["FO-T03"]
  FO_T02 --> FO_T03
  FO_P02["FO-P02"]
  FO_C01["FO-C01"]
  FO_T01 --> FO_C01
  FO_P02 --> FO_C01
  FO_P03["FO-P03"]
  FO_T01 --> FO_P03
  FO_P04["FO-P04"]
  FO_P02 --> FO_P04
~~~
