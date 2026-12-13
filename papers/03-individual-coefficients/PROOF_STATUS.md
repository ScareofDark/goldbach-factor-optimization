# Individual coefficients

[Register](../../references/README.md) · [Source](main.tex) · [References](references.bib)

Evidence links cover selected calculations only. A dash means no entry is recorded.

| ID | PDF | Statement | Uses | External keys | Checks | Human review |
|---|---|---|---|---|---|---|
| [IC-T01](main.tex#L74) | Theorem 1 | Transfer in both directions | IC-C02, IC-L02 | V | [check_transfer.py](tests/check_transfer.py) | pending |
| [IC-T02](main.tex#L99) | Theorem 2 | Exceptional prime and rough coefficients | IC-T01 | V | [check_transfer.py](tests/check_transfer.py) | pending |
| [IC-C01](main.tex#L116) | Corollary 3 | Relative estimate for admissible targets | IC-T02 | — | — | pending |
| [IC-L01](main.tex#L170) | Lemma 4 | Uniform Fourier approximation for the second prime | — | V | — | pending |
| [IC-C02](main.tex#L204) | Corollary 5 | Empirical model at one coefficient | IC-L01 | — | — | pending |
| [IC-L02](main.tex#L327) | Lemma 6 | Averaging the singular series in a class | — | — | [check_transfer.py](tests/check_transfer.py) | pending |
| [IC-P01](main.tex#L409) | Proposition 7 | Counterexample for nonsquarefree multipliers | IC-T01 | V | [check_transfer.py](tests/check_transfer.py) | pending |
| [IC-C03](main.tex#L516) | Corollary 8 | Block mean square for coefficients | IC-T01 | — | — | pending |
| [IC-T03](main.tex#L578) | Theorem 9 | Aggregate maximal estimate by parity transfer | IC-L03 | — | [check_parity.py](tests/check_parity.py) | pending |
| [IC-L03](main.tex#L647) | Lemma 10 | Distribution estimate for the complement | — | Dav, BDH | [check_parity.py](tests/check_parity.py) | pending |
| [IC-T04](main.tex#L831) | Theorem 11 | Signed composite replacement | IC-L03 | Dav | [check_parity.py](tests/check_parity.py) | pending |

## Dependencies

~~~mermaid
flowchart LR
  IC_T01["IC-T01"]
  IC_C02 --> IC_T01
  IC_L02 --> IC_T01
  IC_T02["IC-T02"]
  IC_T01 --> IC_T02
  IC_C01["IC-C01"]
  IC_T02 --> IC_C01
  IC_L01["IC-L01"]
  IC_C02["IC-C02"]
  IC_L01 --> IC_C02
  IC_L02["IC-L02"]
  IC_P01["IC-P01"]
  IC_T01 --> IC_P01
  IC_C03["IC-C03"]
  IC_T01 --> IC_C03
  IC_T03["IC-T03"]
  IC_L03 --> IC_T03
  IC_L03["IC-L03"]
  IC_T04["IC-T04"]
  IC_L03 --> IC_T04
~~~
