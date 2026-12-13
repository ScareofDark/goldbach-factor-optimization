# Parity barrier

[Register](../../references/README.md) · [Source](main.tex) · [References](references.bib)

Evidence links cover selected calculations only. A dash means no entry is recorded.

| ID | PDF | Statement | Uses | External keys | Checks | Human review |
|---|---|---|---|---|---|---|
| [PB-T01](main.tex#L83) | Theorem 1 | Maximal discrepancy on squarefree products | PB-L01, PB-L02 | — | [verify.py](tests/verify.py) | pending |
| [PB-C01](main.tex#L101) | Corollary 2 | Minorant obstruction | PB-T01 | — | — | pending |
| [PB-L01](main.tex#L136) | Lemma 3 | Translated grid energy | — | — | [verify_product.py](tests/verify_product.py) | pending |
| [PB-L02](main.tex#L168) | Lemma 4 | Möbius cancellation on multiples | — | D | — | pending |
| [PB-T02](main.tex#L309) | Theorem 5 | Unrestricted Liouville comparison | PB-L01, PB-L02, PB-T01 | — | [verify.py](tests/verify.py) | pending |
| [PB-C02](main.tex#L367) | Corollary 6 | Distance from the prime-pair indicator | PB-T02 | — | — | pending |
| [PB-C03](main.tex#L401) | Corollary 7 | Prime-complement discrepancy | PB-T01 | — | — | pending |
| [PB-T03](main.tex#L434) | Theorem 8 | Distribution for either squarefree sign | PB-L02 | BDH | [verify.py](tests/verify.py) | pending |
| [PB-P01](main.tex#L565) | Proposition 9 | Balanced endpoint obstruction | — | — | [verify_product.py](tests/verify_product.py) | pending |
| [PB-T04](main.tex#L584) | Theorem 10 | Sharp criterion for square boxes | PB-T01, PB-T02, PB-L01, PB-L02 | — | [verify_product.py](tests/verify_product.py) | pending |

## Dependencies

~~~mermaid
flowchart LR
  PB_T01["PB-T01"]
  PB_L01 --> PB_T01
  PB_L02 --> PB_T01
  PB_C01["PB-C01"]
  PB_T01 --> PB_C01
  PB_L01["PB-L01"]
  PB_L02["PB-L02"]
  PB_T02["PB-T02"]
  PB_L01 --> PB_T02
  PB_L02 --> PB_T02
  PB_T01 --> PB_T02
  PB_C02["PB-C02"]
  PB_T02 --> PB_C02
  PB_C03["PB-C03"]
  PB_T01 --> PB_C03
  PB_T03["PB-T03"]
  PB_L02 --> PB_T03
  PB_P01["PB-P01"]
  PB_T04["PB-T04"]
  PB_T01 --> PB_T04
  PB_T02 --> PB_T04
  PB_L01 --> PB_T04
  PB_L02 --> PB_T04
~~~
