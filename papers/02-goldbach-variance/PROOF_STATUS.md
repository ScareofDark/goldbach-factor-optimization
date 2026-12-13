# Goldbach variance

[Register](../../references/README.md) · [Source](main.tex) · [References](references.bib)

Evidence links cover selected calculations only. A dash means no entry is recorded.

| ID | PDF | Statement | Uses | External keys | Checks | Human review |
|---|---|---|---|---|---|---|
| [GV-T01](main.tex#L70) | Theorem 1 | Variance over moduli and targets | GV-L01, GV-L02 | — | [verify.py](tests/verify.py) | pending |
| [GV-C01](main.tex#L81) | Corollary 2 | Coverage for interior targets | GV-T01 | — | — | pending |
| [GV-L01](main.tex#L121) | Lemma 3 | Mean squares for sums and differences | — | V | — | pending |
| [GV-L02](main.tex#L191) | Lemma 4 | Local factor averages | — | — | [verify.py](tests/verify.py) | pending |
| [GV-C02](main.tex#L280) | Corollary 5 | Threshold over the full target range | GV-C01 | — | — | pending |
| [GV-T02](main.tex#L313) | Theorem 6 | Critical first and second factorial moments | GV-C02, GV-L01, GV-L02 | — | [moments.py](tests/moments.py) | pending |
| [GV-T03](main.tex#L407) | Theorem 7 | Variance with two coprime coefficients | GV-L01, GV-L02 | — | [verify.py](tests/verify.py) | pending |
| [GV-C03](main.tex#L497) | Corollary 8 | Coverage for scaled prime pairs | GV-T03 | — | — | pending |

## Dependencies

~~~mermaid
flowchart LR
  GV_T01["GV-T01"]
  GV_L01 --> GV_T01
  GV_L02 --> GV_T01
  GV_C01["GV-C01"]
  GV_T01 --> GV_C01
  GV_L01["GV-L01"]
  GV_L02["GV-L02"]
  GV_C02["GV-C02"]
  GV_C01 --> GV_C02
  GV_T02["GV-T02"]
  GV_C02 --> GV_T02
  GV_L01 --> GV_T02
  GV_L02 --> GV_T02
  GV_T03["GV-T03"]
  GV_L01 --> GV_T03
  GV_L02 --> GV_T03
  GV_C03["GV-C03"]
  GV_T03 --> GV_C03
~~~
