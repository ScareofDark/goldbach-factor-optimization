# Research notebook and reproduction guide

[19 December verification log](2026-12-19.md) · [Paper 05](../papers/05-level-of-distribution/README.md) · [Three-moment tests](moments-2026-12-19/README.md)

**19 December 2026.** The binary Goldbach conjecture remains open in this project. These notes distinguish calculations, Lean statements and proposed analytic estimates. The five main papers have a [separate claim register](../references/README.md). These notebooks and the supplement to paper 05 are outside its 45 entries.

| Date | Question | Evidence and limitations |
|---|---|---|
| 19 Dec | Can a test using three moments succeed over a long finite range and ultimately fail? | [Scan through 134,217,728](moments-2026-12-19/README.md) with two integer algorithms. [Proposed limiting argument](moments-2026-12-19/threshold.md) and [rational constants](moments-2026-12-19/constants.json). |
| 17 Dec | How much can three moments hide? | [Exact interval and the 1872 example](paired-2026-12-17/README.md). Worst uncertainty is 1/8 of the pair mass in this three-state model. |
| 17 Dec | Can tests see a deleted pair? | [Alternating frequencies](alternating-2026-12-17/alternating.md), [reduced frequencies](alternating-2026-12-17/primitive.md), [three-factor substitutes](alternating-2026-12-17/triples.md) and [deletion cost](alternating-2026-12-17/price.md). |
| 17 Dec | What remains for one target? | [Two-coordinate lift](phase-2026-12-17/lift.md), [screened rows](phase-2026-12-17/sieved.md), [short relations](phase-2026-12-17/slopes.md), [projection](phase-2026-12-17/projection.md) and [rank obstruction](phase-2026-12-17/rank.md). A lower bound of −0.94 on the indicated normalized row correlation is unproved. |
| 16–17 Dec | What is the worst finite reflected score? | [Shared signs](shared-2026-12-16/README.md) and [arithmetic and binary certificates](phase-2026-12-17/certificates.md). The two finite models have different weights. |
| 14 Dec | Which analytic inputs need scrutiny? | [Earlier progress](2026-12-14.md) and [the new public paper](../papers/05-level-of-distribution/README.md). |
| 13 Dec | What was available at the first release? | [Initial working papers](2026-12-13.md). |

### 中文摘要

12 月 19 日公开[第五篇正文](../papers/05-level-of-distribution/paper.pdf)和[双频补充材料](../papers/05-level-of-distribution/supplement.pdf)。正文中不使用零点假设的路线提出固定光滑权下 $\theta<5/24$，后半部分单列假设 (Z)。双频补充材料提出固定光滑权下 $\theta<1/3$。三种量词和假设见[第五篇导读](../papers/05-level-of-distribution/README.md)，均待独立审查。

这几天的逐偶数研究得到一个警示。把素数和有三个不同奇素因子的数放在一起，按小素因子数标为 0、1、2。虽然在扫描范围内 $A-D/4$ 一直为正，但若[候选渐近推导](moments-2026-12-19/threshold.md)成立，去掉最小素因子限制后，该判据会对几乎所有足够大的偶数失效。这里 $A$ 是素数对权重，$D$ 是两端都标为 1 的配对权重。失效只说明这个判据给不出正下界，不能当作哥德巴赫反例。

[分组检验](moments-2026-12-19/cells.md)和[带上限的替代权](moments-2026-12-19/capacity.md)进一步检查同一目标上的多个观测。若候选分组估计成立，三次统计对指定模型存在两个不同的限制。只要求非负表时，分界在 $k=99$ 与 $100$ 之间。若要求每个整数上的权重不超过 $\log n$，且原始模型的素数权取满、三因子权用统一比例，分界移到 $1801$ 与 $1802$ 之间。两者都指最小素因子条件 $p^k>pqr$ 的参数。新的替代权可依赖目标和分组，未得到对全部目标统一的构造。

### Python checks

From the repository root with Python 3.12–3.14, run `python -B research/verify.py`. It recomputes the small regressions, both extreme-point intervals, the 843632 branch certificate, the paired-table tests and the mass enclosures. It checks the structure and arithmetic of the recorded 19 December summary. Use the C++ commands below to rerun the scans.

### Optional Lean checks

Use Lean 4.33.1. The Mathlib checkout used here has revision `0df444a360eaa60ab8c11dca51a86af692955474`. With that checkout and its built packages available, run

    python -B research/verify.py --lean --mathlib /path/to/mathlib4

The option `--lean-bin` accepts the path to the Lean executable. With a configured LEAN_PATH one can omit `--mathlib`. The script compiles each file and inspects the printed axioms. It covers 4 statements from [paper 05](../papers/05-level-of-distribution/Shifted.lean), 8 from [16 December](shared-2026-12-16/Shared.lean), 33 from the [phase](phase-2026-12-17/Phase.lean), [lift](phase-2026-12-17/Lift.lean) and [projection](phase-2026-12-17/Projection.lean) calculations, 11 [alternating](alternating-2026-12-17/Alternating.lean), 8 [paired](paired-2026-12-17/Paired.lean) 5 [threshold](moments-2026-12-19/Threshold.lean) and 5 [capacity](moments-2026-12-19/Capacity.lean) statements. These 74 finite declarations do not formalize the analytic conclusions or execution of the native code.

### Larger computations on GNU/Linux or WSL

Use bash, g++ with C++20 and OpenMP, GMP and MPFR development files, and Python 3. The new threshold test has a [small and full replay](moments-2026-12-19/README.md). For the earlier reflection calculations run

    cd research/phase-2026-12-17
    bash precision.sh
    bash convolution.sh
    bash replay.sh smoke

The [arithmetic convolution](phase-2026-12-17/convolution.sh) compares two implementations with the stored results through $2^{25}$. The most negative arithmetic score occurs at 1233482, approximately −0.8447736051. The binary shared-sign scan runs through $2^{22}$ and has minimum approximately −0.9148838200 at 843632. The [two point enclosures](phase-2026-12-17/sharp.json) have width $10^{-30}$. These are scores of composite-weight models.

The full shared-sign run is expensive. Allow many hours and at least 15 GiB of free temporary disk space. The original 4.67 GB compressed intermediates are omitted. Rebuild them from the source in the same directory. The first command prints a fresh directory as its first output line. Use that path in place of `/path/to/run` in the next two commands.

    THREADS=8 bash replay.sh full
    bash refine.sh /path/to/run /path/to/run 8 main next wide top
    python3 -B compare_archive.py /path/to/run

The [archive manifest](phase-2026-12-17/archive.json) contains hashes of the uncompressed streams. The generated certificates can vary with the numerical search environment. A mismatch warrants investigation even when the independent integer checker accepts the regenerated certificates. The target missed by the tightening step is handled separately by [branch and bound](shared-2026-12-16/worst.py).

OpenAI Codex assisted with proofs, computation and writing. Earlier exploratory work also used GLM. The two implementations are algorithmic cross-checks within this project. Independent human review remains pending.
