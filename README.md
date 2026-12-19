# Goldbach Research

Five AI-assisted working papers in analytic number theory and optimization. **The binary Goldbach conjecture remains open in this project.** All manuscripts await independent mathematical review.

[Claim register](references/README.md) · [Research log and reproduction](research/README.md) · [Roadmap](ROADMAP.md) · [Change history](CHANGELOG.md) · [Review protocol](reviews/README.md)

## Research tracks

| Working paper | Question | Evidence |
|---|---|---|
| [Factor pattern optimization](papers/01-factor-optimization/README.md) · [PDF](papers/01-factor-optimization/paper.pdf) | How does refinement change the factor-pattern LP? | [Rational certificates and numerical checks](papers/01-factor-optimization/PROOF_STATUS.md) |
| [Goldbach variance](papers/02-goldbach-variance/README.md) · [PDF](papers/02-goldbach-variance/paper.pdf) | When are most admissible residue cells represented? | [Moment and local-factor tests](papers/02-goldbach-variance/PROOF_STATUS.md) |
| [Individual coefficients](papers/03-individual-coefficients/README.md) · [PDF](papers/03-individual-coefficients/paper.pdf) | What controls the mean-square error for $N=p+kq$? | [Finite inversion and divisor tests](papers/03-individual-coefficients/PROOF_STATUS.md) |
| [Parity barrier](papers/04-parity-barrier/README.md) · [PDF](papers/04-parity-barrier/paper.pdf) | Which divisor tests fail to separate prime pairs? | [Grid and endpoint tests](papers/04-parity-barrier/PROOF_STATUS.md) |
| [Distribution of Goldbach primes](papers/05-level-of-distribution/README.md) · [PDF](papers/05-level-of-distribution/paper.pdf) · [Supplement](papers/05-level-of-distribution/supplement.pdf) | How far can the modulus range extend for almost all targets? | [Eight statements and assumptions](papers/05-level-of-distribution/PROOF_STATUS.md) |

The factor-pattern draft gives $0.1278686<C_\infty<0.196025$ for a continuous model. These constants give no positive lower bound for the actual count of prime pairs.

## 19 December 2026 · 第五篇与逐偶数研究

[第五篇工作稿](papers/05-level-of-distribution/README.md)和[近几天的研究记录](research/README.md)现已公开。五篇正文共登记 45 条待审结论。第五篇讨论的是几乎所有目标，正文后半部分明确列出零点假设 (Z)。双频推导作为第五篇的补充材料单列。我们仍未证明二元哥德巴赫猜想。

The [three-moment test](research/moments-2026-12-19/README.md) is positive for every even target from 6 through 134,217,728 in a specific weighted model. The [proposed asymptotic argument](research/moments-2026-12-19/threshold.md) predicts eventual failure of that test for almost all targets without a lower cutoff on the smallest prime factor. The [1872 example](research/paired-2026-12-17/README.md) shows exactly what the three moments can miss.

The [research guide](research/README.md) documents the separate native-code replays and 74 Lean declarations. Formal checks cover selected finite steps. The analytic estimates and any priority claims still need independent review.

### 14 December 2026 · 研究进展

今天的内部审查修正了一处估计的适用条件，并记录了 27 条通过 Lean 检查的有限命题。它们只覆盖局部推导。我们仍无法排除个别偶数没有素数表示的可能。

At that date the four public papers and their 37 statements were unchanged. The [14 December log](research/2026-12-14.md) describes the checks available then.

[12 月 14 日 · 审查与验证范围](research/2026-12-14.md) · [12 月 13 日 · 四篇工作稿](research/2026-12-13.md)

## Reproduce the work

Use Python 3.12–3.14, uv and pdfLaTeX. The project pins its Python dependencies in [uv.lock](uv.lock). The TeX distribution can affect PDF bytes. Run from the repository root.

    make setup
    make check

On Windows or without Make, run the equivalent commands directly.

    uv sync --locked
    uv run --frozen python scripts/run.py check

For a single paper use `make verify PAPER=01-factor-optimization` or `uv run --frozen python scripts/run.py check --paper 04-parity-barrier`. The integrity check always covers the repository.

| Command | What it establishes |
|---|---|
| `make build` | Three pdfLaTeX passes per paper and for the supplement. Output stays under build/build/ and the published PDFs remain untouched. |
| `make verify` | Exact rational certificate checks followed by separate finite examples. See the [calculation guide](papers/01-factor-optimization/CALCULATIONS.md). |
| `make audit` | Numerical quadrature and comparisons for the factor model. |
| `make integrity` | Registered statements, references, evidence paths, local links and dependency consistency. |
| `make report` or `make check` | Run all checks afresh and write build/report.md with per-task logs. |

Four [GitHub Actions jobs](.github/workflows/reproduce.yml) upload evidence. A successful job establishes only its stated scope. No formal verification or human acceptance follows from CI. For example, `make impact ID=IC-T01` lists the registered claims to revisit if the transfer theorem changes.

## Citation and licenses

**Authors** · ScareofDark, Shenlin, uouoi, Kun, CZillion, Folium Perillae

For a paper, cite its title, the six authors and a permanent link to its revision. [CITATION.cff](CITATION.cff) describes the reproduction software. The [previous revision](https://github.com/ScareofDark/goldbach-factor-optimization/tree/d4fdb08f2924528cc0c76e0ef1141e6bb4d9c5ad) preserves the earlier file layout.

Software uses [MIT](LICENSES/MIT.txt). Public papers use [CC BY 4.0](LICENSES/CC-BY-4.0.txt). See [license scope](LICENSE) and [contribution guidelines](CONTRIBUTING.md). OpenAI Codex assisted substantially with arguments, code, checks and drafting.
