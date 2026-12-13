# Goldbach Research

Four AI-assisted working papers in analytic number theory and optimization. **The binary Goldbach conjecture remains open in this project.** All manuscripts await independent mathematical review.

[Claim register](references/README.md) · [Research log · 2026-12-13](research/2026-12-13.md) · [Roadmap](ROADMAP.md) · [Change history](CHANGELOG.md) · [Review protocol](reviews/README.md)

## Research tracks

| Working paper | Question | Evidence |
|---|---|---|
| [Factor pattern optimization](papers/01-factor-optimization/README.md) · [PDF](papers/01-factor-optimization/paper.pdf) | How does refinement change the factor-pattern LP? | [Rational certificates and numerical checks](papers/01-factor-optimization/PROOF_STATUS.md) |
| [Goldbach variance](papers/02-goldbach-variance/README.md) · [PDF](papers/02-goldbach-variance/paper.pdf) | When are most admissible residue cells represented? | [Moment and local-factor tests](papers/02-goldbach-variance/PROOF_STATUS.md) |
| [Individual coefficients](papers/03-individual-coefficients/README.md) · [PDF](papers/03-individual-coefficients/paper.pdf) | What controls the mean-square error for $N=p+kq$? | [Finite inversion and divisor tests](papers/03-individual-coefficients/PROOF_STATUS.md) |
| [Parity barrier](papers/04-parity-barrier/README.md) · [PDF](papers/04-parity-barrier/paper.pdf) | Which divisor tests fail to separate prime pairs? | [Grid and endpoint tests](papers/04-parity-barrier/PROOF_STATUS.md) |

The factor-pattern draft gives $0.1278686<C_\infty<0.196025$ for a continuous model. These constants give no positive lower bound for the actual count of prime pairs.

### 12.13 · 研究进展

四篇工作稿共 46 页。另有一份未公开草稿，尝试把 [Akeno 的分布估计](https://arxiv.org/abs/2606.29559v2) 从 $\theta<1/6$ 扩展到 $\theta<5/24$。该推导仍待独立复核。这个指数衡量几乎所有目标下能研究的模数范围，仍允许例外偶数，无法换算为证明完成度。[阅读完整记录](research/2026-12-13.md)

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
| `make build` | Three pdfLaTeX passes per paper. Output stays under build/build/ and the published PDFs remain untouched. |
| `make verify` | Exact rational certificate checks followed by separate finite examples. See the [calculation guide](papers/01-factor-optimization/CALCULATIONS.md). |
| `make audit` | Numerical quadrature and comparisons for the factor model. |
| `make integrity` | Registered statements, references, evidence paths, local links and dependency consistency. |
| `make report` or `make check` | Run all checks afresh and write build/report.md with per-task logs. |

Four independent [GitHub Actions jobs](.github/workflows/reproduce.yml) upload evidence. A successful job establishes only its stated scope. No formal verification or human acceptance follows from CI. For example, `make impact ID=IC-T01` lists the registered claims to revisit if the transfer theorem changes.

## Citation and licenses

**Authors** · ScareofDark, Shenlin, uouoi, Kun, CZillion, Folium Perillae

For a paper, cite its title, the six authors and a permanent link to its revision. [CITATION.cff](CITATION.cff) describes the reproduction software. The [previous revision](https://github.com/ScareofDark/goldbach-factor-optimization/tree/d4fdb08f2924528cc0c76e0ef1141e6bb4d9c5ad) preserves the earlier file layout.

Software uses [MIT](LICENSES/MIT.txt). Public papers use [CC BY 4.0](LICENSES/CC-BY-4.0.txt). See [license scope](LICENSE) and [contribution guidelines](CONTRIBUTING.md). OpenAI Codex assisted substantially with arguments, code, checks and drafting.
