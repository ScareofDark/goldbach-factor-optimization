# Claim register

Each ID follows a statement across revisions. The printed number follows the PDF.
Arrows run from inputs to consequences. These are manually recorded proof dependencies, not a formal proof graph.

| Paper | Statements | Awaiting review |
|---|---:|---:|
| [Factor pattern optimization](../papers/01-factor-optimization/PROOF_STATUS.md) | 8 | 8 |
| [Goldbach variance](../papers/02-goldbach-variance/PROOF_STATUS.md) | 8 | 8 |
| [Individual coefficients](../papers/03-individual-coefficients/PROOF_STATUS.md) | 11 | 11 |
| [Parity barrier](../papers/04-parity-barrier/PROOF_STATUS.md) | 10 | 10 |
| [Shifted prime sums and the distribution of Goldbach primes in residue classes](../papers/05-level-of-distribution/PROOF_STATUS.md) | 8 | 8 |

## How to read this register

T = theorem, L = lemma, P = proposition, C = corollary. IDs are local to the paper prefix. Review status is independent of all executable checks.

The [registry](claims.json) records selected direct inputs. Citation keys are local to each paper. The [combined BibTeX export](REFERENCES.bib) prefixes each key with the paper code. Entries preserve the inline LaTeX citation text, including grouped references. The manuscripts use inline bibliographies.

Run `uv run --frozen python scripts/registry.py --impact IC-T01` to list recorded consequences. Proof edits outside statement environments require manual impact assessment. See [review instructions](../reviews/README.md).
