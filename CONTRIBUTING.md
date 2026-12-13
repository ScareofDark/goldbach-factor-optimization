# Contributing

Start a short-lived branch such as `research/individual-coefficients`, `review/IC-T01` or `fix/PB-L01`. Open a pull request with the claim IDs, prior statement, proposed change, assumptions, evidence and limitations. Keep publication decisions separate from technical checks.

## Editing a statement

1. Edit the canonical main.tex. Keep existing IDs stable. The registry lists entries in manuscript order. For a new statement assign the next unused number within its paper and kind.
2. Run `uv run --frozen python scripts/registry.py --impact IC-T01` before editing the registry. Review dependencies and reset affected human decisions. For proof-only changes inspect the diff and select the relevant IDs manually.
3. Compute the SHA-256 of the changed LaTeX environment from begin through end, UTF-8 with LF line endings. Review the diff before copying the new digest into the registry. Update dependency and evidence lists, then run `make registry` and `make check`.
4. Inspect the built PDF in build/build/<paper>/ and update paper.pdf deliberately. Record mathematical changes in [the changelog](CHANGELOG.md).

## Release policy

Use a per-paper tag such as `individual-coefficients-v0.2.0` on the approved Git commit. Keep version numbers separate from claim IDs. Include the statement changes, known issues, paper PDF, source, associated scripts, checksums and check report in the release. Archive the exact commit link in the changelog. Never retarget a published tag. A working-paper release carries no implication of peer review.

The [review protocol](reviews/README.md) applies to both human and AI-assisted contributions. Use the licenses in [LICENSE](LICENSE) for the corresponding contribution type.
