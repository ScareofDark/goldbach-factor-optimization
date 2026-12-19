# Working on Goldbach Research

Five public manuscripts belong here. The two-frequency supplement accompanies paper 05. Keep unpublished drafts, private reviews and credentials outside every public branch. Preserve author order and disclosure. Record substantial AI assistance.

1. Research proposes a statement and its quantifiers. Check the existing register before assigning a permanent ID.
2. Proof work spells out each input, its exact range, and every change to constants or exceptional sets.
3. A different reviewer challenges endpoints, uniformity, parity, sign, normalizations and transitions from averages to individual targets.
4. Verification writes independent checks where possible. Label reused logic, numerical checks and exact finite calculations separately.
5. Literature review compares hypotheses and conclusions against dated primary sources. A failed search does not establish novelty.
6. A human adjudicates the mathematical scope and any release. An agent may not approve its own work, record a human decision on someone's behalf or infer review from passing tests.

Keep public-safe records under reviews/<ID>/ following reviews/README.md. For unpublished work keep the same structure privately. Do not create empty approvals.

For any change to a statement or argument, inspect its downstream dependencies using the registry. Update references/claims.json deliberately, reset impacted reviews and explain the change in CHANGELOG.md. Regenerate tables with make registry. Run make check before proposing a merge. The Python alternatives are in README.md. Never run search.py in a certificate directory. Do not hand-edit generated exports or overwrite a released PDF with an unreviewed build.
