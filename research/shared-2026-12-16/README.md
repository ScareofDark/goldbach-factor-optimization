# Shared binary signs, 16 December 2026

We minimize a finite reflected sum over a common sign for each cofactor. The [model and error estimates](../phase-2026-12-17/certificates.md) specify the cutoffs and normalization. The [78 selected targets](minima.json) were checked before the wider interval scan. The [input matrices and certificate data](targets.json) include the diagonal witness for 843632.

Run `python -B research/shared-2026-12-16/worst.py` from the repository root. The program reconstructs the integer matrix and checks the branch bounds for the exceptional target 843632. It uses [the recorded inputs](targets.json) and the minimizing signs. The [earlier replay log](../phase-2026-12-17/prior-replay.txt) records the separate 78-target check. These two verification scopes differ.

[Shared.lean](Shared.lean) covers eight finite statements. [Major arcs](major.md) and [minor arcs](minor.md) are proposed analytic estimates. Their uniform positive margin for individual even targets remains open.
