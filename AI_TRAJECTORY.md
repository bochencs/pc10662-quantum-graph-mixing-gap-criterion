# AI Research Trajectory

This repository contains the solution package for OpenPhysics Commons problem **PC-10662** (*Connectivity and the classical mixing gap of metric quantum graphs*), produced with assistance from the **GPT-6 series** models under human supervision by Bo Chen (University of Hong Kong).

## Summary of Workflow

1. **Global weighted-return criterion & structural regimes (`CRITERION.md`)**: Proved the sharp two-sided weighted closed-walk return criterion for $g_B$ via contour integration of the logarithmic derivative of the characteristic polynomial, then solved regimes (a), (b), and (c) with explicit high-degree Kirchhoff hub, corridor, and sparse nonexpander families.
2. **Exponential sensitivity (`SENSITIVITY.md`)**: Proved that exponentially small scattering perturbations on identical graphs can shift $g_B$ across the threshold.
3. **Symbolic verification & packaging (`scripts/check.py`)**: Verified exact characteristic polynomials and channel powers across seven finite graphs up to 512 directed ends with SymPy, compiled `paper.pdf` with stripped metadata, and sanitized `trace/session_trace.jsonl` (12 events).
