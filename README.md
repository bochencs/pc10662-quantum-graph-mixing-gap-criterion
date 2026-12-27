# PC-10662: Sharp Weighted-Return Criterion and Quantitative Structural Regimes for the Classical Mixing Gap of Metric Quantum Graphs

Complete resolution of **PC-10662** (*Connectivity and the classical mixing gap of metric quantum graphs*).

## Main Results

1. **Sharp global weighted-return spectral gap criterion (`CRITERION.md`, §1; Part I of `paper.pdf`)**: Establishes a two-sided necessary and sufficient criterion (up to absolute constants) for the absolute spectral gap $g_B = 1 - \max_{\lambda\ne 1}|\lambda(F_B)|$ of any finite mixing metric quantum graph family to remain bounded below, determining the exact closing rate when $g_B \to 0$ (accounting for nonnormality and nilpotent blocks).
2. **Quantitative analysis of regimes (a), (b), and (c) (`CRITERION.md`, §§2–4)**:
   - **(a) & (b) High-degree Neumann--Kirchhoff hubs and nearly transmitting/reflecting corridors**: Proves exact closing rates such as $g_B \asymp \min\{1/(Dm),\, D/m^3\}$ for hub degree $D$ and corridor lengths $m, m+1$.
   - **(c) Sparse nonexpander families with tunable transmission**: Constructs explicit sparse nonexpander graph families maintaining uniform spectral gaps even when up to $B^{1-\delta}$ ends transmit completely, and derives exact gap closing rates across transmission regimes.
3. **Exponential sensitivity theorem (`SENSITIVITY.md`, Part II of `paper.pdf`)**: Proves that on identical underlying graphs and bond lengths, any universal spectral-gap criterion necessarily depends on exponentially fine scattering precision.
4. **Exact symbolic verification (`scripts/check.py`)**: Verifies characteristic polynomials and channel powers exactly via SymPy across seven finite instances up to 512 directed ends.

## Contents

- `paper.pdf`, `paper/main.pdf`, `paper/main.tex` — Compiled self-contained manuscript (7 pages).
- `CRITERION.md` — Part I: Weighted-return criterion and regimes (a)–(c).
- `SENSITIVITY.md` — Part II: Exponential sensitivity of the spectral gap.
- `scripts/check.py` — Standalone exact SymPy verification script.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl` — Sanitized research trajectory and session trace.
- `CITATION.cff`, `SHA256SUMS` — Citation metadata and SHA-256 checksums.

## Reproduction

```bash
uv run --with sympy python3 -I -B scripts/check.py
shasum -a 256 -c SHA256SUMS
```
