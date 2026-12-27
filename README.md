# PC-10662: Trace-Based Spectral Gap Test, Explicit Families, and Exponential Sensitivity for Metric Quantum Graphs

Partial result on **PC-10662** (*Connectivity and the classical mixing gap of metric quantum graphs*).

## Scope and Main Results

1. **Trace-based spectral gap test (`CRITERION.md`, §1; Part I of `paper.pdf`)**: For any finite mixing stochastic matrix $F$ (in particular the bond-walk matrix $F_B$ of a metric quantum graph), restates the eigenvalue gap condition $g_B = 1 - \max_{\lambda \ne 1} |\lambda(F_B)|$ up to universal constants in terms of weighted closed-walk return sums $R_h = \operatorname{tr}(F_B^h) - 1$ up to lengths $h = O(B/g_B)$ with tolerance $512^{-2(2B-1)}$. This is a general matrix-trace reformulation rather than a structural criterion directly in terms of graph geometry and local vertex scattering probabilities; a general structural criterion across all metric quantum graphs in regimes (a)–(c) remains open. The power-sum lemma (4) behind §1 is a self-contained elementary weaker form of Turán's second power-sum theorem (which gives the stronger classical lower bound $2(n/(8e(2n-1)))^n$ for unit coefficients on powers $n$ through $2n-1$).
2. **Exact gap rates for specific explicit families (`CRITERION.md`, §§2–4)**:
   - **Single high-degree Kirchhoff hub with cycles of lengths $m$ and $m+1$ (§2)**: Proves $g_B \asymp \min\{1/(Dm),\, D/m^3\}$ with $B = D(2m+1)/4$, illustrating both nearly reflecting Kirchhoff hubs and deterministic corridors.
   - **Sparse degree-4 de Bruijn-type nonexpander family with chosen scattering (§§3–4)**: Proves $g_B = 1 - r^{1/m}$ under uniform noisy-copy transmission $(1+r)/2$, shows uniform spectral gaps persist with $O(B^{1-\gamma})$ ($0<\gamma<1$) completely transmitting selected ends, and constructs a regime with $O(B/(\log B)^2)$ completely transmitting ends having $g_B \asymp \log\log B / \log B$.
   These settle the specific explicit families above rather than regimes (a)–(c) in general.
3. **Exponential sensitivity theorem (`SENSITIVITY.md`, Part II of `paper.pdf`)**: Proves that on identical underlying graphs and bond lengths, two scattering assignments differing by exponentially small perturbations can sit on opposite sides of the spectral-gap threshold.
4. **Exact symbolic verification (`scripts/check.py`)**: Verifies characteristic polynomials and channel powers exactly via SymPy across seven finite instances up to 512 directed ends.

## Contents

- `paper.pdf`, `paper/main.pdf`, `paper/main.tex` — Compiled self-contained manuscript.
- `CRITERION.md` — Part I: Trace-based return test (via a weaker form of Turán's second power-sum theorem) and explicit families.
- `SENSITIVITY.md` — Part II: Exponential sensitivity of the spectral gap.
- `scripts/check.py` — Standalone exact SymPy verification script.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl` — Sanitized research trajectory and session trace.
- `CITATION.cff`, `SHA256SUMS` — Citation metadata and SHA-256 checksums.

## References

- P. Turán, *Eine neue Methode in der Analysis und deren Anwendungen*, Akadémiai Kiadó, Budapest, 1953; revised English edition: *On a New Method of Analysis and Its Applications*, Wiley, New York, 1984.
- OpenPhysics Commons Problem PC-10662 and earlier submission `#6841` (https://github.com/OpenRSI-Foundation/physics-commons/issues/6841).

## Reproduction

```bash
uv run --with sympy python3 -I -B scripts/check.py
shasum -a 256 -c SHA256SUMS
```
