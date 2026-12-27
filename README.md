# PC-91135: Asymptotic Equivalence of Joint and Adaptive One-Photon Detection inside an Unknown Annulus

Complete affirmative resolution of OpenPhysics Commons problem **PC-91135** (*Can joint measurements save a fixed fraction of the photons needed to detect a faint point inside an unknown annulus?*), together with the exact limiting Poisson experiment, computability of the leading constant $t_*$, and certified bounds $0.40 < t_* < 0.50$.

## Main Results (`paper.pdf`, `modules/`)

1. **Affirmative proof of PC-91135 (`modules/POISSON.md`, `paper.pdf` §1):** For detecting a faint point of weight $\epsilon = 4 \cdot 9^{-m}$ at the known center of an arbitrary unknown incoherent scene supported on $A = \{z \in \mathbb{R}^2 : 1/2 \le |z| \le 1\}$ under a Gaussian PSF, we prove
   $$\lim_{m\to\infty} \frac{N_{\mathrm{S}}(m)}{N_{\mathrm{J}}(m)} = 1,$$
   so joint quantum measurements cannot save any fixed fraction of the photons required by adaptive one-photon measurements without quantum memory.
2. **Exact limiting Poisson experiment and leading constant (`modules/CONSTANT.md`, `paper.pdf` §2):** With $a_m = (3/16)^{2m}/(4^m (m!)^2)$, proves that $a_m N_{\mathrm{J}}(m)$ and $a_m N_{\mathrm{S}}(m)$ both converge to the exact minimax threshold $t_*$ of a limiting multi-sector Poisson experiment.
3. **Computability & certified two-sided enclosure $0.40 < t_* < 0.50$ (`modules/COMPUTATION.md`, `modules/DUAL.md`, `paper.pdf` §§3–4):** Proves computability of $t_*$ and certifies $0.40 < t_* < 0.50$ via exact integer polynomial positivity and 128-bit Arb interval arithmetic (`scripts/bounds.py` certifying $t_* > 0.40$ via Bayes lower bound $0.333426 > 1/3$; `scripts/dual.py` certifying $t_* < 0.50$ with maximum error $0.332645 < 1/3$ across all 126 intervals).

## Repository Contents

- `paper.pdf`, `paper/main.pdf`, `paper/main.tex` — Compiled manuscript and LaTeX source.
- `modules/POISSON.md`, `modules/CONSTANT.md`, `modules/COMPUTATION.md`, `modules/DUAL.md` — Complete mathematical proof modules.
- `audit/REVIEW.md`, `audit/CONSTANT-REVIEW.md` — Independent step-by-step mathematical audit reports.
- `scripts/dual.py`, `scripts/bounds.py` — Standalone `python-flint` (Arb) exact-polynomial and interval-arithmetic certification scripts.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl` — Derivation and independent audit trajectory.
- `CITATION.cff`, `SHA256SUMS` — Citation metadata and SHA-256 checksums.

## Reproduction

```bash
uv run --with python-flint --with numpy python3 scripts/dual.py
uv run --with python-flint --with numpy python3 scripts/bounds.py
shasum -a 256 -c SHA256SUMS
```
