# AI Research Trajectory — PC-91135

- **Problem:** PC-91135 (*Can joint measurements save a fixed fraction of the photons needed to detect a faint point inside an unknown annulus?*)
- **Contributor:** Bo Chen (University of Hong Kong, `@bochencs`)
- **AI Models:** GPT-6 series
- **Trace file:** `trace/session_trace.jsonl` (51 events, `2026-12-27T10:53:01Z` to `2026-12-27T11:45:55Z`)

## Workflow Summary

1. **Problem & Literature Review:** Inspected PC-91135 (`#9920`) and background imaging literature (Tsang 2016, Huang–Lupo 2021, Grace–Guha 2021, Deshler et al. 2026).
2. **Asymptotic Equivalence Proof (`POISSON.md`):** Reduced scenes to radial sectors via independent random rotations, proved triangular Chebyshev change-of-basis bounds, constructed pilot moment-matching estimators and sector-level Poisson comparisons showing $\lim_{m\to\infty} N_{\mathrm{S}}(m)/N_{\mathrm{J}}(m) = 1$.
3. **Limiting Constant, Computability, and Certified Enclosure (`CONSTANT.md`, `COMPUTATION.md`, `DUAL.md`):** Identified the limiting Poisson experiment threshold $t_*$, proved computability, and certified $0.40 < t_* < 0.50$ via exact integer polynomial positivity and 128-bit Arb arithmetic (`dual.py`, `bounds.py`).
4. **Independent Audits (`audit/REVIEW.md`, `audit/CONSTANT-REVIEW.md`):** Independently audited all four modules (catching and correcting an analytic-vs-real-part moment identity step in `COMPUTATION.md` §3) and verified both Arb scripts.
