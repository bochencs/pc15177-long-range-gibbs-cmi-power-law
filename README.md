# PC-15177: Power-Law Conditional Mutual Information for High-Temperature Quantum Gibbs Marginals

**Author:** Bo Chen (University of Hong Kong)

Complete affirmative resolution of OpenPhysics Commons problem **PC-15177**.

## Main Result

For any finite spin system $\Lambda$ in an arbitrary graph metric (no degree or volume-growth condition) with site dimensions $\le d$, $k$-local Hamiltonian $H = \sum_Z h_Z$ satisfying $\sup_x \sum_{Z\ni x}\|h_Z\| \le J_0$ and $\sup_x \sum_{Z\ni x,\,\operatorname{diam}Z\ge R}\|h_Z\| \le J R^{-\alpha}$ ($\alpha > 0$, $R \ge 1$), whenever $0 < q = 2ekLM^k\beta \le 1/4$, all disjoint regions $A, B, C \subseteq \Lambda$ (including arbitrary nonempty exterior) obey
$$I(A:C\mid B)_\rho \le K(\beta)\min(|A|,|C|)\operatorname{dist}(A,C)^{-\alpha}$$
with explicit $K(\beta) = 2\log d\left(\sum_{n\ge 1} n^{\alpha+2}q^n\right)\left(\sum_{m\ge 1} m^{\alpha+1}2^{1-m}\right)$.

## Repository Contents

- `paper.pdf` / `paper/main.pdf` / `paper.tex` — Compiled manuscript and LaTeX source.
- `PROOF.md` — Full proof in Markdown (Sections 1--6).
- `check.py` — Numerical verification script (requires `numpy`) checking the classical preparation reconstruction error ($6.79 \times 10^{-16}$), exact one-site resampling conditional kernel errors ($\sim 1.6 \times 10^{-14}$), and the proper-marginal CMI bound on a 4-qubit long-range test system.
- `check_output.txt` — Recorded output of `check.py`.
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl` — Sanitized AI-assisted derivation and independent-review trajectory (23 events).
- `CITATION.cff` & `SHA256SUMS` — Citation metadata and file checksums.
