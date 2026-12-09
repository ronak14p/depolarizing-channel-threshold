# Certified Positive Quantum Capacity of the Single-Qubit Depolarizing Channel at $p = 4149/20000 = 0.20745$

This release (`v1.0.0`) provides the preprint, explicit integer Dicke-state witness, standalone offline verifier, and independent audit summary certifying
$$p_0 \;\in\; \left[\frac{4149}{20000},\; \frac{1}{4}\right] \;=\; [0.20745,\; 0.25]$$
for the zero-capacity threshold of the single-qubit depolarizing channel $\mathcal{D}_p(\rho) = (1-p)\rho + \frac{p}{3}(X\rho X + Y\rho Y + Z\rho Z)$.

## Key Result
- **Certified Achievability Breakthrough:** $Q(\mathcal{D}_{4149/20000}) \ge 1.307086063 \times 10^{-708} > 0$, strictly exceeding hashing (`0.1892896`), concatenated cat/repetition codes (`0.19036`--`0.19130`), Ahmed et al. (`0.2029161`), and Henry's December 9, 2026 evaluated point (`0.2072`, extrapolated crossing `0.20740`) by the exact margin `1/4000 = 0.00025`.
- **Certified Rate Bounds at $p = 4149/20000$:** $1.307086063 \times 10^{-708} \le Q(\mathcal{D}_{4149/20000}) \le 120453/1000000$ qubits per channel use (flagged degradable upper bound).
- **Method:** Explicit integer-specified rank-2 Dicke witness on $M = 10^{600}$ qubits (disjoint mod-3 supports, mean $460$, $K = 950$, $q = 21/40$), CPTP Schur-projection + erasure-flag receiver ($D = 940$), explicit finite-population transfer error ($\sim 10^{-165} \ll 10^{-108}$), 448-bit integer arithmetic, Householder tridiagonalization + Sturm $LDL^T$ bisection, and 160-digit `mpmath.iv` outward interval entropies.
- **Offline Verification:** Clean-room offline Docker (`oma-physics-run:ba0c7bb96b07`, `--network none --cpus 1 --memory 2g --read-only`) finishes in `~243 s` (`275 MiB` peak RSS), independently audited and approved (`APPROVE`).

## Repository Contents
- `paper.pdf` / `paper.tex`: Full manuscript with complete proofs, benchmark audit, and verification receipts.
- `verifier/`:
  - `run.py` — Standalone certified verifier (`9.6 KiB`, Python 3.12 + NumPy + mpmath).
  - `claim.json` — Explicit integer Dicke witness and claimed rational intervals.
  - `README.md` — Verifier instructions and container command.
- `REPRODUCE.md`, `REFEREE_SUMMARY.md`, `CITATION.cff`, `LICENSE`, `SHA256SUMS`.

## Author
Ronak Patel, Avon Labs.
