# Exact Destructive Interference of Pairwise Distinguishable Photons

This repository accompanies the paper **"Exact Destructive Interference of Pairwise Distinguishable Photons: Corank Dichotomy and Resolution of Shchesnovich's Zero-Probability Conjecture"** by Nathan Orlando Gowda (Universitas Padjadjaran).

## Overview

In *Physical Review A* **91**, 013844 (2015), V. S. Shchesnovich formulated the **zero-probability conjecture** for multiphoton linear-optical scattering: that any non-classical zero output probability ($P = 0$) must originate from exact amplitude cancellation among a subset of *completely indistinguishable* photons, and must remain unchanged when the partial-distinguishability overlaps between non-identical photons are varied.

We resolve this conjecture completely across all photon numbers $N$, internal Hilbert-space dimensions $d = \dim\operatorname{span}\{|\phi_1\rangle,\dots,|\phi_N\rangle\}$, and output mode configurations $\vec{m}$:

1. **Universal Corank-1 Impossibility (Theorem 2.2):** Whenever the internal corank $\kappa = N - d \le 1$ and no two photons are identical ($|\langle \phi_a | \phi_b \rangle| < 1$ for all $a \neq b$), exact zero output probability is impossible unless the classical distinguishable probability vanishes ($P_{\mathrm{cl}} = 0$). This holds for every $N \ge 3$, every $M$-port unitary $U \in U(M)$, every zero-entry pattern, and both single-photon and arbitrarily bunched outputs—unconditionally proving the conjecture for all $N \le 3$.
2. **Exact Double-Singlet Collapse & Refutation at $N = 4, d = 2$ (Theorems 3.1–3.2):** At the sharp threshold $\kappa = 2$ ($N = 4$ photons in $\mathbb{C}^2$), a 3-beamsplitter $4 \times 4$ real orthogonal interferometer $U(\gamma) \in O(4)$ collapses the coincidence state onto $|\Psi^-\rangle_{12} \otimes |\Psi^-\rangle_{34}$ with amplitude vanishing if and only if $\cot^2\gamma = \operatorname{CR}(\phi_1,\phi_2,\phi_3,\phi_4)$, the projective cross-ratio of the four polarization states.
   - At $\cos\gamma = 3/5$, $\sin\gamma = 4/5$ and linear polarization slopes $r = (0, 4, 1, -3)$, all six pairwise overlaps satisfy $0 < |\langle \phi_a | \phi_b \rangle|^2 < 1$, the exact quantum output probability is $P(U, J) = 0$, and the classical probability is $P_{\mathrm{cl}}(U) = 337/2500 = 0.1348 > 0$.
   - Perturbing $|\phi_1\rangle \propto (1, t)$ yields $P(t) = \frac{441\,t^2}{53125(1+t^2)} > 0$ for every $t \neq 0$, refuting the distinguishability-invariance assertion as well.
   - **Anti-HOM Paradox:** Making any single pair of photons identical strictly *increases* the output probability from $0$ to a positive value.
3. **Full Generality (Theorems 3.3 & 4.1):** A minimal 5-port unitary dilation $U_5 \in U(5)$ realizes $P = 0$ for arbitrary non-coplanar Bloch-sphere quadruples (complex cross-ratio), completing the $(N, d)$ phase diagram for all $N \ge 4$ and $2 \le d \le N - 2$, together with an irreducible $2m$-photon $m$-singlet orthogonal family.

## Repository Contents

- `paper/multiphoton_zero_interference.tex` & `paper/multiphoton_zero_interference.pdf` — Self-contained manuscript with full human-readable proofs and optical circuit diagram.
- `lean/DoubleSingletRefutation.lean` — Formal verification in pure Lean 4.36.0 core of the corank-1 algebraic contradiction, the $N = 3$ bunched $(2,1)$ impossibility, the 16-component symbolic double-singlet collapse over an arbitrary commutative ring, symbolic orthogonality of $U(\gamma)$, and the exact rational witness properties.
- `code/verify_interference.py` — Independent Python/SymPy/NumPy verification suite covering all four theorem families, including direct $24 \times 24$ Gram-matrix evaluation and an explicit irreducible 6-photon orthogonal witness.

## Reproducing the Verification

```bash
# 1. Run the independent symbolic & numerical verification suite
python code/verify_interference.py

# 2. Type-check the Lean 4 formalization (tested with Lean 4.36.0)
lean lean/DoubleSingletRefutation.lean
```
