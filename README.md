## Version 1.2 (18 December 2026): audited and revised

**Exact multiphoton zeros without identical photons: a corank dichotomy and Shchesnovich's conjecture**

- `paper/` holds the revised manuscript (self-contained `.tex` and `.pdf`).
- `paper/source/` holds the manuscript source, `numbers.tex` and the programs that recompute every number in the paper (`scripts/make_numbers.py`; run `python -I make_numbers.py` from `paper/source/scripts`).
- The revision followed an independent audit and five rounds of referee-style review; earlier files (`code/`, older text) are kept for reference.

**Use of generative AI.** Use of generative AI: Gemini Neon (Google; product name shown in its interface, no version number available) was used on 13-14 December 2026 for the original research, the first proofs, a first Lean 4 formalization, first verification code and a first draft. Claude Opus 5.5 (Anthropic) was used on 17-18 December 2026 to audit every proof, correct errors, write the exact verification programs, search the literature and rewrite the manuscript; Claude Sonnet 5.5 (Anthropic) acted as an additional reviewer. The author directed the work, checked and reviewed the correctness of the results, and takes full responsibility for the content. AI tools are not authors.

---

# Exact Destructive Interference of Pairwise Distinguishable Photons

Preprint and verification repository by Nathan Orlando Gowda (Universitas Padjadjaran), addressing the zero-probability conjecture of V. S. Shchesnovich (*Phys. Rev. A* **91**, 013844, 2015) for multiphoton linear-optical scattering.

## Verification Status Table

| Result in Paper | Status | Notes on Coverage |
|---|---|---|
| **Proposition 2.1** (Hyperplane-avoidance necessary condition: $P=0 \implies \operatorname{per}(A)=0$) | PROVEN BY HAND | Proved analytically for all $N \ge 2$ and all output mode configurations $\vec{m}$. Not formalized in Lean. |
| **Theorem 2.2 & Corollary 2.3** (Corank-1 impossibility: $\kappa = N - d \le 1$, pairwise non-identical photons $\implies P=0 \iff P_{\mathrm{cl}}=0$) | PROVEN BY HAND; CHECKED IN LEAN 4 (core algebra & $N=3$ bunched case) | General-$N$ proof is analytic in the paper. Lean 4 verifies the corank-1 algebraic contradiction and the $N=3$ bunched $(2,1)$ impossibility. |
| **Theorem 3.1** (Double-singlet collapse and cross-ratio condition $\cot^2\gamma = \operatorname{CR}(\phi_1,\phi_2,\phi_3,\phi_4)$ for $U(\gamma)\in O(4)$) | PROVEN BY HAND; CHECKED BY COMPUTER; CHECKED IN LEAN 4 | Symbolic 16-component expansion over an arbitrary commutative ring and symbolic orthogonality of $U(\gamma)$ verified in Lean 4 and SymPy. |
| **Theorem 3.2** (Concrete rational counterexample at $N=4, d=2$: $P=0$, $P_{\mathrm{cl}}=337/2500$, perturbation sensitivity $P(t)>0$, and pairwise-identification probability increase) | PROVEN BY HAND; CHECKED BY COMPUTER; CHECKED IN LEAN 4 | Exact rational identities verified in Lean 4 (`DoubleSingletRefutation.lean`) and via direct $24\times 24$ Gram-matrix permanent evaluation in Python. |
| **Theorem 3.3** (Minimal 5-port unitary dilation $U_5\in U(5)$ for non-coplanar Bloch quadruples) | PROVEN BY HAND; CHECKED BY COMPUTER | Proved analytically and checked numerically/symbolically at $\chi=-i$ ($P_{\mathrm{cl}}=(3-2\sqrt{2})/4$) in Python. Not formalized in Lean. |
| **Theorem 4.1 & Proposition 4.2** ($(N,d)$ phase diagram for $N\ge 4, 2\le d\le N-2$, irreducible $2m$-photon $O(2m)$ family, and mixed-state support criterion) | PROVEN BY HAND; CHECKED BY COMPUTER | Proved analytically for all $N\ge 4$; irreducible $N=6$ witness checked numerically in Python. Not formalized in Lean. |

## Files

- [`paper/multiphoton_zero_interference.tex`](paper/multiphoton_zero_interference.tex) and [`paper/multiphoton_zero_interference.pdf`](paper/multiphoton_zero_interference.pdf): Self-contained manuscript with proofs and optical circuit diagram.
- [`lean/DoubleSingletRefutation.lean`](lean/DoubleSingletRefutation.lean): Lean 4.36.0 core verification (no external packages). Covers the corank-1 algebraic contradiction, the $N=3$ bunched $(2,1)$ impossibility, the 16-component symbolic double-singlet identity over an arbitrary commutative ring, symbolic orthogonality of $U(\gamma)$, and the rational $N=4$ witness identities. Does **not** formalize the general-$N$ induction of Theorem 2.2, the 5-port complex dilation (Theorem 3.3), or the $N\ge 6$ family (Theorem 4.1).
- [`code/verify_interference.py`](code/verify_interference.py): Python/SymPy/NumPy verification script across four test suites, including $24\times 24$ Gram-matrix permanent checks and an $N=6$ irreducible witness.

## Reproducing the Checks

```bash
python code/verify_interference.py
lean lean/DoubleSingletRefutation.lean
```

## Disclosure

AI tools were used to assist with the computations, verification code, and drafting. The author takes full responsibility for the content.
