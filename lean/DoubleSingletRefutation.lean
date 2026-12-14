/-
  DoubleSingletRefutation.lean
  Formal verification of the corank dichotomy and exact 4-photon refutation
  of Shchesnovich's zero-probability conjecture (Phys. Rev. A 91, 013844, 2015).

  Verified theorems (pure Lean 4.36.0 core, no external libraries):
    1. corank1_case3_contradiction_int & corank1_universal_ring_identity:
       Algebraic core of the universal Corank-1 Impossibility Theorem (all N >= 3).
    2. n3_bunched_21_impossibility:
       Impossibility of exact zero probability for N = 3 bunched output (2, 1).
    3. double_singlet_collapse:
       Exact 16-component symbolic identity over any commutative ring R proving
       that the 3-beamsplitter interferometer collapses |Psi_out> in (R^2)^{x4}
       to the double-singlet state |Psi^->_{12} (x) |Psi^->_{34} times the
       projective cross-ratio amplitude.
    4. orthogonal_3bs_unitarity:
       Exact symbolic orthogonality M(c, s)^T M(c, s) = 2(c^2 + s^2) I_4.
    5. witness_unitarity, witness_all_overlaps_strict, witness_exact_zero_probability,
       witness_classical_probability_positive, witness_perturbation_sensitivity,
       witness_anti_hom_paradox:
       Complete certification of the rational witness (c, s) = (3/5, 4/5),
       r = (0, 4, 1, -3), including strict overlaps in (0, 1), P_quantum = 0,
       P_cl = 337/2500 > 0, overlap sensitivity, and the Anti-HOM paradox.
    6. double_singlet_permanent_zero:
       Symbolic verification that per(A) = 0 for the double-singlet family.
-/

namespace MultiphotonInterference

open Lean.Grind

/-! ### 1. Universal Corank-1 Algebraic Impossibility (All N >= 3) -/

theorem corank1_case3_contradiction_int
    (a11 a12 a1N a21 a22 a2N aN1 aN2 aNN : Int)
    (h11 : a11 ≠ 0) (h22 : a22 ≠ 0) (hNN : aNN ≠ 0)
    (eqA1 : a11 * aNN + a1N * aN1 = 0)
    (eqA2 : a22 * aNN + a2N * aN2 = 0)
    (eqB1 : aN1 * (a12 * a2N + a1N * a22) = 0)
    (eqB2 : aN2 * (a21 * a1N + a2N * a11) = 0)
    (eqB3 : a12 * (a21 * aNN + a2N * aN1) = 0) :
    False := by
  have h1N : a1N ≠ 0 := by
    intro h
    rw [h, Int.zero_mul, Int.add_zero] at eqA1
    exact Int.mul_eq_zero.mp eqA1 |>.elim h11 hNN
  have hN1 : aN1 ≠ 0 := by
    intro h
    rw [h, Int.mul_zero, Int.add_zero] at eqA1
    exact Int.mul_eq_zero.mp eqA1 |>.elim h11 hNN
  have h2N : a2N ≠ 0 := by
    intro h
    rw [h, Int.zero_mul, Int.add_zero] at eqA2
    exact Int.mul_eq_zero.mp eqA2 |>.elim h22 hNN
  have hN2 : aN2 ≠ 0 := by
    intro h
    rw [h, Int.mul_zero, Int.add_zero] at eqA2
    exact Int.mul_eq_zero.mp eqA2 |>.elim h22 hNN
  have hb1 : a12 * a2N + a1N * a22 = 0 :=
    (Int.mul_eq_zero.mp eqB1).resolve_left hN1
  have hb2 : a21 * a1N + a2N * a11 = 0 :=
    (Int.mul_eq_zero.mp eqB2).resolve_left hN2
  have h12 : a12 ≠ 0 := by
    intro h
    rw [h, Int.zero_mul, Int.zero_add] at hb1
    exact Int.mul_eq_zero.mp hb1 |>.elim h1N h22
  have hb3 : a21 * aNN + a2N * aN1 = 0 :=
    (Int.mul_eq_zero.mp eqB3).resolve_left h12
  have hcomb : a1N * (a21 * aNN + a2N * aN1) - aNN * (a21 * a1N + a2N * a11)
      - a2N * (a11 * aNN + a1N * aN1) = -2 * (a2N * (a11 * aNN)) := by
    grind
  rw [hb3, hb2, eqA1] at hcomb
  have hprod : a2N * (a11 * aNN) = 0 := by omega
  rcases Int.mul_eq_zero.mp hprod with h | h
  · exact h2N h
  · exact (Int.mul_eq_zero.mp h).elim h11 hNN

/-- Universal polynomial identity over any commutative ring R (including C):
the three reduced corank-1 equations imply 2 * a2N * a11 * aNN = 0. -/
theorem corank1_universal_ring_identity {R : Type} [CommRing R]
    (a11 a1N a21 a2N aN1 aNN : R)
    (eqA1 : a11 * aNN + a1N * aN1 = 0)
    (hb2 : a21 * a1N + a2N * a11 = 0)
    (hb3 : a21 * aNN + a2N * aN1 = 0) :
    (2 : R) * a2N * a11 * aNN = 0 := by
  have h : a1N * (a21 * aNN + a2N * aN1) - aNN * (a21 * a1N + a2N * a11)
      - a2N * (a11 * aNN + a1N * aN1) = -(2 : R) * a2N * a11 * aNN := by
    grind
  rw [hb3, hb2, eqA1] at h
  grind

/-- N = 3 bunched output (2, 1) impossibility over any commutative ring R. -/
theorem n3_bunched_21_impossibility {R : Type} [CommRing R]
    (a b c : R)
    (h01 : b = 0) (h10 : a + c = 0) (h11 : a + b = 0) (h20 : c = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 := by
  grind

/-! ### 2. Exact Double-Singlet Collapse Identity for N = 4 in R^2 (All 16 Components) -/

def perms4 : List (Fin 4 × Fin 4 × Fin 4 × Fin 4) :=
  [ (0,1,2,3), (0,1,3,2), (0,2,1,3), (0,2,3,1), (0,3,1,2), (0,3,2,1),
    (1,0,2,3), (1,0,3,2), (1,2,0,3), (1,2,3,0), (1,3,0,2), (1,3,2,0),
    (2,0,1,3), (2,0,3,1), (2,1,0,3), (2,1,3,0), (2,3,0,1), (2,3,1,0),
    (3,0,1,2), (3,0,2,1), (3,1,0,2), (3,1,2,0), (3,2,0,1), (3,2,1,0) ]

def matA {R : Type} [CommRing R] (a1 a2 a3 b1 b3 b4 : R) : Fin 4 → Fin 4 → R
  | ⟨0, _⟩, ⟨0, _⟩ => -a1 | ⟨0, _⟩, ⟨1, _⟩ => a2 | ⟨0, _⟩, ⟨2, _⟩ => -a3 | ⟨0, _⟩, ⟨3, _⟩ => 0
  | ⟨1, _⟩, ⟨0, _⟩ =>  a1 | ⟨1, _⟩, ⟨1, _⟩ => a2 | ⟨1, _⟩, ⟨2, _⟩ =>  a3 | ⟨1, _⟩, ⟨3, _⟩ => 0
  | ⟨2, _⟩, ⟨0, _⟩ =>  b1 | ⟨2, _⟩, ⟨1, _⟩ =>  0 | ⟨2, _⟩, ⟨2, _⟩ =>  b3 | ⟨2, _⟩, ⟨3, _⟩ => -b4
  | ⟨3, _⟩, ⟨0, _⟩ =>  b1 | ⟨3, _⟩, ⟨1, _⟩ =>  0 | ⟨3, _⟩, ⟨2, _⟩ =>  b3 | ⟨3, _⟩, ⟨3, _⟩ =>  b4

def stateComp {R : Type} (u v : Fin 4 → R) (bit : Bool) (j : Fin 4) : R :=
  if bit then v j else u j

def psiComponent {R : Type} [CommRing R]
    (a1 a2 a3 b1 b3 b4 : R) (u v : Fin 4 → R) (b0 b1_ b2 b3_ : Bool) : R :=
  perms4.foldl (fun acc p =>
    let (s0, s1, s2, s3) := p
    let A := matA a1 a2 a3 b1 b3 b4
    acc + (A 0 s0 * A 1 s1 * A 2 s2 * A 3 s3) *
          (stateComp u v b0 s0 * stateComp u v b1_ s1 *
           stateComp u v b2 s2 * stateComp u v b3_ s3)) 0

def det2 {R : Type} [CommRing R] (u v : Fin 4 → R) (i j : Fin 4) : R :=
  u i * v j - v i * u j

def doubleSingletScalar {R : Type} [CommRing R]
    (a1 a2 a3 b1 b3 b4 : R) (u v : Fin 4 → R) : R :=
  a2 * b4 * (a1 * b3 * det2 u v 1 0 * det2 u v 2 3 +
             a3 * b1 * det2 u v 1 2 * det2 u v 0 3)

def singletSign {R : Type} [CommRing R] (x y : Bool) : R :=
  match x, y with
  | false, true => 1
  | true, false => -1
  | _, _        => 0

/-- Theorem 3.1 (Exact Double-Singlet Collapse over ANY commutative ring R). -/
theorem double_singlet_collapse {R : Type} [CommRing R]
    (a1 a2 a3 b1 b3 b4 : R) (u v : Fin 4 → R) (b0 b1_ b2 b3_ : Bool) :
    psiComponent a1 a2 a3 b1 b3 b4 u v b0 b1_ b2 b3_ =
    singletSign b0 b1_ * singletSign b2 b3_ * doubleSingletScalar a1 a2 a3 b1 b3 b4 u v := by
  cases b0 <;> cases b1_ <;> cases b2 <;> cases b3_ <;>
    simp only [psiComponent, perms4, List.foldl, matA, stateComp,
               singletSign, doubleSingletScalar, det2] <;>
    grind

/-! ### 3. Exact Unitarity of the 3-Beamsplitter Orthogonal Interferometer U(c, s) -/

private theorem fin4_forall {P : Fin 4 → Prop}
    (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3) : ∀ i : Fin 4, P i
  | ⟨0, _⟩ => h0
  | ⟨1, _⟩ => h1
  | ⟨2, _⟩ => h2
  | ⟨3, _⟩ => h3

/-- Scaled matrix M(c, s) = sqrt(2) * U(c, s) satisfies M^T M = 2(c^2 + s^2) I_4
(diagonal entries 2(c^2+s^2) on columns 0, 2 and 2 on columns 1, 3; all off-diagonals 0). -/
theorem orthogonal_3bs_unitarity {R : Type} [CommRing R] (c s : R) :
    ∀ i j : Fin 4,
    let M := matA c 1 (-s) s c 1
    M 0 i * M 0 j + M 1 i * M 1 j + M 2 i * M 2 j + M 3 i * M 3 j =
    if i = j then
      if (i = 0 ∨ i = 2) then (2 : R) * (c * c + s * s) else (2 : R)
    else 0 := by
  refine fin4_forall ?_ ?_ ?_ ?_ <;> refine fin4_forall ?_ ?_ ?_ ?_ <;>
    simp only [matA] <;> grind

/-! ### 4. Concrete Exact Rational Counterexample: c = 3/5, s = 4/5, r = (0, 4, 1, -3) -/

def witU : Fin 4 → Int
  | ⟨0, _⟩ => 1 | ⟨1, _⟩ => 1 | ⟨2, _⟩ => 1 | ⟨3, _⟩ => 1

def witV : Fin 4 → Int
  | ⟨0, _⟩ => 0 | ⟨1, _⟩ => 4 | ⟨2, _⟩ => 1 | ⟨3, _⟩ => -3

/-- Unitarity of W = sqrt(50) * U: W^T W = 50 * I_4. -/
theorem witness_unitarity :
    ∀ i j : Fin 4,
    let W := matA (3 : Int) 5 (-4) 4 3 5
    W 0 i * W 0 j + W 1 i * W 1 j + W 2 i * W 2 j + W 3 i * W 3 j =
    if i = j then 50 else 0 := by
  decide

/-- All 6 pairwise overlaps satisfy 0 < |<phi_i|phi_j>|^2 < 1. -/
theorem witness_all_overlaps_strict :
    ∀ i j : Fin 4, i ≠ j →
    let ip := witU i * witU j + witV i * witV j
    let ni := witU i * witU i + witV i * witV i
    let nj := witU j * witU j + witV j * witV j
    0 < ip * ip ∧ ip * ip < ni * nj := by
  decide

/-- Exact zero quantum output state: all 16 components of |Psi_out> vanish identically. -/
theorem witness_exact_zero_probability (b0 b1_ b2 b3_ : Bool) :
    psiComponent (3 : Int) 5 (-4) 4 3 5 witU witV b0 b1_ b2 b3_ = 0 := by
  rw [double_singlet_collapse]
  have hS : doubleSingletScalar (3 : Int) 5 (-4) 4 3 5 witU witV = 0 := by decide
  rw [hS]
  grind

/-- Exact classical (completely distinguishable) probability:
per(|W|^2) = 842500, hence P_cl(U) = 842500 / 50^4 = 337 / 2500 > 0. -/
theorem witness_classical_probability_positive :
    perms4.foldl (fun acc p =>
      let (s0, s1, s2, s3) := p
      let W := matA (3 : Int) 5 (-4) 4 3 5
      let a := W 0 s0 * W 1 s1 * W 2 s2 * W 3 s3
      acc + a * a) 0 = 842500 := by
  decide

/-- Exact sensitivity (Refutation of Shchesnovich's Assertion 2):
perturbing phi_1 from (1, 0) to (1, t) yields S(t) = -2100 * t (nonzero for every t != 0). -/
theorem witness_perturbation_sensitivity {R : Type} [CommRing R] (t : R) :
    let u : Fin 4 → R := fun _ => 1
    let v : Fin 4 → R := fun i => match i with
      | ⟨0, _⟩ => t | ⟨1, _⟩ => 4 | ⟨2, _⟩ => 1 | ⟨3, _⟩ => -3
    doubleSingletScalar (3 : R) 5 (-4) 4 3 5 u v = -(2100 : R) * t := by
  simp only [doubleSingletScalar, det2]
  grind

/-- Exact Anti-HOM Paradox: making ANY pair (i, j) identical destroys the zero. -/
theorem witness_anti_hom_paradox :
    ∀ i j : Fin 4, i < j →
    let vMod : Fin 4 → Int := fun k => if k = j then witV i else witV k
    doubleSingletScalar (3 : Int) 5 (-4) 4 3 5 witU vMod ≠ 0 := by
  decide

/-! ### 5. Exact Permanent-Zero Verification for the Double-Singlet Family -/

theorem double_singlet_permanent_zero {R : Type} [CommRing R]
    (a1 a2 a3 b1 b3 b4 : R) :
    perms4.foldl (fun acc p =>
      let (s0, s1, s2, s3) := p
      let A := matA a1 a2 a3 b1 b3 b4
      acc + A 0 s0 * A 1 s1 * A 2 s2 * A 3 s3) 0 = 0 := by
  simp only [perms4, List.foldl, matA]
  grind

end MultiphotonInterference

#print axioms MultiphotonInterference.corank1_case3_contradiction_int
#print axioms MultiphotonInterference.corank1_universal_ring_identity
#print axioms MultiphotonInterference.n3_bunched_21_impossibility
#print axioms MultiphotonInterference.double_singlet_collapse
#print axioms MultiphotonInterference.orthogonal_3bs_unitarity
#print axioms MultiphotonInterference.witness_unitarity
#print axioms MultiphotonInterference.witness_all_overlaps_strict
#print axioms MultiphotonInterference.witness_exact_zero_probability
#print axioms MultiphotonInterference.witness_classical_probability_positive
#print axioms MultiphotonInterference.witness_perturbation_sensitivity
#print axioms MultiphotonInterference.witness_anti_hom_paradox
#print axioms MultiphotonInterference.double_singlet_permanent_zero
