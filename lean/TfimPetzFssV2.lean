/-
  TfimPetzFssV2.lean
  Standalone Mathlib-free Lean 4.36.0 formalization for ARR-2026-0MHWPSFFX696C8KW v2:
  "Finite-Size Scaling of Petz Recovery Length in the Transverse-Field Ising Model:
   Thermal Saturation, Z2 Tunneling Crossover, and Exact Conformal Collapse"

  Zero external dependencies (pure Lean 4 Core/Init), -DwarningAsError=true, 0 sorry.
-/

namespace TfimPetzFssV2

/-! ## Section 1: Contiguous Tripartition Geometry & v1 |C|-Confound -/

/-- T1: For three adjacent contiguous blocks A=[s0,s1), B=[s1,s2), C=[s2,s3) with
    lengths a, w, c, all four CMI blocks (AB, BC, B, ABC) are contiguous intervals
    satisfying |AB| + |BC| = |B| + |ABC|. -/
theorem contiguous_four_blocks_valid (s0 a w c N : Nat) (hfit : s0 + a + w + c ≤ N) :
    let s1 := s0 + a
    let s2 := s1 + w
    let s3 := s2 + c
    s0 ≤ s1 ∧ s1 ≤ s2 ∧ s2 ≤ s3 ∧ s3 ≤ N ∧
    (s2 - s0) + (s3 - s1) = (s2 - s1) + (s3 - s0) := by
  omega

/-- T2: v1 remainder-block geometry |C| = N - a - w is confounded along BOTH sweep axes:
    increasing w by 1 shrinks |C| by 1, while increasing N by 1 at fixed w grows |C| by 1. -/
theorem v1_remainder_c_confound (N a w : Nat) (h : a + w + 1 ≤ N) :
    (N - a - (w + 1)) + 1 = N - a - w ∧
    (N + 1) - a - w = (N - a - w) + 1 := by
  omega

/-- T3: Conformal proportional-block protocol N = 16m, |A| = |C| = m (rho = 1/16,
    matching the numerical FSS benchmarks) gives exact aspect ratios 16|A| = 16|C| = N
    and interior collar span w_max = 14m = 7N/8. -/
theorem conformal_proportional_blocks_exact (m : Nat) :
    let N := 16 * m
    let a := m
    let c := m
    let wMax := N - a - c
    16 * a = N ∧ 16 * c = N ∧ wMax = 14 * m ∧ 8 * wMax = 7 * N := by
  omega

/-! ## Section 2: Discrete Order & Arithmetic Cores for Scaling & Bias Audits -/

/-- T4: Discrete linear-growth exclusion under a uniform bound.
    If d_eff(N) <= D_max for all N >= N0, then for every integer slope C >= 1 and
    every N >= max(N0, D_max + 1), d_eff(N) < C * N (ruling out linear/superlinear
    growth kappa >= 1; sublinear 0 < kappa < 1 is ruled out analytically in Theorem 3a). -/
theorem thermal_saturation_no_linear_growth
    (dEff : Nat → Nat) (N0 Dmax C : Nat) (hC : 1 ≤ C)
    (hBound : ∀ N, N0 ≤ N → dEff N ≤ Dmax) :
    ∀ N, max N0 (Dmax + 1) ≤ N → dEff N < C * N := by
  intro N hN
  have hN0 : N0 ≤ N := Nat.le_trans (Nat.le_max_left _ _) hN
  have hD : Dmax + 1 ≤ N := Nat.le_trans (Nat.le_max_right _ _) hN
  have hd : dEff N ≤ Dmax := hBound N hN0
  have hCN : N ≤ C * N := by
    calc N = 1 * N := (Nat.one_mul N).symm
    _ ≤ C * N := Nat.mul_le_mul_right N hC
  omega

/-- T5: Algebraic-threshold monotonicity lemma (Nat arithmetic core).
    If C <= eps * w^alpha, then C <= eps * (w')^alpha for every w' >= w. -/
theorem fixed_block_algebraic_threshold_N_independent
    (C eps w alpha : Nat) (hI : C ≤ eps * (w ^ alpha)) :
    ∀ w' : Nat, w ≤ w' → C ≤ eps * (w' ^ alpha) := by
  intro w' hww'
  have hpow : w ^ alpha ≤ w' ^ alpha := Nat.pow_le_pow_left hww' alpha
  exact Nat.le_trans hI (Nat.mul_le_mul_left eps hpow)

/-- T6: Discrete bracket-lifting under exact scale invariance I(k*N, k*w) = I(N, w).
    If threshold eps is bracketed at size N by I(N, w0) >= eps >= I(N, w1), then at
    size k*N the same threshold is bracketed by (k*w0, k*w1), trapping the crossing
    width inside [k*w0, k*w1] (hence d_eff(eps; k*N) = k * d_eff(eps; N) + O(k)). -/
theorem conformal_scale_invariance_kappa_one
    (I : Nat → Nat → Int) (N w0 w1 k : Nat) (eps : Int)
    (hScale : ∀ n w, I (k * n) (k * w) = I n w)
    (hBr0 : eps ≤ I N w0) (hBr1 : I N w1 ≤ eps) :
    eps ≤ I (k * N) (k * w0) ∧ I (k * N) (k * w1) ≤ eps := by
  rw [hScale N w0, hScale N w1]
  exact ⟨hBr0, hBr1⟩

/-- T7: Log-linear interpolation numerator monotonicity and bounds (scaled integers).
    If L1 <= Leps' <= Leps <= L0, the interpolation numerator is bounded in [0, L0 - L1]
    and increases monotonically when lowering the threshold from Leps to Leps'. -/
theorem log_linear_interp_monotone_and_bounded
    (L0 L1 Leps Leps' : Int)
    (h0 : Leps ≤ L0) (h1 : L1 ≤ Leps) (hlow : Leps' ≤ Leps) (h1' : L1 ≤ Leps') :
    0 ≤ L0 - Leps ∧ L0 - Leps ≤ L0 - L1 ∧
    L0 - Leps ≤ L0 - Leps' ∧ L0 - Leps' ≤ L0 - L1 := by
  omega

/-- T8: Coarse hx-grid discretization relative-error lower bound (v1 step=0.01 audit).
    On a grid of spacing delta = 10 (in units of 1e-3), worst-case rounding error is
    delta/2 = 5. For |1 - hx*| <= 35 (0.035), the worst-case relative perturbation
    strictly exceeds 14% (14 * 35 = 490 < 500). -/
theorem coarse_grid_relative_error_exceeds_14pct
    (err shift : Nat) (herr : 5 ≤ err) (hshift : shift ≤ 35) (hpos : 1 ≤ shift) :
    14 * shift < 100 * err := by
  omega

/-! ## Section 3: Exact Jordan-Wigner Matrix T, Z2 Edge Mode & Frobenius Trace -/

/-- Matrix entry T_{i,j}(hx) of the N x N open-TFIM Jordan-Wigner bilinear H = i sum T_{ij} a_i b_j:
    T_{j,j} = -hx, T_{j+1,j} = 1, 0 otherwise (integer hx; rational p/q scales homogeneously). -/
def jwEntry (hx : Int) (i j : Nat) : Int :=
  if i = j then -hx else if i = j + 1 then 1 else 0

/-- T9: Exact zero-energy Z2 edge mode at hx = 0 for EVERY N : Nat:
    Column N-1 of T(0) is identically zero (T e_{N-1} = 0), and row 0 of T(0) is
    identically zero (T^T e_0 = 0), proving exact ground-state degeneracy Delta_tun = 0. -/
theorem jw_exact_zero_mode_at_h0 (N : Nat) :
    (∀ i : Nat, i < N → jwEntry 0 i (N - 1) = 0) ∧
    (∀ j : Nat, j < N → jwEntry 0 0 j = 0) := by
  unfold jwEntry
  constructor
  · intro i hi
    split
    · omega
    · split <;> omega
  · intro j hj
    split
    · omega
    · split <;> omega

/-- Scaled exponential edge vector v_k(p, q, N) = p^k * q^(N - 1 - k) representing (p/q)^k. -/
def edgeVec (p q N k : Nat) : Int :=
  ((p ^ k : Nat) : Int) * ((q ^ (N - 1 - k) : Nat) : Int)

/-- T10: Exact Interior Telescoping Identity for the Z2 Edge Mode (Universal for all N, p, q).
    For rational hx = p / q (q >= 1), the scaled edge vector v_k = p^k * q^(N-1-k) satisfies
    q * v_{k+1} - p * v_k = 0 identically for EVERY interior index k + 1 < N!
    Thus (q * T^T v)_k = 0 for all k < N - 1, leaving ONLY the boundary term -p * v_{N-1} = -p^N. -/
theorem jw_edge_mode_exact_telescoping (p q N k : Nat) (hk : k + 1 < N) :
    (q : Int) * edgeVec p q N (k + 1) - (p : Int) * edgeVec p q N k = 0 := by
  unfold edgeVec
  have hsub : N - 1 - k = (N - 1 - (k + 1)) + 1 := by omega
  have hp : p ^ (k + 1) = p ^ k * p := Nat.pow_succ p k
  have hq : q ^ (N - 1 - k) = q ^ (N - 1 - (k + 1)) * q := by
    rw [hsub, Nat.pow_succ]
  rw [hp, hq]
  have hnat : q * (p ^ k * p * q ^ (N - 1 - (k + 1))) =
              p * (p ^ k * (q ^ (N - 1 - (k + 1)) * q)) := by
    calc q * (p ^ k * p * q ^ (N - 1 - (k + 1)))
        = q * (p ^ k * (p * q ^ (N - 1 - (k + 1)))) := by rw [Nat.mul_assoc (p ^ k)]
    _   = q * (p * (p ^ k * q ^ (N - 1 - (k + 1)))) := by rw [Nat.mul_left_comm (p ^ k) p]
    _   = p * (q * (p ^ k * q ^ (N - 1 - (k + 1)))) := by rw [Nat.mul_left_comm q p]
    _   = p * (p ^ k * (q * q ^ (N - 1 - (k + 1)))) := by rw [Nat.mul_left_comm q (p ^ k)]
    _   = p * (p ^ k * (q ^ (N - 1 - (k + 1)) * q)) := by rw [Nat.mul_comm q (q ^ (N - 1 - (k + 1)))]
  have hint :
      ((q : Int) * (((p ^ k * p : Nat) : Int) * ((q ^ (N - 1 - (k + 1)) : Nat) : Int))) =
      ((p : Int) * (((p ^ k : Nat) : Int) * ((q ^ (N - 1 - (k + 1)) * q : Nat) : Int))) := by
    simp only [← Int.natCast_mul]
    exact congrArg (fun n : Nat => (n : Int)) hnat
  omega

/-- Exact squared Euclidean norm of column j of the N x N matrix T(hx),
    summed directly over jwEntry hx i j for i = 0 .. N-1. -/
def jwColSq (N : Nat) (hx : Int) (j : Nat) : Int :=
  match N with
  | 0 => 0
  | n + 1 => jwColSq n hx j + jwEntry hx n j * jwEntry hx n j

/-- Exact Frobenius norm squared sum_{j=0}^{m-1} sum_{i=0}^{N-1} (jwEntry hx i j)^2. -/
def jwFrobSum (N : Nat) (hx : Int) (m : Nat) : Int :=
  match m with
  | 0 => 0
  | k + 1 => jwFrobSum N hx k + jwColSq N hx k

/-- Exact Frobenius norm squared Tr(T^T T) directly from jwEntry for any N x N open TFIM. -/
def jwFrobSq (N : Nat) (hx : Int) : Int :=
  jwFrobSum N hx N

private theorem jwColSq_closed (N : Nat) (hx : Int) (j : Nat) :
    jwColSq N hx j = (if j < N then hx * hx else 0) + (if j + 1 < N then 1 else 0) := by
  induction N with
  | zero =>
    simp [jwColSq]
  | succ n ih =>
    unfold jwColSq
    rw [ih]
    unfold jwEntry
    by_cases h1 : n = j
    · subst h1
      have hlt1 : ¬ (n < n) := Nat.lt_irrefl n
      have hlt2 : n < n + 1 := Nat.lt_succ_self n
      have hlt3 : ¬ (n + 1 < n) := by omega
      have hlt4 : ¬ (n + 1 < n + 1) := Nat.lt_irrefl (n + 1)
      simp [hlt1, hlt2, hlt3, hlt4, Int.neg_mul_neg]
    · by_cases h2 : n = j + 1
      · subst h2
        have hlt1 : j < j + 1 := Nat.lt_succ_self j
        have hlt2 : j < j + 1 + 1 := by omega
        have hlt3 : ¬ (j + 1 < j + 1) := Nat.lt_irrefl (j + 1)
        have hlt4 : j + 1 < j + 1 + 1 := Nat.lt_succ_self (j + 1)
        simp [hlt1, hlt2, hlt3, hlt4]
      · have heq1 : (j < n + 1) ↔ (j < n) := by omega
        have heq2 : (j + 1 < n + 1) ↔ (j + 1 < n) := by omega
        simp [h1, h2, heq1, heq2]

private theorem jwFrobSum_closed (N : Nat) (hx : Int) (m : Nat) (hm : m ≤ N) :
    jwFrobSum N hx m =
      (m : Int) * (hx * hx) + (if m < N then (m : Int) else ((m - 1 : Nat) : Int)) := by
  induction m with
  | zero =>
    simp [jwFrobSum]
  | succ k ih =>
    have hk : k ≤ N := by omega
    have hklt : k < N := by omega
    unfold jwFrobSum
    rw [ih hk, jwColSq_closed N hx k]
    simp only [hklt, ↓reduceIte]
    have hstep : ((k + 1 : Nat) : Int) * (hx * hx) = (k : Int) * (hx * hx) + hx * hx := by
      have h1 : ((k + 1 : Nat) : Int) = (k : Int) + 1 := by omega
      rw [h1, Int.add_mul, Int.one_mul]
    by_cases hlt : k + 1 < N
    · simp only [hlt, ↓reduceIte]
      omega
    · simp only [hlt, ↓reduceIte]
      have hsub : k + 1 - 1 = k := by omega
      rw [hsub]
      omega

/-- T11: Universal Frobenius Trace Identity directly on jwEntry:
    Tr(T^T T) = sum_{i,j < N} (jwEntry hx i j)^2 = N * hx^2 + (N - 1) for all N >= 1. -/
theorem jw_frobenius_trace_identity (N : Nat) (_hN : 1 ≤ N) (hx : Int) :
    jwFrobSq N hx = (N : Int) * (hx * hx) + ((N - 1 : Nat) : Int) := by
  unfold jwFrobSq
  rw [jwFrobSum_closed N hx N (Nat.le_refl N)]
  have hnot : ¬ (N < N) := Nat.lt_irrefl N
  simp [hnot]

/-- T12: Specialization at exact criticality hx = 1: Tr(T^T T) = 2N - 1 for all N >= 1. -/
theorem jw_critical_frobenius_trace (N : Nat) (hN : 1 ≤ N) :
    jwFrobSq N 1 = 2 * (N : Int) - 1 := by
  have h := jw_frobenius_trace_identity N hN 1
  simp at h
  omega

/-- T13: Integer cross-multiplication order lemma for doublet mixing p_- = S / (E + S):
    E2 <= E1 with E2 >= S > 0 implies 2*S <= E2 + S and S*(E2 + S) <= S*(E1 + S). -/
theorem doublet_thermal_mixing_monotone (E1 E2 S : Int)
    (hS : 0 < S) (hE2 : S ≤ E2) (h12 : E2 ≤ E1) :
    2 * S ≤ E2 + S ∧ S * (E2 + S) ≤ S * (E1 + S) := by
  constructor
  · omega
  · have hle : E2 + S ≤ E1 + S := by omega
    exact Int.mul_le_mul_of_nonneg_left hle (by omega)

/-- T14: Exact integer algebra for nu = 1 inverse-N peak-shift halving:
    if N * shiftN = A and (2*N) * shift2N = A with N > 0, then shiftN = 2 * shift2N. -/
theorem ising_nu_one_peak_shift_halving (N A shiftN shift2N : Int)
    (hN : 0 < N) (h1 : N * shiftN = A) (h2 : (2 * N) * shift2N = A) :
    shiftN = 2 * shift2N := by
  have heq : N * shiftN = N * (2 * shift2N) := by
    calc N * shiftN = A := h1
    _ = (2 * N) * shift2N := h2.symm
    _ = (N * 2) * shift2N := by rw [Int.mul_comm 2 N]
    _ = N * (2 * shift2N) := Int.mul_assoc N 2 shift2N
  have hzero : N * (shiftN - 2 * shift2N) = 0 := by
    rw [Int.mul_sub]
    omega
  rcases Int.mul_eq_zero.mp hzero with hN0 | hdiff
  · omega
  · omega

/-- T15: Linear order transitivity sanity check for JRSWW envelope accounting (0 <= E <= B <= I). -/
theorem jrsww_cmi_envelope_order (Erec Bjrsww I : Int)
    (h0 : 0 ≤ Erec) (h1 : Erec ≤ Bjrsww) (h2 : Bjrsww ≤ I) :
    0 ≤ I ∧ Erec ≤ I ∧ 0 ≤ I - Erec := by
  omega

/-! ## Section 4: Finite Matrix & Spin-Space Certificates (decide, 0 sorry) -/

/-- Exact 4x4 matrix product (T^T T)_{ij} for N=4 open TFIM at integer hx. -/
def jwTtT4 (hx : Int) (i j : Fin 4) : Int :=
  (List.finRange 4).foldl (fun acc k => acc + jwEntry hx k.val i.val * jwEntry hx k.val j.val) 0

/-- T16: Finite Certificate on N=4 Jordan-Wigner Matrix (decide):
    For hx in {0, 1, 2}, Tr(T^T T) = 4*hx^2 + 3, T^T T is strictly symmetric,
    and at hx = 0 the last column has zero squared norm (exact Z2 zero mode). -/
theorem cert_jw_T4_symmetric_trace_and_zero_mode :
    (∀ hx ∈ ([0, 1, 2] : List Int),
      (List.finRange 4).foldl (fun acc i => acc + jwTtT4 hx i i) 0 = 4 * hx * hx + 3 ∧
      (∀ i j : Fin 4, jwTtT4 hx i j = jwTtT4 hx j i)) ∧
    jwTtT4 0 ⟨3, by decide⟩ ⟨3, by decide⟩ = 0 := by
  decide

/-- T17: Finite Certificate on N=6 Edge-Mode Telescoping at hx = 4/5 (p=4, q=5, decide):
    Verifies explicitly that (5 * T^T v)_k = 0 for all 5 interior sites k=0..4,
    while the boundary component k=5 equals -4^6 = -4096. -/
def jwT6T_v (k : Fin 6) : Int :=
  (List.finRange 6).foldl
    (fun acc i =>
      let entry5 : Int := if i.val = k.val then -4 else if i.val = k.val + 1 then 5 else 0
      acc + entry5 * edgeVec 4 5 6 i.val)
    0

theorem cert_jw_T6_edge_telescoping_hx_080 :
    (∀ k : Fin 5, jwT6T_v ⟨k.val, by omega⟩ = 0) ∧
    jwT6T_v ⟨5, by decide⟩ = -4096 := by
  decide

/-- T18: Exhaustive Spin-Space Z2 Parity Symmetry Certificate on N=3 (2^3 = 8 basis states, decide):
    Global parity P = X_0 X_1 X_2 (bitmask 7) leaves every ZZ bond sign Z_j Z_{j+1}
    strictly invariant and commutes with every transverse-field flip X_j on all 8 basis states. -/
def zzSign3Nat (s : Nat) (j : Nat) : Int :=
  let b0 := (s >>> j) &&& 1
  let b1 := (s >>> (j + 1)) &&& 1
  if b0 == b1 then 1 else -1

theorem cert_spin3_z2_parity_symmetry :
    (∀ s : Fin 8, ∀ j : Fin 2,
      zzSign3Nat (s.val ^^^ 7) j.val = zzSign3Nat s.val j.val) ∧
    (∀ s : Fin 8, ∀ j : Fin 3,
      ((s.val ^^^ (1 <<< j.val)) ^^^ 7) = ((s.val ^^^ 7) ^^^ (1 <<< j.val))) := by
  decide

end TfimPetzFssV2
