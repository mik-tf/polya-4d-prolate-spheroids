/-
  Polya4D/RegimeAssembly.lean
  Zero-Mathlib glue theorem for Polya's Dirichlet inequality on 4D prolate spheroids
  E_rho (rho = b/a in (0, 1], volume of the unit 4-ball).

  WHAT THIS FILE PROVES (and nothing more): the case split. If the six regime statements
  (P0, P1, P2, P3/P3s, P4, HF3) and the ball statement h_ball hold, then together they cover
  every (rho, lam) in (0, 1] x [0, inf), so N_D rho lam <= W lam everywhere.

  WHAT IT DOES NOT PROVE: any regime statement. In the structure below N_D, W, x_of,
  lam_start and lam_ball are free variables, not the Dirichlet counting function, the Weyl
  term, sqrt(rho) lam or the certified HF start; nothing in Lean ties them to the spheroid.
  Every cert_* field is a hypothesis. Their justification is outside Lean: the pinned C99
  certificates (checked by code/polya_4d5d_seam_verify.py) and the written proofs of
  the paper (paper.md: the prolate row counts and the 4D master inequality behind cert_hf
  and cert_hf3; written proofs, not formalized).
  The ball rho = 1 enters as the explicit hypothesis h_ball (Filonov, Levitin,
  Polterovich, Sher), not as an axiom.

  The witness concreteRatWitness4D at the end takes N_D = W = 0, so every hypothesis holds
  trivially. It shows only that the hypotheses are jointly satisfiable at the type level;
  it carries no mathematical content about spheroids.
-/
import Polya4D.OrderedField

namespace Polya4D

section Assembly

variable {R : Type} [OrderedField R]

/-- Regime hypotheses for 4D prolate spheroids, one field per certified regime. -/
structure Polya4DProlateCertificates (R : Type) [OrderedField R] where
  N_D : R → R → R        -- Dirichlet counting function N_4(lam; E_rho)
  W : R → R              -- Weyl term W_4(lam) = a b^3 lam^2 / 64 (volume normalised)
  rho_thin : R           -- 1/50
  rho_ball : R           -- 99/100
  lam_fk : R             -- P0 floor (20.36 for d = 4)
  lam_ball : R → R       -- P1 near-ball transfer ceiling on [rho_ball, 1]
  lam_start : R → R      -- per sub-strip HF start on [rho_thin, 1)
  x_of : R → R → R       -- needle coordinate x = sqrt(rho) lam
  x_cov : R              -- P2 needle stack ceiling, 3000
  x0 : R                 -- HF3 needle tail start, 2992.09 (outward)
  h_rho_order : (0 : R) < rho_thin ∧ rho_thin ≤ rho_ball ∧ rho_ball ≤ 1
  h_needle_mesh : x0 ≤ x_cov
  h_ball_overlap : ∀ rho, rho_ball ≤ rho → rho ≤ 1 → lam_start rho ≤ lam_ball rho
  -- P0: Faber-Krahn floor, all rho
  cert_fk : ∀ rho lam, (0 : R) < rho → rho ≤ 1 → (0 : R) ≤ lam → lam ≤ lam_fk → N_D rho lam ≤ W lam
  -- P2: thin needle slab stack, rho in (0, 1/50], x <= x_cov
  cert_thin_stack : ∀ rho lam, (0 : R) < rho → rho ≤ rho_thin → (0 : R) ≤ lam →
    x_of rho lam ≤ x_cov → N_D rho lam ≤ W lam
  -- HF3: thin needle tail, rho in (0, 1/50], x >= x0 (hypothesis; written proof Section 8)
  cert_hf3 : ∀ rho lam, (0 : R) < rho → rho ≤ rho_thin → (0 : R) ≤ lam →
    x0 ≤ x_of rho lam → N_D rho lam ≤ W lam
  -- P4 (with P1, P2 overlap): compact grid, rho in [1/50, 99/100], lam in [lam_fk, lam_start]
  cert_grid : ∀ rho lam, rho_thin ≤ rho → rho ≤ rho_ball → lam_fk ≤ lam →
    lam ≤ lam_start rho → N_D rho lam ≤ W lam
  -- P1: near-ball FLPS transfer, rho in [99/100, 1], lam <= lam_ball
  cert_ball : ∀ rho lam, rho_ball ≤ rho → rho ≤ 1 → (0 : R) ≤ lam →
    lam ≤ lam_ball rho → N_D rho lam ≤ W lam
  -- P3 / P3s: 992 HF sub-strips, rho in [1/50, 1), lam >= lam_start (hypothesis; written proof Section 8)
  cert_hf : ∀ rho lam, rho_thin ≤ rho → rho < 1 → lam_start rho ≤ lam → N_D rho lam ≤ W lam

/-- 4D case split: the regime hypotheses plus the ball give N_4 <= W_4 for
  every rho in (0, 1] and every lam >= 0. -/
theorem polya_4d_prolate_master_assembly (C : Polya4DProlateCertificates R)
    (h_ball : ∀ lam : R, (0 : R) ≤ lam → C.N_D 1 lam ≤ C.W lam)
    (rho lam : R) (hr0 : (0 : R) < rho) (hr1 : rho ≤ 1) (hlam : (0 : R) ≤ lam) :
    C.N_D rho lam ≤ C.W lam := by
  by_cases h1 : (1 : R) ≤ rho
  · have hrho : rho = 1 := OrderedField.le_antisymm hr1 h1
    subst hrho
    exact h_ball lam hlam
  have hr1' : rho < 1 := (OrderedField.lt_iff_le_not_le _ _).mpr ⟨hr1, h1⟩
  rcases OrderedField.le_total rho C.rho_thin with h_thin | h_ge_thin
  · -- thin needle: split on x against x0; below x0 the stack applies since x0 <= x_cov
    rcases OrderedField.le_total (C.x_of rho lam) C.x0 with hx_le | hx_ge
    · exact C.cert_thin_stack rho lam hr0 h_thin hlam
        (OrderedField.le_trans hx_le C.h_needle_mesh)
    · exact C.cert_hf3 rho lam hr0 h_thin hlam hx_ge
  · rcases OrderedField.le_total (C.lam_start rho) lam with h_hf | h_below
    · exact C.cert_hf rho lam h_ge_thin hr1' h_hf
    · rcases OrderedField.le_total rho C.rho_ball with h_mid | h_nb
      · rcases OrderedField.le_total lam C.lam_fk with h_fk | h_ge_fk
        · exact C.cert_fk rho lam hr0 hr1 hlam h_fk
        · exact C.cert_grid rho lam h_ge_thin h_mid h_ge_fk h_below
      · exact C.cert_ball rho lam h_nb hr1 hlam
          (OrderedField.le_trans h_below (C.h_ball_overlap rho h_nb hr1))

end Assembly

/-! ### Concrete ExactRat consistency witness
  Shows only that the hypotheses are jointly satisfiable at the type level; nothing more. -/

def concreteRatWitness4D : Polya4DProlateCertificates ExactRat.Q where
  N_D := fun _ _ => ExactRat.ofInt 0
  W := fun _ => ExactRat.ofInt 0
  rho_thin := ExactRat.mkQ 1 50 (by decide)
  rho_ball := ExactRat.mkQ 99 100 (by decide)
  lam_fk := ExactRat.ofInt 20
  lam_ball := fun _ => ExactRat.ofInt 5000
  lam_start := fun _ => ExactRat.ofInt 5000
  x_of := fun _ lam => lam
  x_cov := ExactRat.ofInt 3000
  x0 := ExactRat.ofInt 2993
  h_rho_order := by
    refine ⟨?_, ?_, ?_⟩
    · refine ⟨?_, ?_⟩
      · change ExactRat.leRaw ⟨0, 1, _⟩ ⟨1, 50, _⟩; unfold ExactRat.leRaw; decide
      · change ¬ ExactRat.leRaw ⟨1, 50, _⟩ ⟨0, 1, _⟩; unfold ExactRat.leRaw; decide
    · change ExactRat.leRaw ⟨1, 50, _⟩ ⟨99, 100, _⟩; unfold ExactRat.leRaw; decide
    · change ExactRat.leRaw ⟨99, 100, _⟩ ⟨1, 1, _⟩; unfold ExactRat.leRaw; decide
  h_needle_mesh := by
    change ExactRat.leRaw ⟨2993, 1, _⟩ ⟨3000, 1, _⟩; unfold ExactRat.leRaw; decide
  h_ball_overlap := fun _ _ _ => by
    change ExactRat.leRaw ⟨5000, 1, _⟩ ⟨5000, 1, _⟩; unfold ExactRat.leRaw; decide
  cert_fk := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_thin_stack := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_hf3 := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_grid := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_ball := fun _ _ _ _ _ _ => OrderedField.le_refl _
  cert_hf := fun _ _ _ _ _ => OrderedField.le_refl _

theorem concrete_rat_consistency_witness_4d (rho lam : ExactRat.Q)
    (hr0 : (0 : ExactRat.Q) < rho) (hr1 : rho ≤ 1) (hlam : (0 : ExactRat.Q) ≤ lam) :
    concreteRatWitness4D.N_D rho lam ≤ concreteRatWitness4D.W lam :=
  polya_4d_prolate_master_assembly concreteRatWitness4D
    (fun _ _ => OrderedField.le_refl _) rho lam hr0 hr1 hlam

end Polya4D
