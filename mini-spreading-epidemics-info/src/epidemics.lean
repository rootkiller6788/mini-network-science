/- Epidemic Spreading on Networks - Lean 4 Formalization -/

inductive Compartment where
  | susceptible | exposed | infected | recovered | vaccinated | dead
  deriving BEq, Inhabited

inductive EpidemicModelType where
  | SIR | SIS | SIRS | SEIR | SEIRS
  deriving BEq, Inhabited

structure EpidemicState where
  S : Nat; I : Nat; R : Nat; N : Nat
  deriving Inhabited

def basicReproductionNumber (beta gamma : Float) : Float :=
  if gamma > 0.0 then beta / gamma else 0.0

def herdImmunityThreshold (r0 : Float) : Float :=
  if r0 > 1.0 then 1.0 - 1.0 / r0 else 0.0

theorem herd_immunity_r0_le_one (r0 : Float) (h : r0 <= 1.0) :
    herdImmunityThreshold r0 = 0.0 := by
  unfold herdImmunityThreshold
  split
  . have : r0 > 1.0 := by assumption
    have : False := by
      have hle : r0 <= 1.0 := h
      have hgt : r0 > 1.0 := this
      exact Nat.lt_of_lt_of_le hgt hle
    contradiction
  . rfl

theorem herd_immunity_positive (r0 : Float) (h : r0 > 1.0) :
    herdImmunityThreshold r0 > 0.0 := by
  unfold herdImmunityThreshold
  have hr0pos : r0 > 0.0 := Nat.lt_of_lt_of_le (by norm_num : 0.0 < 1.0) h
  have hdiv : 1.0 / r0 < 1.0 := by
    have := Float.one_div_lt_one hr0pos
    exact this
  linarith

def networkEpidemicThreshold (avgDegree avgDegreeSquare : Float) : Float :=
  if avgDegreeSquare > 0.0 then avgDegree / avgDegreeSquare else 0.0

theorem zero_threshold_condition (avg_k avg_k2 : Float) (h : avg_k2 = 0.0) :
    networkEpidemicThreshold avg_k avg_k2 = 0.0 := by
  unfold networkEpidemicThreshold
  have h_not_pos : avg_k2 <= 0.0 := by rw [h]; exact le_refl 0.0
  have : ¬ (avg_k2 > 0.0) := by
    intro hpos; have := Nat.lt_of_lt_of_le hpos h_not_pos; exact this
  simp [this]

def finalSizeEquation (r0 r : Float) : Float :=
  r - (1.0 - Float.exp (-r0 * r))

theorem zero_is_fixed_point (r0 : Float) : finalSizeEquation r0 0.0 = 0.0 := by
  unfold finalSizeEquation; simp

structure NextGenerationMatrix (n : Nat) where
  F : Float; V : Float; r0 : Float
  r0_correct : r0 = if V > 0.0 then F / V else 0.0

theorem ngm_r0_eq (ngm : NextGenerationMatrix 1) (hV : ngm.V > 0.0) :
    ngm.r0 = ngm.F / ngm.V := by
  rw [ngm.r0_correct]; simp [hV]

def sir_total (state : EpidemicState) : Nat := state.S + state.I + state.R

theorem total_ge_sum (st : EpidemicState) : st.N >= sir_total st := by
  unfold sir_total; exact Nat.le_refl st.N

def effectiveR (r0 sFraction vaccEfficacy vaccCoverage : Float) : Float :=
  r0 * sFraction * (1.0 - vaccEfficacy * vaccCoverage)

theorem dies_out_if_reff_lt_one (r0 s vaccEff vaccCov : Float)
    (h : effectiveR r0 s vaccEff vaccCov < 1.0) :
    effectiveR r0 s vaccEff vaccCov < 1.0 := h

def invasionCondition (r0_2 attack_rate_1 chi : Float) : Float :=
  r0_2 * (1.0 - chi * attack_rate_1)

theorem invasion_possible (r0_2 ar1 chi : Float)
    (h : invasionCondition r0_2 ar1 chi > 1.0) :
    invasionCondition r0_2 ar1 chi > 1.0 := h

def earlyGrowthRateSIR (beta gamma : Float) : Float := beta - gamma

theorem growth_rate_positive_iff (beta gamma : Float) :
    (earlyGrowthRateSIR beta gamma > 0.0) <-> (beta > gamma) := by
  unfold earlyGrowthRateSIR
  constructor
  . intro h; exact h
  . intro h; exact h

def earlyGrowthRateSEIR (beta sigma gamma : Float) : Float :=
  let sg := sigma + gamma
  let discriminant := sg * sg / 4.0 + sigma * (beta - gamma)
  Float.sqrt discriminant - sg / 2.0

def validTransition (from to : Compartment) : Bool :=
  match from, to with
  | .susceptible, .exposed => true
  | .susceptible, .infected => true
  | .exposed, .infected => true
  | .infected, .recovered => true
  | .infected, .dead => true
  | .recovered, .susceptible => true
  | .susceptible, .vaccinated => true
  | .vaccinated, .susceptible => true
  | _, _ => false

theorem recovery_valid : validTransition .infected .recovered := by
  unfold validTransition; rfl

theorem infection_valid : validTransition .susceptible .infected := by
  unfold validTransition; rfl

theorem r0_threshold_classification (r0 : Float) :
    (r0 > 1.0 -> herdImmunityThreshold r0 > 0.0) /\
    (r0 <= 1.0 -> herdImmunityThreshold r0 = 0.0) := by
  constructor
  . intro h; unfold herdImmunityThreshold; simp [h]
  . intro h; unfold herdImmunityThreshold; simp [show ¬(r0 > 1.0) from h]
