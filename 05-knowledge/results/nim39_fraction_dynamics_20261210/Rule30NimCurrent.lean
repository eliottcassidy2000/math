import Std

/-!
The interaction terms of Rule 30 on a four-address Nim plane. No hypotheses on
the initial row. In particular this applies to the single live cell at zero.
The theorems are finite identities. They assert no asymptotic cancellation.
-/
namespace Rule30Nim

abbrev History := Nat → Int → Bool

def Evolves (a : History) : Prop :=
  ∀ t x, a (t+1) x = (a t (x-1) ^^ (a t x || a t (x+1)))

def span (i : Nat) : Int := ↑(2^i : Nat)

/-- Only the AND term enters at depth zero. -/
def current (a : History) : Nat → History
  | 0, t, x => a t x && a t (x+1)
  | i+1, t, x =>
    current a i (t+2^i) x ^^ current a i t (x-span i) ^^
    current a i t x ^^ current a i t (x+span i)

private theorem erase (a b : Bool) : (a ^^ (a ^^ b)) = b := by
  rw [← Bool.xor_assoc, Bool.xor_self, Bool.false_xor]

private theorem base (a b c : Bool) :
    (a ^^ (b || c)) = (a ^^ b ^^ c ^^ (b && c)) := by
  cases a <;> cases b <;> cases c <;> decide

theorem dyadic {a : History} (ha : Evolves a) (i t : Nat) (x : Int) :
    a (t+2^i) x =
    (a t (x-span i) ^^ a t x ^^ a t (x+span i) ^^ current a i t x) := by
  induction i generalizing t x with
  | zero =>
    simp only [current, span, Nat.pow_zero, Int.natCast_one]
    rw [ha]
    exact base _ _ _
  | succ i ih =>
    have time : t+2^(i+1) = t+2^i+2^i := by rw [Nat.pow_succ]; omega
    have space : span (i+1) = span i + span i := by
      unfold span
      rw [Nat.pow_succ]
      omega
    rw [time, ih (t+2^i) x, ih t (x-span i), ih t x, ih t (x+span i)]
    rw [current, space]
    rw [show x-span i-span i = x-(span i+span i) by omega,
        show x-span i+span i = x by omega,
        show x+span i-span i = x by omega,
        show x+span i+span i = x+(span i+span i) by omega]
    simp only [Bool.xor_assoc, Bool.xor_left_comm, Bool.xor_comm, erase]

private theorem paired (a b l r d e f g h k m n : Bool) :
    (a ^^ b ^^ (l ^^ a ^^ r ^^ m) ^^
        ((d ^^ l ^^ e ^^ h) ^^ b ^^ (f ^^ r ^^ g ^^ k) ^^ n)) =
    (d ^^ e ^^ f ^^ g ^^ h ^^ k ^^ n ^^ m) := by
  simp only [Bool.xor_left_comm, Bool.xor_comm, erase]


/-- The mixed temporal second difference at any spacetime point, including
the case when the two relevant bits of time have been cleared. -/
theorem plane {a : History} (ha : Evolves a) (i j t : Nat) (x : Int) :
    (a t x ^^ a (t+2^i) x ^^ a (t+2^j) x ^^ a (t+2^i+2^j) x) =
    (a t (x-span j-span i) ^^ a t (x-span j+span i) ^^
     a t (x+span j-span i) ^^ a t (x+span j+span i) ^^
     current a i t (x-span j) ^^ current a i t (x+span j) ^^
     current a j (t+2^i) x ^^ current a j t x) := by
  rw [dyadic ha j (t+2^i) x, dyadic ha j t x,
      dyadic ha i t (x-span j), dyadic ha i t (x+span j)]
  exact paired _ _ _ _ _ _ _ _ _ _ _ _

end Rule30Nim

#print axioms Rule30Nim.dyadic
#print axioms Rule30Nim.plane

