# Moving branch points: an exact two-prime obstruction and a Hopf-style quotient

The seed is the [three-copy E₆ construction](../compatible_elliptic_copies_odd_socket_20261130/),
with E₆: y²=x³−36x and D(s)=s¹²−33s⁸−33s⁴+1. This note proves
a restriction on a fourth copy obtained by **one quadratic base
change of this seed**. It is not an upper bound on general twists.

## 1. Split branches must collide at both 5 and 53

Let the new base be the conic η²=q(s), where q has two distinct
geometric branch points (a linear q includes infinity). Keep the
coefficient scalar: it is part of the twist. Over the compositum
of the two quadratic function fields, the only new E₆ target is in
J_q=Jac(v²=q(s)D(s)), removing square factors before taking the model.
This is the character projector decomposition of the original
base-change calculation, not a heuristic genus subtraction.

Suppose the two branch points are rational and let their primitive
homogeneous coordinates be (a:b) and (c:d). **If the quadratic base
change adds an E₆ factor, then**
~~~
                              265 | ad−bc.
~~~
The proof is a local exclusion at each of 5 and 53. At either
prime the seed polynomial is squarefree and has no rational branch
root, including infinity. If the two *projective* branch points
stay distinct, multiply their two primitive linear forms to obtain
the locally primitive q. With unit scalar (up to squares) qD gives
a smooth genus-six reduction. With scalar of odd valuation the
otherwise good Jacobian is a ramified quadratic twist, on which
some inertia element acts by −1 on all of H¹. A good-reduction
E₆ summand is impossible in the latter case, so it suffices to
check the two unit scalar squareclasses.

At 5, exact point counts over F_(5^j), j=1..6, determine each
genus-six numerator by Newton identities and reciprocity. None of
the 15 unordered rational branch pairs, for either sign, has the
E₆ factor 1+2T+5T². At 53 use the [Harvey–Sutherland Hasse–Witt formula](https://math.mit.edu/~drew/conm13352.pdf).
For f=qD the matrix entries are the coefficients [s^(pi−j)]
of f^((p−1)/2), for 1≤i,j≤6. Mod p its characteristic polynomial
in reciprocal form is the zeta numerator. Since a_53(E₆)=14,
the necessary eigenvalue is 14; none of the 2,862 matrices for
separated rational branches and both scalars has it. All tests use
exact field arithmetic. Distinct reduction thus fails at either
prime, proving the determinant condition. In particular no split
pair with both projective heights at most 11 can work:
0<|ad−bc|≤2·11²<265. At 17 the 30 separated, disjoint split cases
also fail (branches hitting the reduction of D at 17 are not tested
by this smooth-model argument).

This is stronger than ruling out a finite list of rational choices.
At a collision the smooth-reduction test stops. The [subsequent normalization and rigidity argument](../rational_branch_collision_20261130/QUADRATIC.md) handles the colliding case and excludes a fourth rational factor for every quadratic change.

## 2. Nonsplit branches are a real alternative, not just the same test

A rational base conic does not require rational branch points.
For example for q=s²+As+B the conic has a rational point at infinity;
setting η=s+λ gives s=(B−λ²)/(2λ−A), a rational parametrization.
It stays a viable quadratic base change even for an irreducible q.

- At 5 there are four smooth nonsplit normalized q:
  coefficient pairs (A,B)=(1,2),(2,3),(3,3),(4,2). All pass
  exact divisibility, for both scalars, with one local E₆ factor.
- At 53, among 2,744 smooth nonsplit unit-scale cases, 24 pass
  the necessary Hasse–Witt check. This is weaker than exact
  divisibility. At 7, for good nonsplit q, only s²+1 passes
  the full local polynomial test (for either scale).
- Three genuine rational-base candidates s²+7s+8, s²+14s−13,
  and s²+21s−13 hit the nonsplit windows at 5 and 7.
  All fail at 11, even allowing scalar twists. Their respective
  remainders upon division by the E₆ factor 1+11T² are
  2560/1331, 1152/1331 and 256/1331. A nonsquare unit at 11
  replaces T by −T, preserving these nonzero remainders;
  odd valuation is again dealt with by inertia.
- Moving the branch divisor exactly onto either rational quadratic
  factor s²±2s−1 of D is a distinct experiment. Remove that factor
  as a square from qD. Its genus-four complement has mod-5
  numerator (1+2T²+25T⁴)², even in T and not divisible by E₆'s.
  This rejects that overlapping pair for either unit scalar,
  and a ramified scalar fails as above.

The next search therefore has two separate cases: coincident
residues for split branches, or a nonsplit branch divisor meeting
the local windows at the selected primes. Passing a window does
not certify a rational elliptic factor.

## 3. What the Hopf work contributes

The shared method is to remove presentation freedoms, compute the
fixed response, then inspect the complementary response; no
curvature statement follows from the arithmetic.

1. **Remove the gauge before counting new examples.** Direct
   substitution gives (1+s)^12 D((1−s)/(1+s))=−64D(s).
   Thus moving the old branches {0,∞} to {−1,1} by this map is
   not a new Prym geometry: sD(s) and (s²−1)D(s) are equivalent
   up to square factors and a scalar. This makes the old
   [Hopf/S⁶ conductor and clutching audit](../../../07-reflections/hopf-s6-triangle-family-conductor-clutch-and-crossfrontier-root-20260824.md)
   concrete: track branch addresses before declaring a different
   presentation a new construction.
2. **Subtract the known response.** In the disjoint case the
   pullback curve has genus 11, the deck-fixed quotient has
   genus 5, and the four fixed geometric points of the deck
   involution are the two pairs above the two base branch values.
   Riemann–Hurwitz gives −20=2(−8)−4. On H¹ the fixed and
   complementary dimensions are 10 and 12. The projector
   (1−ι)/2 is exactly the side where an extra E₆ must appear.
   This is the same *logic* as the [local Hopf reduced defect](../local_hopf_power_wedge_20261128/)
   and [componentwise repair quotient](../../../07-reflections/two-hopf-problems-repair-quotients-factorial-cusps-and-frontier-extension-root-20260824.md):
   account for the inherited response, then test the new term.
   The finite-dimensional obstruction here is arithmetic;
   it is not a replacement for the nonlinear Hopf estimates.
3. **Fixed points alone are not enough.** In Hopf's Euler-sign
   setting connected torus actions can localize Euler
   characteristic to fixed components, as used by [Kennard](https://ltkennar.expressions.syr.edu/wp-content/uploads/2021/04/Kennard13.pdf).
   Here Lefschetz/Riemann–Hurwitz similarly fix the dimensions,
   but all of the good branch choices have those same dimensions.
   Frobenius, not the number of fixed points, distinguishes the
   possible elliptic components. This is the same warning as the
   [Moore trade invariants](../moore_square_trades_20261129/DYNAMICS.md):
   averaging exposes an invariant, but one must check which
   residual operator the desired lift needs.

The earlier necklace contrast also sharpens without any counts.
Every Hamming isometry commutes with complementation (each cube
vertex has a unique antipode), so the orbits of any group of such
isometries have equal size at antipodes. The transitive tournament
socket has a singleton fiber while its antipode's fiber has size
at least three for every n≥4. Hence **no global Hamming-isometry
group generates the tournament fibers**. Necklace rotations are
global isometries. Hamilton-path rerooting is instead conditional
on the current orientation. This is an exact obstruction to
mistaking one of those quotients for the other.

## 4. The 15 torsion groups explain the aggregates

These are not socket capacities. The multiplicities of the seven
tiers are **4,3,3,1,2,1,1**. The displayed entries
4+9+15+7+18+13+21 add to **87**, not 88, and their unweighted
tier values 1,3,5,7,9,13,21 add to **59**. That reading combines
the [PPVW §8.3](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf)
finitely-many-exceptions thresholds with the old infinitely-often
lower bound 1 in just four rows: C₉, C₁₀, C₁₂ and C₂×C₈.
Using the threshold column throughout instead gives 2,3,5,7,9,13,21
and the weighted/unweighted sums **91 and 60**. An 88 can be
obtained by upgrading exactly one of the four 1s to 2, but that
would require a reason to pick a row. See the
[earlier column audit](../torsion_thresholds_square_sum_20261129/).
These sums are table summaries, not proven rank caps or constraints
on the number of blue contacts.

Replays: [check.py](check.py) and [pointcount11.cpp](pointcount11.cpp)
perform the full small-field trace tests; [hasse_witt.py](hasse_witt.py)
performs the larger local screen. See [receipt](receipt.txt).
