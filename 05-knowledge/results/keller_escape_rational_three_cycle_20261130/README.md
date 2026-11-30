# The two escape sheets and the rational {-1,-7,5} three-cycle

**Proved:** exact cycle conjugacy on the split fibers of the third-coordinate
plane, explicit descent obstruction on nonsplit fibers, and the failure
of the cyclic relabeling to continue across the escape divisor. These
are dynamics transported onto a fiber, **not** periodic points of F.

## 1. The line in the question is one of two escaping components

Use [Alpöge's coordinate order in §3.4](https://arxiv.org/html/2608.00222#S3.SS4).
Write (A,B,C) for target coordinates. Since
F₃=x(2−3xy−x²z), the preimage of C=0 splits scheme-theoretically
into x=0 and γ=2−3xy−x²z=0 (these equations generate comaximal
ideals, since γ=2 mod x). If x=0 then
~~~
(x,y,z) = (0,B,A−4B²).
~~~
On γ=0, x is a unit. Substitution gives
~~~
F₁=(xy+1)(xy+2)/x²,     F₂=2(2xy+3)/x.
~~~
Thus the full off-axis sheet is the quadratic algebra with
Δ=B²−16A and Δx²=4, with the reconstruction formulas
~~~
y=B/4−3/(2x),       z=13/(2x²)−3B/(4x).
~~~
This is a useful labeled form of the [published fiber stratification](https://arxiv.org/html/2608.00222#A1):
the plane carries a distinguished single section plus a double cover
of Δ≠0. For (A,B)=(0,2/s), s≠0, the three points are exactly
~~~
P+ = ( s, −1/s, 5/s²)
P0 = ( 0,  2/s, −16/s²)
P− = (−s,  2/s, 8/s²).
~~~
The coefficient 5 is the z coordinate on one specific escaping
sheet, not the invariant that defines the cycle. Both outer points
escape as |s|→∞; the middle point tends to the origin.

## 2. An actual polynomial conjugacy, with its orientation marked

Adjoin δ=√Δ and suppose Δ≠0. On a geometric fiber use the coordinate
u=δx/2. Its three values are +1,0,−1. On the line from the question
take δ=B=2/s; this makes the user's point P+ read u=+1. Then
~~~
P(u)=(3u²−u−2)/2 :        +1 → 0 → −1 → +1
a=6u−1 :                   5 → −1 → −7 → 5
a⁺=(a²−29)/4
r=a/4 :                 5/4 → −1/4 → −7/4 → 5/4
r⁺=r²−29/16.
~~~
Indeed φ(u)=(6u−1)/4 satisfies φ∘P=φ²−29/16 as an identity of
polynomials, not just on three points. P is the unique degree-at-most-two
interpolant rotating the three marked values in that order. Reversing
the order is conjugation by u↦−u. Thus the centered arithmetic
progression, with its marked order, forces the familiar normalized
parameter. The same conjugacy works on every split fiber of the C=0
plane, not just along the displayed rational line. See the classical
[arithmetic of rational quadratic three-cycles](https://doi.org/10.1090/mcom/3883)
and the repo's [three-to-six lift](../arithmetic_seams_20260921_dynamics.md).

The dynamical multiplier is 35/8 by the product of the three
derivatives, independently of s. In characteristics 5 and 7
the cycle still has three distinct points but its multiplier vanishes.
The Keller derivative is a different operator: F itself sends all
three preimages to the *same* target, so cannot rotate any of them.
This keeps the marked cyclic clock separate from the Jacobian and
from the [cotangent return test](../quadratic_clock_return_20261012a.md).

## 3. Two obstructions to forgetting the mark

- **Nonsplit fiber.** If Δ is nonsquare, Galois swaps the outer
  pair and fixes the middle. Conjugation by that transposition sends
  a 3-cycle to its inverse. Thus no rational fiberwise cyclic
  permutation exists there; Q(√Δ) is exactly the field needed.
  The discriminant choice does not just change the numerical
  parametrization, it chooses the direction of time.
- **Escape divisor.** At Δ=0 there are no off-axis solutions.
  The distinguished section is closed, disjoint from the off-axis
  component, and is the only point over that locus. A rotation
  over the discriminant-split cover cannot extend regularly across
  it: restricting to A=0 would force the map interchanging the
  section with an escaping sheet to send its origin into a
  component with no point above the origin. This is failure of
  global return even though the local polynomial clock is exact.

The split three points can also be identified with the three
nonzero points of E₁[2], reusing the [2-torsion carrier](../cullen_woodall_keller_torsion_rank_20261130/).
The cyclic permutation is an automorphism of the abstract binary
plane, not an elliptic-curve automorphism of E₁ fixing its origin.
There is a further distinction at C≠0: the tangency polynomial
w³−2w²+Xw−2Y with X=BC,Y=AC² has arithmetic-progression roots
exactly on Y=X/3−8/27, away from its discriminant.
Writing w=2/3+v gives v³−d²v with d²=4/3−X.
Both outer roots have γ=d², so x=C/γ is **the same** there.
The clock still rotates *tangency* labels when split, but is no
longer read from three distinct x-coordinates. Conversely on
the open locus of distinct projected x-coordinates, the [source-x
cubic, Appendix A](https://arxiv.org/html/2608.00222#A1) has no
quadratic term and has constant term −2C. Its roots can be
an arithmetic progression only if C=0. This explains why the
physical x-label construction in the question is a boundary
phenomenon, not a general feature of a cubic fiber.

Replay: [check.py](check.py), [receipt](receipt.txt).
