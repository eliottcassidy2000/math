# The fixed center with two splitting flanks

This distinguishes a marked recursion (one center and two doubling flanks)
from the equations that realize it. The sequence 3,5,9,17,... occurs
in stress interpolation, in marked Chebyshev preimages, and in an actual
tournament family. For a hyperelliptic curve, retaining a mark and
retaining ramification are **different** operations.

## 1. The five stress coordinates really do have a 1+2+2 reading

In the local Cartesian case of the
[Neményi atlas](../five_stress_connection_atlas_20261112/STRESS.md),
the stress components in the fixed principal directions are
f(y), g(x), with degree at most two and opposite leading
coefficients. They give five real parameters. This is a
different decomposition of the same space from four amplitude
coefficients plus one hydrostatic constant.

For d≥1 define S_d as pairs of polynomials of degrees ≤d with
opposite degree-d coefficients. The shared top coefficient is
the center. The independent lower coefficients in each
polynomial form the two flanks. For any monic quadratic q(t)
there is an exact decomposition
~~~
F(t)=F₀(q(t))+t F₁(q(t)),      deg F₀≤d, deg F₁<d
~~~
of polynomials of degree ≤2d. The basis q^j,tq^j has distinct
leading degrees, which proves existence and uniqueness by
triangular elimination. Applying it to both components gives
~~~
S_(2d) = pullback(S_d)  ⊕  { (tF₁(q(t)),tG₁(q(t))) : deg F₁,deg G₁<d }.
~~~
The lead coefficient is still shared and unchanged, and each
flank grows from d to 2d coordinates. Starting at S₁ gives
3→5→9→17→… with explicit pullbacks, even for different monic
quadratics at different stages. S₁ is an imposed linear slice,
not the full degree-one stress space. S₂ is ordinary local
Cartesian elasticity in this model. For even d>2 one can
realize S_d by the higher-order Airy condition Δ^(d/2+1)Φ=0
in the same separated coordinates; these are **polyharmonic
extensions**, not new solutions of the unchanged biharmonic law.
See [Sáenz](https://link.springer.com/article/10.1007/s00707-008-0118-3)
for the distinct broader elastic inverse problem. The recursion
here is our construction, not a historical attribution to Neményi.

## 2. A marked hyperelliptic tower, and exactly what gets lost

Take R(t)=t²−2, mark ∞, and mark two distinct a,b∈(−2,2).
Every depth-j preimage of a,b has two distinct real preimages,
while ∞ is a single marked ramified point. Thus the marked
configuration has 1+2^(j+1) distinct points. For example with
a=0,b=1 the two flanks are the real traces of primitive roots
of unity of orders 2^(j+2) and 3·2^(j+1), respectively.
This follows directly from R(z+z⁻¹)=z²+z⁻². In each flank the
degree of a point over Q is 2^j by the cyclotomic degree and
complex conjugation. Complete real splitting is therefore
not the same as complete rational splitting. For Chebyshev
background see [Grant–Tucker](https://people.math.rochester.edu/faculty/ttucker/Papers.dir/Tucker4A-1.pdf).

For the actual curves put P_j(t)=(R^j(t)−a)(R^j(t)−b), and use
~~~
L_j: y²=P_j(t),             genus 2^j−1
K_j: y²=(t+2)P_j(t),       genus 2^j.
~~~
The postcritical values of R are −2 and 2, so the displayed
polynomials are squarefree, with −2 not a root of P_j. The
two quotient maps from L_(j+1) are (t,y)↦(s,y) and
(t,y)↦(s,ty), where s=t²−2. Their differentials take
complementary signs under t↦−t, and the genera add up. Thus
~~~
Jac(L_(j+1)) ~ Jac(L_j) × Jac(K_j),
Jac(L_m) ~ ∏_(j=0)^(m−1) Jac(K_j).
~~~
The same argument applies with t²+c at a stage, giving
complement (s−c)P_j(s) after removing square factors if
necessary. This is the two-character hyperelliptic splitting;
compare [Dokchitser and coauthors, Theorem 1.5](https://doi.org/10.1112/plms.70083).

The marked recursion keeps ∞. But genuine hyperelliptic
branch divisors have even cardinality. Under pullback a
branch point contributes upstairs iff its multiplicity
times the ramification index is odd. Hence the ∞ branch
mark on an odd-degree model **disappears as ramification**
under t²−2, while staying a single mark. K_j retains ∞ as
a branch point by adding the compensating branch at −2.
This is why an odd number of marked points cannot be used
as the branch count without a correction.

**Actual E₆ test.** Take a=−13/8, b=−5/4. Then −2,a,b are
equally spaced with gap 3/8, and K₀ is E_(3/8), isomorphic
to E₆ over Q by square scaling (6/(3/8)=16).
So the first new summand really contains a copy of E₆.
The next two levels do not add one. At 5, where both
complements have good reduction, their numerators are
~~~
K₁: (1−2T+5T²)(1+4T+5T²),
K₂: 1−2T²−14T⁴−50T⁶+625T⁸.
~~~
Neither is divisible by 1+2T+5T², the E₆ polynomial. Thus
the explicit tower has exactly one compatible copy through
L₃, despite genera 1,3,7 along the way. No higher-level
exclusion and no improvement to the previous three-copy
record are claimed.

## 3. Two ways to compose the same rule beyond hyperelliptic genus

**Rational marked tree with forced prime collisions.** On [−1,1]
use the two injections ℓ_±(t)=265(t±2)/1061. Their images are
disjoint, contained in [−1,1], and omit zero. Keep 0 as a
separate mark; apply both branches to both flanks each time,
starting at ±1. This gives 1+2^(j+1) distinct rational labels.
Both maps have local slope of valuation one at 5 and 53,
and all images lie in the zero residue at both primes.
A shared prefix of j maps raises the pairwise collision
depth by exactly j at either prime; two children of the
same point under different signs differ by 4·265/1061.
This supplies a genuine real-and-local recursive family for
the [prior branch collision guards](../collatz48_branch_nemenyi_probe_20261130/),
but it is an iterated function system, not an inverse tree
of one degree-two rational map. Indeed a rational map
inverting an affine branch on infinitely many points would
equal that affine inverse identically, so could not also
invert the other branch. Nor does meeting the two collision
guards certify an E₆ factor.

**Actual tournament with the same vertex tree.** Start with a
directed triangle and retain one singleton. Replace the two
other vertices by transitive blocks of sizes a,b, oriented
around the original cycle. Double each flank by ordered
transitive substitution. Any directed cycle uses the
singleton, both flanks, and exactly one chosen increasing
list from each flank. Thus odd cycles are indexed by
nonempty subsets of each flank of matching size parity.
No two cycles are disjoint. The
[Rédei–Berge expansion](https://arxiv.org/abs/2307.05569)
therefore gives
~~~
H = 2^(a+b)−2^a−2^b+3.
~~~
At a=b=2^j this gives 3,11,227,65027,... on 3,5,9,17,...
vertices. The hidden address Q=2^(2^j) squares under one
doubling and H=(Q−1)²+2. This is one exact subspectrum,
not a general spectrum inverse. The composition shares
the marked center with the other models; it does not
share their ramification or rank operator.

Replay: [check.py](check.py) and [receipt](receipt.txt).
