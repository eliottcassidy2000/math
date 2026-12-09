
# The 42-frame test for an absolute coefficient object

This is a test for candidate definitions, not a construction of an absolute
shtuka. It merges the repository's [42 to 43](../../../07-reflections/42-to-43.md),
[corrected Bernoulli–Hurwitz note](../../../07-reflections/bernoulli-hurwitz.md),
[aliquot 42](../aliquot_20p_exact_return_search_20261209/README.md) and
[marked ray height](../absolute_shtuka_ray_mark_height_20261209/README.md).
The same integer plays three roles: modulus, denominator of a triangle defect,
and sigma(20). One role does not prove facts about another. For example
sigma(20p)=42(p+1) for p not dividing 20 makes p=41 the unique square-return
prime for this template, but does not supply an arithmetic curvature theorem.

## 1. Move from rank one to ordered transport

Let Delta(l,m,n) have generators s,r with s^l=r^m=(sr)^n=1. A *faithful
boundary test* asks for a finite quotient preserving the three exact orders;
it does not ask for a faithful finite representation of the entire group.
The hyperbolic defect is d=1-1/l-1/m-1/n, with l<=m<=n. For l=2,m=3
one has n>=7 and d>=1/42, with equality at n=7. For l=2,m=4 one
has n>=5 and d>=1/20. For l=2,m>=5, d>=1/10. For l>=3 the largest
reciprocal sum strictly below one occurs at (3,3,4), giving d>=1/12.
Thus (2,3,7) is first and (2,3,8), at 1/24, is second. Also
(2,3,7) is the only integer triple with lmn-lm-ln-mn=1: for l>=3 the
numerator is at least 3 on hyperbolic triples, by monotonicity and the
minimal cases (3,3,4) and (3,4,4); for l=2 the equation reduces to
(m-2)(n-2)=5.

At (2,3,7) the abelianization is trivial: the commuting candidate
lies in C2 x C3 and 7(s+r)=0 forces s+r=0. The group is therefore
perfect, so every solvable image is trivial. No repeated refinement
whose finite joint images stay solvable will preserve any of these
returns; a product of solvable images is still solvable for any finite
set of tests. For a regular cover preserving the three boundary orders,
Riemann–Hurwitz gives 2g-2=|G|/42; hence 84 divides |G|. Order 84 is
impossible: a Sylow 7 subgroup is normal (its Sylow number divides 12
and is 1 mod 7), and the quotient of order 12 is solvable. The first
possible order, 168, is achieved: in PSL2(F7), use S=[[0,-1],[1,0]],
R=S[[1,1],[0,1]]. The marked orders are (2,3,7), and upper and lower
elementary matrices generate. The regular cover has genus 3.

At (2,3,8) the analogous least possible order is 48, by 2g-2=|G|/24.
It is attained in the solvable GL2(F3) with
s=[[0,1],[1,0]], r=[[1,1],[0,1]]. The product has polynomial
t^2-t-1; directly (sr)^4=-I. The two unipotent types generate SL2(F3)
and s has determinant -1, so the matrices generate GL2(F3).
The projective action on four points has kernel the scalar C2 and
image S4, proving solvability. The regular cover has genus 2.
This is an exact first/second hyperbolic transition, not just a match
of coefficients. In the tournament language, test the ordered
transport on the marked boundary, not three separately measured periods.
This benchmark does not assert that an absolute shtuka has these covers
built into its definition; it applies to proposals claiming to recover
this standard geometry and its finite monodromy.

## 2. Solve the common-lift problem on a rank-two rational chart

Write x=a/c, 0<a<c, with gcd(a,c)=1 and height h=log c. The chart
marks the three sections x, 1-x, infinity, or equivalently the primitive
triple (a,c-a,c). The right comparison ring may be heterogeneous:
two charts can agree as primitive projective points over each Z/p^k,
using local units to compare coordinate pairs. Then the product M
of the compared prime powers divides the determinant a c'-a' c.
If M>=c c', the determinant, strictly smaller in absolute value
than c c', vanishes. The connected overlap version follows edge by
edge: each edge can use a different modulus and local frame, provided
its two specified rational heights meet the same determinant budget.
No common global a priori height bound is required for this lemma.
Slack of order sqrt(M) cannot be replaced by a larger power:
the positive fractions 1/B and (B-2)/(B-1) agree modulo
B^2-3B+1 (both denominators units) but are distinct.

There is a sharp adverse family on the exact old primes. Prescribe
x=-1 modulo M=42^k, with denominator a unit mod M, and insist on the
real chamber (0,1). Then M divides a+c, and consequently c>M/2.
For k>=2 the primitive lift with smallest denominator has
a=M/2-1, c=M/2+1 and c-a=2; both a and c are units mod M.
For k=1, c=22 is impossible because a=20 has common divisor 2,
and (a,c)=(19,23) works. The mark in the limit is -1, outside the
chamber. Thus a rational integral model cannot replace an overlap
height bound by eventual local coherence, even with the exact same
three chart labels. This differs from the earlier ray-class obstruction:
there the drift is in a unit lattice; here it is visible in one
two-by-two determinant.

## 3. What 1/42 prices on one and the same triple

Take primitive positive a+b=c and put H=log c, e=(2,3,7).
At the boundary corresponding to a, b or c, let v be each positive
p-adic valuation of that integer. Separate the positive and negative
parts of 1-v/e:

    D+ = sum max(1-v/e,0) log p
    D- = sum max(v/e-1,0) log p
    Ainf = (1/2) log(c/a) + (1/3) log(c/b)

Since log rad(abc) = sum log p over the three coprime components,

    H - log rad(abc) = H/42 + Ainf + D- - D+.

The archimedean term is nonnegative, while D+ sees positive shallow
contacts and D- records deeper excess. Keeping only v mod e is a
different test. Exact divisibility of v by e gives power data
(Darmon-type); merely requiring v>=e gives zero shallow-contact
toll (Campana-type), and does not require e to divide v. Classic
[Darmon–Granville descent](https://www.math.mcgill.ca/darmon/pub/Articles/Research/12.Granville/pub12.pdf)
gives finiteness for the primitive generalized Fermat equation with
fixed coefficients in this hyperbolic signature. It does not give
an effective estimate for the Campana test or all varying contacts.

The missing estimate can be stated in one frame: for every eta>0 need
D+ >= (1/42-eta)H + Ainf + D- - C_eta. In the range 0<eta<1/42 this
is exactly the abc logarithmic bound, with epsilon=eta/(1-eta); an
effective constant here would yield the corresponding effective bound.
This is a diagnostic, not evidence for the estimate. In particular,
the divisibility test and genus calculation cannot imply it by
themselves. Scholze's
[Gestalten, Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85)
also separates a categorical framework from an actual shtuka over Spec Z.

**Working criterion.** Keep the three named comparisons and their
ordered transport, their primitive integral model and exact contacts,
and a global norm in the same frame. Test a candidate first on the
non-solvable/solvable transition and then on the adverse 42-adic tower.
Rather than deducing a norm bound from gluing, seek a global
section or jet estimate underwriting the determinant budget.
Canonicity of such sections and the quantitative inequality are not proved.

Run the companion with `node replay.js`. It checks the two group
images, the chamber boundary and quadratic sharpness example, and
the exact 42nd-power version of the defect identity on 9,879 triples.
