# The nearest octavic addresses on an odd pole tower detect the golden field

The [one-odd-prime density theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b7d2dd1c6f9a6338d25fd08025dc0170e7836030/sources/octavic-one-odd-prime-adic-grid-exact-height-20261216.md) shows that fixing a denominator prime does not turn near extremality into an upper height bound. At each *fixed level* of that tower, there is nevertheless a sharp nearest-address problem. Over totally real fields it is an asymmetric shortest-vector problem in one marked integer lattice. Among real quadratic fields the unique exception to the rational choice of numerator is **Q(sqrt(5))**, where the golden unit squared wins.

Fix a totally real number field K of degree d, an odd rational prime ell, and q=ell^n. Require beta to be a unit at every dyadic place, integral away from ell, and to have the exact normalized valuation of 1/q at every prime above ell. The conditions on the displacement numerator gamma=q(beta+1) are exactly
```
gamma ∈ O_K,  gamma unit above ell,  gamma−1 unit above 2.
```
Indeed the exact pole means gamma is a unit at the same place (q is nonunit there), and q≡1 mod every dyadic prime. These are the same admissible numerators at all levels.

Let C_R be the [sharp real octavic endpoint](https://github.com/eliottcassidy2000/absolute-shtuka/blob/608f5155ce3a14f8b14f7edaf93caace56ac57af/sources/gauss-octavic-totally-real-beta-exact-upper-and-stability.md). For a real argument t close to zero define g(t)=log C_R minus the real local ratio's logarithm at beta=−1+t. With
```
R0=(sqrt(2)+sqrt(22))/2,
a=2/[sqrt(22) sqrt(R0²−4)] in (1/6,1/5),
g(t)=a max(t,0)+(1−a) max(−t,0)+O(t²).
```
Let M(K,ell) be the minimum over admissible gamma of
```
(1/d) Σ_sigma [a max(sigma gamma,0)+(1−a) max(−sigma gamma,0)].
```
Then the closest global gap at exact level q is
```
min_beta [log C_R − (H−h(beta))] = M(K,ell)/q + O_K(q^(−2)).
```
All sufficiently large levels use numerators from the finite minimizer set for M(K,ell). The condition gamma=2 is always allowed, so M≤2a; integrality and AM–GM also give M≥a.

**Why this reduces exactly to finitely many numerators.** The dyadic and odd contributions to the offset vanish under the imposed conditions. The competitor gamma=2 gives a gap O(q⁻¹). The uniform real lower loss g(t)≥min(1,|t|)/6 from the cited endpoint proof therefore bounds every embedding of gamma for any optimizer or any competitor in that small gap window, independently of q. Bounded subsets contain only finitely many points of the Minkowski integer lattice. The indicated piecewise Taylor expansion is uniform on that fixed finite set after scaling by 1/q. Positive separation between its distinct leading costs proves the claim, including attainment of the minimum for sufficiently large q. Here h(beta)=log q+O(q⁻¹), so the constant also describes the gap in units of e^(−h(beta)). This neither estimates the generic address height nor replaces a common-exponent argument.

## Sharp choices over Q and every real quadratic field

**Q.** The admissible integers gamma are even and coprime to ell. The smallest positive one, gamma=2, wins: negative magnitudes cost 1−a>a. Thus M(Q,ell)=2a and beta=−1+2/q is eventually the unique closest address.

**Any real quadratic K.** A mixed-sign numerator with real magnitudes x,y has xy≥1 by integrality of the norm. Its averaged cost is at least sqrt(a(1−a))>2a, the strict inequality following from a<1/5. A doubly negative numerator costs at least 1−a>2a. Thus a minimizer is totally positive, and its cost is a times half its positive integer trace. Trace two forces gamma=1, which fails the dyadic condition, by the arithmetic-geometric mean and integral nonzero norm. Trace three gives only the true quadratic possibilities
```
gamma=(3±sqrt(5))/2
```
because the integral norm is 1 or 2, and norm 2 gives only rational roots. These two units and their differences from 1 are units at the required primes. Hence for K=Q(sqrt(5)) the exact leading constant is (3/2)a. For every sufficiently large n the two conjugate addresses beta=−1+(3±sqrt(5))/(2q) are the only minimizers and have the same gap.

In every other real quadratic field the least trace is four, since gamma=2 is available. A genuinely quadratic trace-four numerator can only be 2±sqrt(3) (norm 1) or 2±sqrt(2) (norm 2), by inspecting the integral norms 1,2,3,4. The former is disallowed since the norm of gamma−1 is −2. The latter is admissible, but loses the tie to gamma=2: g(t) is strictly convex for small t>0. In fact its derivative there is 2/[sqrt(22−4t) sqrt(R(−1+t)²−4)], with both denominator factors strictly decreasing. Jensen's inequality applied to the two scaled conjugates gives strictly larger gap than their mean, 2/q. So outside Q(sqrt(5)) the unique eventual minimizer is beta=−1+2/q with leading constant 2a.

The golden effect here is a trace constraint on the **same dyadic-unit numerator lattice**. It reduces the best leading gap constant by exactly one quarter. It is not a numerological use of the golden eigenvalue, and the comparison tuples may live in an extension even when beta is quadratic.

## Related archive moves

- [Golden quintic ramified transport](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/golden_quintic_ramified_transport_20261209/README.md): the golden field only becomes relevant after imposing the specific integral comparison. Here the exact trace and dyadic units pick its golden square, while the apparently plausible sqrt(3) numerator fails at two.
- [Near-Teichmüller coherent errors](https://github.com/eliottcassidy2000/math/blob/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/research/hermite-near-teichmuller-all-short-jets-and-structured-errors.md): keep the marked correction on every coordinate through its first nonzero term. Here the signed slopes differ, so replacing the quadratic frame by only a bound on the ordinary norm would miss the equality cases.
- [Centered two-track comparison](https://github.com/eliottcassidy2000/math/blob/c2748327a33beb7870a913027506ab1356a200a3/research/fermat-centered-rail-comparison-curve-five-elliptic-factors.md): hold the common comparison address across several evaluations. The conjugate pair criterion here is one integer numerator, not two independently closest real approximants.
