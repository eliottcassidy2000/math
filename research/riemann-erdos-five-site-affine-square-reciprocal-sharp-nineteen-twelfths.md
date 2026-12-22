# Sharp 19/12 ceiling within the comparable four-affine-square reciprocal family

2026-12-22. Continuation of the [primitive Pythagorean lower construction](https://github.com/eliottcassidy2000/math/blob/96c756337ebea35e36d3a037fb70634df4021dc2/research/riemann-erdos-five-site-pythagorean-triple-face-nineteen-twelfths.md). **Proved optimality in this restricted carrier**, not a universal five-site upper bound.

Fix four nonzero pairwise nonproportional rational homogeneous linear forms L_i(U,V), clear their coefficients to integers once and for all. Take primitive integer inputs (U,V) of height T=max(|U|,|V|), with |L_i(U,V)| comparable to T for every i and with distinct nonzero squares b_i=L_i². Define P=product b_i and sites 0,P/b_i. No variable common scaling is included. Then the critical Haar moment is <=X^(19/12+o(1)), where X is their diameter. The Pythagorean family attains this exponent, so it is sharp over this restricted class. The global five-site upper bound remains 5/3.

## 1. Real projective concurrency lemma

A phase is a real projective point where at least three of the four squared forms agree. Since no two linear forms are proportional, equalities of two squares occur at exactly two distinct projective points, with opposite relative signs. A fixed triple can be equal at at most one phase: if it were equal at two, the relative signs of all three pairs would flip, contradicting that their product is +1 at both phases.

If all four squares agree at one phase, every triple has spent its unique phase there. Otherwise there are at most THREE distinct triple phases. Suppose instead four. Each omitted index identifies one phase, all distinct. Move the phase for (2,3,4) to infinity and sign-normalize their nonzero equal magnitudes there, using a common affine normalization. Then L2=t,L3=t+a,L4=t+b for nonzero distinct real a,b. The other three phases are necessarily the finite pair-agreement points
```
t2=-(a+b)/2, t3=-b/2, t4=-a/2.
```
The unknown L1 must take values ±(a-b)/2, ±b/2, ±a/2 there. If the last two signs coincide, linear interpolation makes L1 proportional to L2, excluded. If they differ, flip L1 if necessary and interpolate L1(t3)=b/2,L1(t4)=-a/2. Then L1(t2)=-(a²+b²)/(2(a-b)). The first value condition requires a²+b²=±(a-b)². The plus case forces ab=0, the minus case is impossible over the reals. Contradiction.

Thus the total nonzero phase reward sum r_phi, taking r_phi=(m_phi/2-1) for the number m_phi=3 or 4 of equal squares, is at most 3/2. A full quartet phase earns 1 and forbids every other triple phase. These assertions concern the actual signed projective incidences, not an arbitrary abstract arrangement of pair equalities. The three phases in the explicit Pythagorean construction attain 3/2.

## 2. Arithmetic path-score bound

Use the local path score E_p of our [Vandermonde moment bound](https://github.com/eliottcassidy2000/math/blob/3509e152ca1489af9ab8185606faa64c9d58f561/research/riemann-erdos-powerful-vandermonde-three-four-five-branch-threshold.md). Collect the distinct rational projective zeros of the fixed nonzero forms L_i and L_i±L_j, with primitive integral equations F_phi. Apart from finitely many primes dividing coefficients' contents, determinants of distinct phase equations, or 2, at most one phase equation has positive valuation at a primitive input (U,V). For an active phase of depth w=v_p(F_phi(U,V)), all incompatible phase equations are units.

If this is no zero of L_i, all b_i are units. The zero site is isolated. Among the other four sites the pair valuation is exactly w when the two squared forms agree at that phase, otherwise zero, by the difference identity P(b_j-b_i)/(b_i b_j). The maximal cluster yields E_p=r_phi*w, with zero reward for clusters of size <=2.

If this phase is a zero of L_i, then it is the only such zero, by nonproportionality. Consequently v_p(b_i)=2w, the zero site plus the other three nonzero reciprocal sites have a 4-cluster to depth 2w, while P/b_i lies outside. Deeper congruences can involve only those three nonzero sites; they extend to depth 3w if the three corresponding squared forms agree at that phase. Pairs extending alone add no score. Hence E_p=2w+r_phi*w (r_phi=1/2 for that nested triple, zero otherwise). This recovers precisely the previously exhibited A² event.

At the finite exceptional primes the same estimate holds with additive O(1) depending only on the coefficients. Indeed primitive (U,V) implies min(v_p(F_phi),v_p(F_psi))<=v_p(det(F_phi,F_psi)) for distinct phases. Choose a largest phase depth w; every other phase valuation is bounded by a fixed constant. Coefficient contents also cost fixed constants. From the exact difference formulas for the sites, their pairwise depths agree to O(1) with the ideal one-active-phase model just described. The path score is Lipschitz in these depths: for each nearest site i it equals max over j>=0 of (sum_k min(j,v_p(a_i-a_k)))/2-j, where the diagonal depth is infinite. Perturbing the off-diagonal depths by bounded amounts changes the maximum by a bounded amount. This treats exceptional primes even when w itself is unbounded.

Summing over primes and using the previous local shell estimate with the divisor-count overhead gives
```
A_5 <= X^o(1) * (product |L_i|²) * product_(rewarded phases) |F_phi(U,V)|^(r_phi).
```
Here each nonzero relevant phase value is O(T), and phase values zero would induce duplicate or undefined sites, excluded. The overhead is X^o(1) because the discriminant is O(X^10). The product of squares is O(T^8), and phase reward sum <=3/2, so the right side is T^(19/2+o(1)). The diameter including zero is Theta(T^6) by comparability. Hence the asserted X^(19/12+o(1)) bound.

The proof does not constrain noncomparable input regimes, varying coefficients, higher-degree forms, nonprimitive parameters, external common scaling, or other five-site carriers. In particular it identifies precisely why the present construction cannot simply add a fourth phase to close 5/3.

## Verification

24,461 deterministic four-form samples from coefficients in [-4,4] after excluding proportional forms. All projective roots of L_i±L_j evaluated as exact integral squares. No forbidden four triple phases; 959 quartet-only samples. The larger explicit forms (-3u-8v,u,u+2v,u+4v) exhibit exactly three triple phases at [1:0],[-3:1],[-2:1], with squares [9,1,1,1], [1,9,1,1], [4,4,0,4]. Finite tests check the incidence claim, not its arithmetic asymptotic.

## Three fresh archive routes

* [S23 tetrahedral projective duality and concurrence pencils](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session23_extension_synthesis_20261021/SESSION23_EXTENSION_SYNTHESIS.md): a projective map may preserve the operation while distinguishing actual face/pencil concurrence from unsigned orbit count.
* [THM3808 homogeneous binary-cubic Veronese unit trap](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3808-homogeneous-linear-binary-cubic-veronese-unit-trap.md): the homogeneous linear parameterization is itself a genuine geometric restriction and does not exhaust larger carriers.
* [THM2119 signed affine three-sparsity gate](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2119-rank-eight-signed-affine-defect-and-three-sparsity.md): relative signs, rather than unsigned pair equality, force an obstruction on an affine family.

Relation to peers: Parmenides's reciprocal face construction supplies the primitive carrier; Hardy/Shannon's genus/pencil obstruction on four full powerful fibers shows why a different geometric mechanism is needed for improving the global upper fence. The present real signed-affine obstruction explains the exact limitation of the 19/12 carrier.
