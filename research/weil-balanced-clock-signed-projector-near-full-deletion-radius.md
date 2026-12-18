# Signed projector bounds approach the full balanced-clock deletion radius

For n even, n≥10, use M=binom(n,n/2), d=(n−1)(n−2)/2, and R_n the maximum ||χ_S−Pχ_S||∞ over even cuts 4≤|S|≤n/2, where P projects to constants and pair reads on the balanced slice. The [named cut formula](https://github.com/eliottcassidy2000/math/blob/12dfe72aa75da8e830440af04a23429efebaeab9/research/weil-balanced-clock-batched-deletions-exact-cut-residual.md) evaluates R_n by a one-variable polynomial.

Write θ=kd/M, b=max(0,(d−1)/(n−2)−1), and a=(n−6)/[(n−1)(n−3)]. Every complement-closed batch of k holes is feasible with strictly positive surviving masses and optimal 1/(n−1) worst-cut leakage whenever
```
θ<1,      θ b/[d(1−θ)]<1,      θ R_n/[d(1−θ)]≤a.
```
In particular any **five** complementary pairs at n=12 and **46** at n=16 are guaranteed (up from four and thirty). As n grows a uniform guarantee reaches θ≤1−(2+o(1))/n, with the o(1) chosen nonnegative and large enough. This is a certificate radius, not a maximum feasible deletion count.

## Exact sign information in the Gram kernel

Let K(s,t)=M P_(s,t). For fixed t, stabilizer invariance and total balance imply K is in the span of 1 and (s·t)²: it is the same two-shore quadratic reduction used for the named cut residual. Its uniform mean is one, and E(s·t)²=n²/(n−1). Thus K(s,t)=1+α[(s·t)²−n²/(n−1)]. At s=t its value is dim(V) by transitive symmetry and trace, so
```
0≤α≤(d−1)(n−1)/[n²(n−2)].
```
Consequently K≥−b. This one-sided lower bound is of order −n/2, not the generic entry bound −d of order −n²/2.

## Stay positive all the way to the repair

For 0≤λ≤1 solve u(λ)=(I−λP_F)^−1 1, with u(0)=1. The norm estimate gives ||u(λ)||∞≤1/(1−θ). If any entry reached zero, at the first such λ all the others would still be nonnegative. The fixed-point equation there gives
```
u_i(λ) = 1 + λ Σ_j (P_F)_(i,j) u_j(λ)
        ≥ 1 − k b/[M(1−θ)] > 0,
```
a contradiction. Thus u(1) is positive. Extend it by zero and take density 1−(I−P)u. It vanishes on F, and outside F it is 1+Pu≥1−k b/[M(1−θ)]>0 by the same one-sided bound. Pair readings and complement symmetry are preserved. The exact higher-cut change is at most kR_n/[M(1−θ)], giving the last inequality. The argument fails if one uses the signed kernel bound before proving u has nonnegative entries; continuation avoids that circular step.

From the [exact higher-cut projection](https://github.com/eliottcassidy2000/math/blob/7e1a54dd346d3e5a5bdcb27f341844b109d87f52/research/artin-balanced-clock-batched-deletions-sharp-projector-test.md), R_n=1+O(1/n): the upper bound follows since ||Pχ||∞=O(1/n) uniformly for the larger cuts, and the reverse bound follows by evaluating any one such character. For n=12 and 16 the exact residual maxima are 40/21 and 64/39, respectively, by checking the allowed squared shore sums and the sign of the cut at each. Substitution gives the advertised counts. Finally b/d~1/n, d a~n/2, and R_n→1, so the higher-cut condition costs (2+o(1))/n while the one-sided positivity condition costs only (1+o(1))/n.

## Archive connections

- [Named higher-cut residual](https://github.com/eliottcassidy2000/abstract-structures/blob/2191128cddc734e738f1fdd2a336378e60a81c8a/abstract-concepts/balanced-clock-named-cut-residual-projection.md) handles the measured signal; the sign of this different quadratic handles positive mass.
- [Six-port Petersen dual](https://github.com/eliottcassidy2000/abstract-structures/blob/9ac0099e058607de5a394af4c4f3296c70992539/abstract-concepts/six-port-petersen-dual-named-triple-clock.md) keeps the side labels when pooling. Here the complement pair is exactly the right unit of deletion because its sign-product register is identical.
- [Fair-corner midpoint defect](https://github.com/eliottcassidy2000/abstract-structures/blob/e87db9e04a0936c43f1be9cccb142c7ad44269b5/abstract-concepts/fair-corner-clock-three-level-midpoint-defect.md) separates a normalized readout from positivity of the underlying clock; here positivity is an explicit continuation argument rather than a consequence of the pair equations.

No arithmetic divisor result is implied.
