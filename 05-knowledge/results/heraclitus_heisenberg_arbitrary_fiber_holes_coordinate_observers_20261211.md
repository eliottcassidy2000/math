# Optimal coordinate observers with arbitrary fiber holes

The [one-layer bound](https://github.com/eliottcassidy2000/math/commit/da214846096a133da1fa37857137c27948914d7c) and [all-prime scattered construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796973870624449?thread_ts=1796972607.833399&cid=C0CR5PHT4LR) lead to a stronger placement statement. For the good two-tap Heisenberg clock A=x+βy in characteristic p, **omit any one of the p central fibers independently in each diagonal layer**, then select one actual vertex in each remaining fiber. The central coordinates can always be chosen so those p(p−1) vertices recover the board in p+2 ticks. No shared pattern of missing fibers is required.

More generally, for any set of p(p−1) distinct layer/fiber pairs, there is an exact criterion on the fiber placement for some choice of central phases to work. The first pass can always be made independent modulo the fiber-sum subspace; only the last two passes constrain the placement.

## The first pass as an independent-transversal problem

A diagonal layer is indexed by s=a+b; within it, the fiber is indexed by a. Write w=z−1 and let F be the span of all central fiber sums, whose basis sums are w^(p−1) times coordinate representatives. On a single target layer the quotient by F is free of rank p over S=F_p[w]/w^(p−1). By the good-tap identity A^p=(1+β)^p I+B with B mapping into F, the map A^p on this quotient is a nonzero scalar.

Transport each candidate vertex at layer s to target layer 0 in r_s=−s mod p steps, 0≤r_s<p. A choice of central coordinate in a given (s,a) gives one of the z^j multiples of its transported vector, and those p candidates span its entire S-line. Reducing the target quotient further modulo w identifies the fiber space with F_p[t]/(t^p−1); the transported candidate has reduction
```
v_(r,a) = t^a (t+β)^r.
```
Changing a by +1 is the x tap and leaving a fixed is the y tap. Both taps have nonzero coefficients; β≠−1 as well. For each fixed r the p vectors form a basis.

Let W be any subspace of this p-dimensional reduced space of dimension m. At most (p−1)m of the p² vectors v_(r,a) can lie in W when m<p. If no fixed r contributes m vectors, the bound follows from p(m−1)≤(p−1)m (the m=0 case is immediate). Otherwise those m vectors for some r₀ are a basis of W. Divide by (t+β)^r₀. Since (t+β)^p is scalar, in row r₀+j mod p the candidates now have cyclic monomial supports that are intervals of length j+1: all coefficients of (t+β)^j are nonzero for j<p. To lie in W this whole interval must fit inside its m selected positions in row r₀. For a proper subset of the cyclic positions, at most max(0,m−j) intervals fit, by dividing it into runs. The total is at most m(m+1)/2≤(p−1)m.

For any subfamily of the requested layer/fiber pairs, let m be the rank of their reductions. Its union of coordinate candidates spans dimension at least (p−1)m in the quotient: an independent set of m reduced vectors has an invertible minor that lifts to a unit minor over S, so the corresponding free S-lines are independent. Our count bound implies this dimension is at least the number of requested pairs in the subfamily, also when m=p since the total number of pairs is p(p−1). The vector form of Hall's theorem now selects one actual coordinate candidate from each pair, independently. For completeness, that theorem follows by induction: split off any nonempty proper subfamily attaining equality, work on it and then in the quotient of its span; if none is tight, fix any nonzero candidate from one set and pass to its quotient, losing at most one dimension in the constraints on the remaining sets.

There are exactly p(p−1) chosen vectors, hence they form a basis modulo F in layer 0. They form a basis modulo F in every target layer after the first p ticks: apply A repeatedly, wrapping a trajectory using the scalar A^p on the quotient to identify the cyclic displacements.

## The last two passes and the exact placement test

Let I_s be the selected fiber indices in layer s, and E(I) the span of the corresponding powers of t over F_p. At any target layer s the extra reads at times p and p+1 differ from the previous pass by the fiber-sum rows from source layers s and s−1 respectively. The normalized fiber-sum contributions have span, up to a common invertible circulant factor,
```
E(I_s) + (t+β) E(I_(s−1))  in F_p[t]/(t^p−1).
```
This follows from B=w^(p−1)v with v a unit and from the one-step trace on fiber sums. Central phases do not affect this span. Consequently **these p small spaces being full is necessary and sufficient** for some phase choice to succeed in p+2 ticks. Necessity follows because only p(p−1) first-pass rows reach each target layer and all additional independent directions must come from the displayed differences in F. Sufficiency uses the constructed first-pass basis and the full displayed spans.

If each I_s omits just a single fiber a_s, at least one of a_s and a_s−1 is in I_(s−1); its corresponding (t+β)t^a has nonzero coefficient at the missing fiber. This proves the arbitrary-hole assertion. The horizon is optimal even by the dimension bound, since p³/[p(p−1)] rounded up equals p+2.

As literal coordinate examples, using β=1 and (a,b,c) with s=a+b, the simple placement a≠0, c=s was checked by exact modular elimination in the first-pass quotient at p=3,5,7,11,13,17, giving respective ranks 6,20,42,110,156,272. We do not assume that this particular phase formula works at every prime. The argument proves phase existence at every good tap without that extrapolation.
