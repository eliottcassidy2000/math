# Exact Gaussian pairs can hide an ordinary join–circuit defect

This realizes the [three-flag obstruction](absolute-shtuka-three-flag-join-circuit-defect.md) in an ordinary measurable rank model **with independent standard Gaussian pair tails at every threshold**. It is not a model of all source axioms, in particular not a demonstration that its disjoint-context product or height axioms permit the defect.

Take a common rational four-space with basis e0,e1,e2,e3, and the planes
```
U1 = ⟨e0,e1⟩, U2 = ⟨e0,e2⟩, U3 = ⟨e0,e1+e2⟩.
```
Every pair intersection and the triple intersection are the line ⟨e0⟩. Every pair sum and the triple sum are the same three-space. Divide dimensions by four. The distributivity defect is therefore 1/4.

In one random fiber, take independent half-normal magnitudes H_i=|Z_i| with Z_i standard normal. The i-th decreasing threshold step at a is the full four-space below −H_i, U_i from −H_i to H_i, and zero above H_i. Take expectation of normalized fiber ranks. The boundary equalities have probability zero at every fixed a and can use either convention.

For a fixed pair and fixed magnitudes, the dimension of the intersection is the product of the individual step dimensions: this is automatic with a full space or zero, and for two middle planes it is 1/4=(1/2)^2. Independence of magnitudes now gives exactly the product Gaussian tail at every pair of thresholds. In particular the pair test corresponding to the independent covariance case of [w159699](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M17294.lean#L43-L49) is met numerically for these three pairs. Do not infer that the source's admissible path data or its stronger disjoint product are instantiated.

## Two genuine Gaussian couplings, not one shared coupling

The defect vanishes whenever one step is whole or zero. Otherwise it is 1/4. At thresholds a_i, its expected value is
```
D(a1,a2,a3) = (1/4) ∏ P(H_i > |a_i|).
```
The triangle circuit C has precisely the rank expectation obtained by choosing an odd number of positive signs uniformly for (H1,H2,H3). The rank-one row J instead has precisely the expectation from an even number of positive signs. To verify this, condition on the magnitudes: when all three steps are middle, the odd law has triple occupancy 1/4 and the even law has triple occupancy 0. Both laws have the correct one- and two-way occupancies. When any step is whole or zero, at most two signs matter and the two laws give the same report.

At zero thresholds the gap 1/4 is sharp among dimension-valued rank models with these midpoint dimensions. Indeed δ ≤ d(T)−d(U∩T)−d(V∩T)+d(U∩V∩T)=d(U∩V∩T) ≤ 1/4.

For shifts β_i and an integration threshold b, put a_i=b−β_i. The integrated discrepancy in the triple term is 1/4 times the mean length of the intersection of the intervals [β_i−H_i,β_i+H_i]. This is the same overlap formula as in the [parity height example](absolute-shtuka-gaussian-full-lower-marginals-parity-height-gap.md), but with a different conclusion: one ordinary flag apparatus forces the opposite parity laws on two distinct integer matrices, even though each matrix separately has a classical probabilistic model.

**Source consequence to test:** pair-Gaussian laws alone cannot prove that the source join-of-columns comes from one ordinary shared law on all fixed matrices. The comparison has to use a stronger hypothesis, such as a relevant iterated disjoint-product identity, or an independent argument eliminating this mixed dimension defect for the paths being glued.
