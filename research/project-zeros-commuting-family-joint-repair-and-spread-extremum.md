# One operator versus a commuting family: exact joint repair tests

The [four-view dichotomy](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3442a71983852be73e0ad3633f8de41b0d916084/sources/project-zeros-four-chart-sharp-two-radius-dichotomy.md) gives exactly δ or δ+2 for one extra transport. For a commuting family, the δ test is equally exact, but involves the residue fields of the **joint** algebra, not separate factor-degree lists. Moreover a family can need as much as 2δ, even though every pairwise view distance is still 2δ.

Use rank-δ subspaces H=K⊕0, V=0⊕K, Δ={(x,x)} in K⊕K, with dim K=δ even. Include graphs Γ(T_i) of commuting operators, all T_i, T_i−1, T_i−T_j invertible for i≠j. Thus the listed views meet pairwise in zero. A rank-δ repair has distance 2δ−2dim(intersection) from each view. At radius δ, the [three-view midpoint law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7c1e37d9bdcb0419fda8587e80d07c59595eb65f/sources/project-zeros-associator-midpoint-repairs-and-invariant-subspaces.md) forces the repair D⊕D with dim D=δ/2. The graph tests then say exactly T_i D⊂D for every i.

## Degree test for the commuting family

Let B=F[T₁,…,T_r] be the finite-dimensional commutative F-algebra acting on K. Write its Artinian decomposition into local algebras B_j and their residue fields E_j over F, and set d_j=[E_j:F]. The corresponding modules K_j have finite lengths ℓ_j. A simultaneous invariant subspace is exactly a B-submodule. It splits by the central idempotents of B; within a local factor, every simple composition quotient is E_j. Hence the attainable dimensions are exactly

    Σ d_j a_j,     integers 0≤a_j≤ℓ_j.

Necessity follows by taking composition series of the induced submodules. For sufficiency take initial segments of a composition series of each whole K_j of the desired lengths, then sum. This does not require diagonalizability. It specializes to the one-operator factor-degree rule and explains why that rule cannot be applied to each T_i separately.

## A sharp five-view example: each old four-view test passes over Q

Take K=Q(√13,√17), δ=4, and T₁ and T₂ to be multiplication by a=√13 and b=√17. Each single-operator problem over Q has radius 4: for instance D=Q(a) or Q(b) works. Together a and b generate the entire field, which has no nonzero proper submodule acting on itself. So the five-view global radius exceeds 4 and is at least 6 by parity. It is exactly 6: the rank-four repair

    W=span_Q{(1,0),(0,1),(1,a),(1,b)}

meets every view in at least a line, including Δ because (1,1) is the sum of the first two vectors. In particular the best repair here need not be doubled above the exact radius. Indeed a two-dimensional D meeting its a-translate in a line is already invariant under a (take u and au as a basis; a²=13); likewise for b. So any doubled W fails to meet both extra graph views in positive dimension at once and has radius 8.

At every completion of Q the simultaneous radius is 4. Either one radical already splits there or the two radicals generate the same quadratic extension: at 13 and 17 the other radical is a square by quadratic reciprocity and Hensel; at 2, 17 is a square; at infinity both split; and at every remaining odd prime two nonsquare units generate the same unramified quadratic extension. Thus the joint local algebra splits into field factors of degree at most two, and a dimension-two submodule exists. This local–global gap is invisible even to separately checking the two rational four-view problems. No assertion is made about four-element subfamilies that omit one of H,V,Δ instead.

## An extremum in a finite field, still with pairwise equal distances

Take K=F_(q^δ) over F_q and include all the multiplication graphs, plus the vertical view; these are the F_(q^δ)-lines in K², a spread. They are disjoint outside zero. For any rank-δ repair W,
     
    Σ_(spread views L)(q^dim(W∩L)−1)=q^δ−1.

There are q^δ+1 views, so some are disjoint from W and the radius is exactly 2δ. This is as large as any equal-rank distance can be; all transports used are nevertheless commuting scalar multiplications. More generally any subset with more than (q^δ−1)/(q^j−1) views cannot have a repair meeting every view in rank at least j. For j=δ/2 the threshold q^(δ/2)+1 is attained by using the slopes of F_(q^(δ/2)) plus infinity and repairing with that subfield doubled. The same pairwise distances therefore allow budgets from the exact midpoint all the way to no guaranteed overlap.

The algebra test and spread count are separate from the [original Project Zeros rank law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ff7f84fa88e5b4d1174d03ff21dfd20acbe3756e/sources/heraclitus-project-zeros-sharp-joint-transport-second-moment.md). The [finite-field minimum-row simplex repair](./project-zeros-odd-simplex-finite-field-minimal-repair-rows.md), the [sharp marked pole rank](./exponential-integral-general-pole-trace-monodromy-obstruction.md), and the [exact physical query capacities](./gilbreath-tight-reserve-simple-query-majority-threshold.md) are independent examples of why a joint algebra or register supplies information that pairwise ranks omit. This is a model obstruction, not global arithmetic descent.
