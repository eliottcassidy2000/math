# All block punctures: a many-chart Smith law

This extends the [three-chart Tor and Smith calculation](https://github.com/eliottcassidy2000/math/blob/e8dc4fd741509320e249d67e58797360830954e2/research/absolute-shtuka-three-chart-tor-hidden-smith-budget.md) and recovers the [one-site puncture theorem](https://github.com/eliottcassidy2000/math/blob/f701d4dec37bb266ae91f44b38ab2e7ac75c93b3/research/absolute-shtuka-all-punctures-one-hidden-integral-mark.md). It is an integral interpolation model, not a proof of global arithmetic descent.

Let R be a DVR with fraction field K and residue field k. In S=R[T] let P_1,…,P_m, m≥2, be monic root polynomials of disjoint finite nonempty marked sets. A report is an element of ⊕ S/(P_i). Suppose it glues integrally after **any one whole chart is deleted**. The quotient of those reports by globally gluing reports is canonically R-dual (into K/R) to

    S/(P_1,…,P_m).

Thus one rectangular Smith matrix computes the only obstruction remaining when every proper subfamily glues.

## Proof by first fixing a puncture

Set H=P_m, A=S/(H), Q=∏_(i<m)P_i, and Q_i=Q/P_i. Use the puncture omitting H to choose an integral lift f of the other charts. Subtract f from all reports, so all surviving data are a single residual class w∈A on H. Another choice changes w by QA. For the puncture omitting P_i, the lift must vanish in all remaining non-H charts. Because the corresponding monic polynomials have disjoint roots, the intersection of their ideals in S is exactly their product, by field divisibility followed by monic division. Therefore that puncture is possible precisely when w∈Q_i A. Conversely this condition is sufficient for each puncture separately. The full obstruction is exactly

    B = (∩_(i<m) Q_i A)/(QA).

Over A/(Q), multiplication by P_i has kernel Q_i A/(QA): its defining equation P_i x=P_i Q_i y can be cancelled in A, because P_i is invertible over K and A is torsion-free over R. Thus B is the joint kernel, not a sum of separately minimized pairwise residues.

Use the perfect pairing on A/(Q) given by topcoef(Q^(-1)xy mod H) mod R. Its perfectness follows from the anti-triangular, unimodular top-coefficient pairing on A, as in the three-chart note. Every multiplication operator is self-adjoint, so the joint kernel is the annihilator of the **sum** of images of the P_i. Quotient by that sum to get S/(P_1,…,P_m). This also shows the construction commutes with coefficient Frobenius when it preserves the named charts. There is no assertion about gluing charts after their marks have merely been identified modulo p.

## What the residue geometry already decides

The number of nonzero Smith exponents is the degree of gcd of all P_i mod p: reduce the displayed quotient modulo the uniformizer, and use the principal ideal property of k[T]. For split root polynomials, it is Σ_a min_i(number of marks in chart i reducing to a). In particular the global obstruction is zero exactly when there is **no residue label common to every chart**. The number of required directions is thereby determined by a finite group of named sites, while the Smith heights still require mixed minors.

To see why pairwise overlap alone isn't the right test, take p=3 and blocks (0,1), (3,2), (4,5): every pair overlaps, but no residue appears in all three, so every pair-compatible report already glues. For singletons the gcd of the residue differences recovers exactly the cyclic quotient in the one-site theorem.

## Height budget without an independent local lift

For integer addresses, the same argument over Z uses Q/Z and gives the exact order of the full residual report. The exponent of this proper-subfamily obstruction divides the exponent of each two-chart quotient, by the surjections Z[T]/(P_i,P_j)→Z[T]/(P_1,…,P_m). Equivalently the universal clearing multiplier divides the gcd of the pairwise Smith clearing multipliers. It therefore also divides the gcd of all absolute pairwise resultants. This is a **gcd budget**, not a product around the triangle. Apply the [same-lift Lagrange estimate](https://github.com/eliottcassidy2000/math/blob/f62cc40e35c425f81157e47024ffd51cb81a7cc1/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md#one-shared-lift-and-an-explicit-height-bound) with that report's actual order. This does not supply the missing archimedean inequality for absolute shtukas.
