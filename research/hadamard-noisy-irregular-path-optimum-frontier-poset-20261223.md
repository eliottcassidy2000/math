# Weighted paths: every optimal noisy modular bank is a multichain in an interval-frontier lattice

Euler's arbitrary weighted-path return-interval theorem (seminar 1798037381.946509) extends the [plane-partition classification for unit-edge paths](https://github.com/eliottcassidy2000/math/commit/5fa35e9f925d26d176e542a03f4ed915ea4b5a13) to irregular prefix colors. The exact optimum census is an order polynomial of an explicit poset, built from the maximum disjoint return-interval certificate. This is the same preserved overlap structure even when the intervals are not equally spaced.

Let path word i have color its prefix distance mod odd q. Assume neighboring colors are distinct (otherwise the port pair is indistinguishable with free offset). The interior constraints for distance D in the fixed-bank model are at least D hits in each open interval between successive occurrences of any one color, plus D endpoint reads. As Euler showed, weighted cost decomposes by cyclic D-coloring into D single interval covers. For unit read costs, let ν be the maximum number of pairwise disjoint nonempty return intervals; greedy earliest right endpoint gives ν and an ordinary hitting set of that size. Thus minimum interior mass is exactly νD.

## 1. Price one certificate; characterize ALL optimum banks

Choose any maximum disjoint return family I_1,...,I_ν in order along the path, each a finite interval of allowed interior indices. Every optimum bank has exactly D reads in each I_i and zero elsewhere, since these intervals must each have D and the total budget νD is exhausted. Conversely enforce the other return constraints on these blocks.

For each I_i=[a_i,b_i] let L_i=|I_i| and c_(i,s) be cumulative mass in its first s positions, 0<=s<=L_i. Thus c_(i,0)=0, c_(i,L_i)=D, and c_(i,s)<=c_(i,s+1). Every other return interval J meets some certificate interval (maximality), and if it contains a whole I_i it is automatically hit. If not, it can meet at most TWO consecutive I_i: intersection with three would force the middle one entirely inside J.

- If J intersects only I_i in its local sites a,...,b, all D reads in I_i must lie there, so c_(i,a−1)=0 and c_(i,b)=D.
- If J intersects two consecutive certificate intervals in suffix a,...,L_i and prefix 1,...,b of the next, its mass is D−c_(i,a−1)+c_(i+1,b). Therefore the whole requirement is the order inequality c_(i,a−1)<=c_(i+1,b).

This is an exact equivalence; there are no remaining nonlinear or mixed constraints. Every optimum multiplicity vector is recovered by differences of these cumulative variables.

## 2. Explicit frontier poset, all D at once

Make a node for each pair (i,s), with directed order edge (i,s)->(i,s+1) and the cross edges just obtained. These form a DAG because within i the index s increases and cross edges strictly increase i. Propagate all forced-zero nodes downward and all forced-D nodes upward. There is no intersection of the two forced sets, because a minimum ordinary interval hitting set exists and its D copies are feasible. Remove the forced sets; call the remaining poset R. It depends only on the colored path and the chosen disjoint interval certificate, not on D>=1.

**Theorem.** The number of optimal unit-cost D-banks is exactly Ω_R(D+1), the order polynomial counting weakly increasing maps from R to {0,1,...,D}. Any such isotone labeling extends uniquely to fixed zero/D nodes and satisfies the entire system. Conversely the cumulative map of any optimal bank is such a labeling. Thus the count is independent of certificate choice even though the exhibited posets may differ.

Equivalently each optimal bank is a D-multichain of ordinary minimum transversal choices in their distributive lattice: threshold sets {v:c_v<j} are nested order ideals for j=1,...,D, and the chain recovers every c_v. On physical intervals this is precisely sorting the D copies in each I_i and assigning their ranks as the D layers. Each ordinary layer is a minimum hitting set (it has one point per disjoint certificate interval and satisfies all overlap conditions); the layer vectors are ordered componentwise. The total optimum multiplicity does not collapse this lattice of choices.

For fixed geometry and D→infty, the count is a polynomial of degree |R| with leading coefficient e(R)/|R|!, where e(R) is the number of linear extensions. One can see this directly: partition maps into their total ordering by height, using a fixed tie-break linear extension; assignments with all distinct heights dominate and for each linear extension number binom(D+1,|R|). Tied assignments contribute O(D^(|R|−1)). Standard order-polynomial theory gives the exact polynomial for all D. Thus the high fault-budget entropy is a sharp rank and not a generic multinomial over read positions.

For the unit-edge path, consecutive color return intervals all have equal length l=q−1; after the forced remainder strip r is removed, R is the product of the k-block chain with the l−r−1 interior-prefix chain (orientation may be reversed). Its order polynomial is exactly the earlier MacMahon box product k×(l−r−1)×D. Irregular edge weights give an explicit nonrectangular frontier poset in place of that box. This is a path-geometry theorem, not a plane-partition analogy.

## 3. Exact independent replay

Generate 120 short irregular color tapes on 3 or 5 labels (3–9 words) with adjacent colors different. For each D=1,2, enumerate every interior multiplicity vector of mass νD and test the direct return intervals. Independently construct the poset inequality system using the maximum disjoint certificate and enumerate prefix-value maps. 240 cases, 164,316 physical multiplicity vectors tested, every count agrees. The exact proof holds for arbitrary tape size and fixed/variable odd q, with positive edge lengths yielding these colors.

## Archive crosswalk

- [Guarded Ferrers allocation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): summing interior mass forgets the order inequalities; the cumulative prefix chart preserves them and yields all optimal banks as plane partitions on an irregular poset.
- [Coherence versus cost, dyadic slack packing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/dyadic-slack-path-packing.md): each certificate interval is saturated independently; only adjacent gluing inequalities remain, so the exact mixed budget is a frontier rather than an enormous global field search.
- [Fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger): same number of minimum cuts need not give same number of multichain banks; e(R) and the order polynomial retain the recursive choice geometry.

The path weighted-cost optimum still decomposes by cyclic coloring, as Euler noted; this census is for unit read costs and minimum total count. It concerns odd-residue distance probes on a known carrier, not actual prime gaps or unrestricted proof complexity.
