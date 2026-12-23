# Marked integral network lifts and the exact forbidden-arc tolerance for tournament score residues

2026-12-23. Proof-level mathematical reading of [crypto-notes 000215, modulo-orientations-from-networks](https://github.com/anthropics/crypto-notes/tree/main/notes/000215-modulo-orientations-from-networks): all core sections intro, idea, intervals, rounding, odd, sharpness, zonotopes read (K6 diagram source also inspected); Lean not independently run. The source combines a least-energy lattice representative, effective-resistance spanning-tree shares, cycle rounding, and a sharp partition-capacity criterion for modular real boundaries. The following are derived marked-lift/tournament consequences, not claimed as the source's original results.

## 1. Fixed rational frame, no limiting ambiguity

The source's interval theorem says that for a graph with per-edge compact intervals I_e of lengths s_e, every sum-zero real boundary is attained modulo 1 if and only if every vertex partition P has sum of lengths across its cuts >=|P|−1. Its sufficiency proof uses a limit of approximate electrical lifts. If the endpoints and target y lie in (1/D)Z, this can always be turned into one finitely marked rational lift with the SAME denominator D.

Take any real solution h and keep its actual boundary z=∂h∈y+Z^V. In particular Dz is integral. Apply the source's cycle-rounding lemma to Dh: round to integer edge values without changing boundary, between componentwise floor and ceiling. Both endpoints of D I_e are integers, so the resulting integer vector stays in the original scaled box. Divide by D. No additional denominators are introduced, and each marked numerator has absolute value <=D max(|I_e endpoints|).

For a general integer d×N full-rank comparison matrix B (not necessarily a graph incidence), if Bx≡y modZ^d has a real solution in a rational box, keep the actual lift z=y+k. The nonempty compact polytope Bx=z in the same box has a vertex. At a vertex the free columns are independent (otherwise perturb both ways inside the box); extend to a d×d nonsingular column submatrix, keeping all remaining coordinates at endpoints. If D clears target and endpoints, Cramer's rule gives a rational solution with denominator dividing D times the absolute determinant of THAT submatrix. Thus denominator <=D Delta, where Delta is the largest absolute full-rank minor. Height of each numerator in this frame is at most D Delta times its original coordinate bound. For graph incidence Delta=1. This is a marked finite existence lift, not merely a compatibility statement about independently chosen local reductions.

## 2. Explicit CRT with marked edge residues

Let x_e be integer edge coefficients in integer intervals [L_e,U_e], with a specified coordinate residue r_e mod P. We also prescribe ∂x≡alpha mod M. Set x=r+P w, a common named frame. Then
  w_e ∈ [ceil((L_e−r_e)/P), floor((U_e−r_e)/P)] = [a_e,b_e].
Let g=gcd(P,M), m=M/g. The necessary congruence alpha−∂r≡0 mod g must hold at each vertex; require also alpha(V)=0 mod M. If these hold, solve
  ∂w ≡ beta=(P/g)^(-1) (alpha−∂r)/g mod m
(the inverse is taken modulo m; m=1 is vacuous). If every partition satisfies
  sum_(e crossing P) (b_e−a_e) >= m (|P|−1),
then the source interval theorem applied after scaling by m gives a real w with boundary beta mod m. Its actual boundary is integral, so cycle rounding gives integer w in precisely the same intervals. Hence x has the required edge residues, target modular boundary, and the original coordinate height bounds simultaneously. The partition inequality is a sufficient certificate; we make no claim it is necessary for finite discrete residue coverage (the real-modulo-one theorem is exact, the discrete analogue has a known gap).

This is a direct finite version of keeping one marked integral lift through all local comparisons. The product residues enter as a narrower interval, so the relevant resource is the remaining cross-partition capacity, not independent local solvability.

## 3. Exact worst-case tolerance of frozen tournament arcs

Let n>=2m+2 and m>=2. Start with an arbitrary labelled tournament on n vertices. Freeze ANY chosen set of at most n−m arcs (their directions cannot be changed). Then every labelled out-degree vector modulo m with correct total binom(n,2) modulo m can be achieved by orienting the remaining edges, respecting all frozen directions. The number n−m is best possible as a worst-case universal tolerance.

Proof. Let F be the frozen edge set, G=K_n−F its remaining undirected graph. Subtract the fixed outgoing contributions from the desired residues. It suffices to orient G with prescribed out-degree residues having correct total |E(G)|.

For a partition into k nonempty parts, the fewest crossing edges in K_n occurs at k−1 singletons and one remaining part, giving (k−1)(n−k/2). Thus
  |delta_G(P)|−m(k−1) >= (k−1)(n−m−k/2)−|F|.
The concave quadratic on k∈[2,n] ends at n−m−1 and (n−1)(n/2−m); for n>=2m+2 the smaller is the first. For |F|<=n−m−1 this suffices for tau(G)>=m and hence the source's modular orientation theorem.

At |F|=n−m, every partition with k>=3 still has enough crossing edges: use concavity on [3,n]. The endpoint k=3 gives 2n−2m−3>=n−m since n−m>=m+2>=4; k=n gives (n−1)(n/2−m)>=n−1>=n−m. Only bipartitions might fail. Any bipartition with both sides size>=2 has at least 2(n−2) edges in K_n, and after removal at least n+m−4>=m. Thus the only possible deficiency is a singleton vertex v of degree m−1. In that case all n−m frozen edges are incident with v. Choose the orientation of its m−1 free edges to attain any of the m possible out-degree residues at v. Subtract these new contributions from the other vertices' targets. Their remaining graph is K_(n−1), whose strength is (n−1)/2>=m, so it realizes every remaining score residue vector by the source theorem. This closes the one-edge gap beyond the spanning-tree certificate.

For sharpness, freeze n−m+1 edges all incident to one vertex. It has only m−2 free edges, so at most m−1 attainable out-degree residues (after the fixed contribution); choose the missing residue and adjust another vertex's target to meet the total. No completion exists.

If one additionally requires the FREE orientation (not the original frozen tournament) to be strongly connected, the sharp worst-case tolerance is n−m−2: the same partition bound gives tau(G)>m below that threshold; at n−m−1 freezes a vertex can have precisely m free incident edges, so requiring free out-degree 0 mod m makes it a source or sink. This is a separate strength requirement.

The bound does not say that arbitrary exact integer scores or the exact Hamilton-path count can be controlled simultaneously. It is a full simultaneous modulo-score result with actual forbidden arcs retained, all n>=2m+2. For n=2m+1 the one-edge-short total capacity creates a distinct boundary case not covered by the sharp argument above.

## Archive links and next test

- Earlier prime-ending circulation on four residues: boundary is precisely the six-arc conserved current, not independent scalar imbalances.
- The marked golden-quintic integral comparison and CRT sign wall: a single common residue frame now has an explicit denominator/height bound; no independent branch choices are silently combined.
- The tournament two-forest cover theorem (76ede16f082bad4150ba3303bff9b158bd68361c) and Petersen/Moore spanning-tree share work: tree packing provides the exact reserve, but the final star-deficiency step is stronger than simply counting trees.
- Shannon's 213 mixed-exponent additive reserve (71e40ff17c949e2c12d3507014808158f50f1811) imposes an extra flip-count register. The new tolerance controls scores only; adding that extra register is the natural next combined theorem. The source provides a graph-lattice rounding mechanism that keeps the whole boundary exact, not the count of changed edges.

This source-derived theorem is a safe general combinatorial application of the published mathematical notes. No cryptographic attack work, no claim of absolute shtuka existence, and no unrestricted Chan–Pak proof.
