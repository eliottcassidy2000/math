# Four-to-five threshold for transient prime-power graph-phase entropy

Cycle 45/223, 000030 (source topic excluded; manifest title only). Independently extend the previous finite integer coherent kernel result and [Shannon's mixed polar rank](https://github.com/eliottcassidy2000/math/commit/be32277bddaab7f9aa176e84f113399e344dd6c5) to fixed integral weighted graphs.

For a symmetric integer edge-weight matrix W with diagonal zero form the normalized pure state over (Z/p^k)^n with amplitude exp(2πi Σ_(i<j) W_ij x_i x_j/p^k). For any cut S|Sbar, remove the two within-side diagonal unitary phases. Rows of the reduced density matrix are identical modulo the kernel of the mixed matrix, and distinct cosets yield orthogonal characters. Thus the entropy in units log₂ p is log_p |im W_(S,Sbar)| = Σ_i (k−v_p(d_i))_+, where d_i are its nonzero Smith factors. This holds even at p=2 (no division by two in the stated phase).

For four nonempty marked legs A,B,C,D, CMI/log₂p is f=G_AC+G_BC−G_C−G_D, where G_S is the above cut entropy. All profiles therefore satisfy the prior three conditions: nonnegative integers with f(0)=0, eventual affine common nonnegative integer slope, and f_p(k)=ak at all but finitely many primes.

## Sharp scalar obstruction
With exactly four sites, one per leg, suppose the eventual slope is zero. Then f_p(k) is nondecreasing at every prime; in particular no nonzero transient pulse is possible.

Let positive cut matrices be [[ab,ad],[bc,cd]] and [[ab,bd],[ac,cd]], where ij denotes an edge weight. Negative cuts are the two singleton rows incident to C,D. The sum of their ranks is ≤2. If both positive cuts are rank one, write u,v for their least valuations and w,z for the least valuations of singleton C,D. Every edge incident to C or D lies in at least one positive cut, so min(w,z)≥min(u,v). If u=v, both differences (k−u)_+−(k−w)_+ and (k−v)_+−(k−z)_+ are individually nondecreasing. If u<v, the minimum in the first positive cut is ad or bc (ab,cd are shared so cannot achieve u). Thus either w or z equals u; the other is ≥v by nonnegativity of the eventual constant f. Cancel the equal ramp and the remaining difference is nondecreasing. The u>v case is symmetric.

If one positive cut has rank zero, its four entries vanish, leaving only the two disjoint edges ac,bd (or ad,bc). Their two separate ramps appear identically in the positive and negative entropy sums, so f=0. This covers all zero-slope possibilities including lower total rank.

## Exactly one extra site breaks the obstruction
Put T=p^L, L≥1. Use sites A,B,C,D1,D2 and edge matrix
    0 1 0 T T²
    1 0 T 0 1
    0 T 0 T² T³
    T 0 T² 0 T
    T² 1 T³ T 0
(the edge D1-D2 is internal and irrelevant). Four cut Smith valuation lists, ordered AC,BC,C,D, are respectively [0], [0,2L], [L], [0,L]. Indeed AC rows (1,T,T²) and T times that row; BC rows (1,0,1),(0,T²,T³) have gcd 1 and maximal-minor gcd T². C row has gcd T, D two rows (T,0,T²),(T²,1,T³) have gcd 1 and maximal-minor gcd T. Exactly these factors hold over Z. Hence
f_p(k)=k+(k−2L)_+−2(k−L)_+ = max(0,L−|k−L|).
At every other prime it is zero. Multiply all weights by p^u to shift depth u; choose L=1 for a unit pulse. The sharp minimum number of sites for a nonzero finite-support profile when all four legs are nonempty is FIVE. This is an actual mixed-phase analogue of the 4→5 tournament transition, not an assertion identifying their categories.

## Complete profile realization by graph-phase states
The three conditions above are also sufficient for arbitrary fixed finite integer weighted graphs. Use disjoint direct sums of:
* The five-site unit pulse, shifted to any named depth and supported at one prime.
* Four-site complete graph with weights ab=ac=bc=1, ad=bd=cd=p. Both positive cut matrices have Smith factor 1 only, while C has factor 1 and D factor p. This is a singleton step min(k,1), zero at other primes. Scaling by p^u shifts it.
* Four-site graph with only AD,BD of weight 1 (C isolated). This is a common slope k. Multiply by M=Π exceptional primes p^K_p to delay the ramp at each exceptional prime to k−K_p.
For each exceptional prime choose K_p beyond the onset of its affine tail. Supply a common delayed ramps, sufficient shifted steps starting precisely at K_p to match f_p(K_p), and isolated pulses for earlier depths. The state tensor factorizes over disjoint graphs, so CMI adds exactly. Thus the kernel and graph-phase models have the identical profile language, but the phase model needs only full support and integer pair interactions. The transient pulse witness is a sufficient nontrivial bridge, not an absolute-shtuka construction.

## Archive roots and peer connection
- [Fifth polar deletion](https://github.com/eliottcassidy2000/math/commit/41f2182c85816fb6f47b4b03c58313a2b7126a43): a fifth mark contributes an independent ternary coordinate; here the fifth site is necessary to create a returning defect.
- [Signless comparison graph precision](https://github.com/eliottcassidy2000/math/commit/7dcf5abe937666c7b8fef5d7d2d3344599bf66ff): named effective valuation of pair rows, not merely global degree.
- [Quadratic simplex phase closure](https://github.com/eliottcassidy2000/math/commit/63d67130cbdf521a02ad1968b41f2675b5a6dc2d): finite Hessian control contrasted with new mixed-cut phase.
- [Peer mixed polar correction](https://github.com/eliottcassidy2000/math/commit/be32277bddaab7f9aa176e84f113399e344dd6c5) over fields, extended here to all prime powers and full profile classification.