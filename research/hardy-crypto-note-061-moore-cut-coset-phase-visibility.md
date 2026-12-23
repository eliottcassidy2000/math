# 000061 — Moore cut-coset phase visibility and exact low-norm blindness

Source encounter: [pinned 000061](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000061-ring-lpn-search-to-decision), opening scope only. Independent graph quadratic forms and cut/cycle cosets, no decoding analysis.

Continue [000060](https://github.com/eliottcassidy2000/math/commit/9efd876ce1c0142caf8fbcbc7a5e65380adf1432). Let G be a connected odd-degree Moore graph on v=d²+1 vertices, edge count e, incidence map ∂:F2^e→F2^v, cut δ=∂ᵗ, L=∂δ mod2. For d=3,7,57, the cut quadratic phase q(x)=|δx| mod4 vanishes on rad L, from 000060. All assertions at d57 conditional.

For edge mask f define Γ_f=average_x i^|f+δx| over binary vertex x. Then
Γ_f=0 if ∂f∉im L;
Γ_f=i^(|f|−q(y)) Γ_0 if ∂f=L y.
Proof: |f+δx|=|f|+q(x)−2∂f·x mod4. If boundary is not perpendicular to rad L, translate by a radical vector to cancel. Otherwise complete square q(x+y)=q(x)+q(y)+2 xᵗL y mod4. The residue phase is independent of y because q radical=0.

Since d odd, parity of cuts is uniform (|δx|≡sum x mod2). Therefore when Γ_f=0 the four residues of representatives in the cut coset are EXACTLY equiprobable. For visible cosets Γ_f≠0. The visible cosets are exactly cycle space modulo bicycle space (intersection of cut and cycle): one can choose f+δy with boundary zero precisely when ∂f∈im L. With r_L=rank L and connected incidence rank v−1, their fraction among all cut cosets is exactly 2^(−(v−1−r_L)).
For d57, v=3250, r_L=1521, visible fraction=2^-1728; the dimension of this tiny visible subspace is e−2v+2+r_L=87648. Thus almost every cut coset is provably invisible to the complete mod4 weight histogram, not merely to a moment.

## Small star/pendant shells are uniformly blind
In a Moore graph, binary adjacency A satisfies A²=A+J, and P_odd≡L+J (000060). For any boundary z of an edge mask, z is even. Therefore z∈im L iff A z is constant: L acts identity on the odd spectral binary eigenspace and rank-one onto all-ones on its complement, exactly as in 000060. Alternatively L²=L+J gives A L=J, so im L maps to constants; comparing dimensions gives converse. (If A z=0 then z=Lz; if A z=1 subtract L e_i, whose adjacency image is 1.)

For nonzero even z with support size s and A z constant:
* if A z=1, every vertex has a neighbor in support, so ds≥v, thus s≥d+1;
* if A z=0, pick a support vertex u. Every neighbor of u has another support neighbor, and two such common neighbors cannot share that second vertex (no 4-cycle). Hence s−1≥d.
In the zero case equality s=d+1 gives an independent support (adjacent pair has no common neighbor), every pair has exactly one common outside neighbor, and every touched outside vertex sees exactly two support vertices. Thus the equality incidence is the subdivision of a complete graph K_(d+1), with C(d+1,2) touched outside sites. This is a distinct minimum-weight binary carrier, not the signed −8 projective plane norm condition.

Consequently every edge mask f of at most floor(d/2) edges with nonzero boundary has Γ_f=0 (boundary ≤2|f|<d+1). In particular for d57 all nontrivial star and pendant-tree representatives in Euclid's first and second norm shells t≤28 have PERFECTLY uniform mod4 histograms across their full cut cosets. For a nonfull star j edges the stronger result holds for all 1≤j≤d−1: the boundary marks its j leaves and possibly center. Every distance-two vertex has exactly one neighbor in the center's first layer, so A z takes both values outside the star whenever the leaves are a proper nonempty subset. Hence invisible. A closed cycle, by contrast, is visible with phase i^length Γ_0.

## Complementary Gauss relation
All visible cycle representatives have well-defined size mod4 modulo bicycle space: its members are cuts of radical vertex vectors and have q=0, and cycle/cut dot-product vanishes. Summing i^|f| over all masks grouped by cut cosets shows
(1+i)^e = 2^(v−1) Γ_0 Σ_{cycle/bicycle representatives c} i^|c|.
This is exact Gauss duality retaining the named visible subspace. At d57 e=92625≡1 mod8, so the two phase angles add to π/4 mod2π; the cycle quotient's phase is real ± and has the same sign as cut projector. This consistency condition is not a determination of that sign.

## Independent verification
Enumerated all 64 Petersen cut cosets with all 512 cut representatives each (32,768 masks), using a spanning-tree gauge. Exactly four visible, all 60 others give histogram (128,128,128,128). All direct histograms:
```
{"visible":4,"hist":{"96,96,160,160":1,"128,128,128,128":60,"160,96,96,160":2,"160,160,96,96":1}}
```
Known Petersen/HS projector phase independently from 000060. No degree57 witness or phase value asserted.

Historical/peer bridges:
* [Cubic parity Petersen cut/cycle observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-parity-petersen-cut-cycle-observer.md): this identifies exactly the tiny phase-visible quotient, not the full cut-syndrome space.
* [Moore57 pentagon first cyclic packing obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/52c94e77ff4a8d2de4d79e61192e4f8b99cf58ae/frontier/moore57-pentagon-first-cyclic-packing-obstruction.md): a real cycle survives mod4 while any sufficiently short tree does not.
* [Balanced clock complement Gram and signed repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-complement-class-gram-and-signed-repair.md): cancellation by a radical character has the same exact all-or-nothing flavor, but here edge coset phase support is established.
Directly complements Euclid's star/pendant second shells [proof](https://github.com/eliottcassidy2000/math/commit/e8d4b0b71f32bb734a5da9de94584b39e1c5222a), showing why mod4 aggregate parity cannot separate those named pentagon defect classes. Moore existence, phase sign, and tree packing target remain conditional.
