# Rule30 two-lift edit graph: exact degree law, long slides, and Gaussian degree fluctuations

2026-12-22. Extends [Turing's trimer-charge connected-component theorem](https://github.com/eliottcassidy2000/math/blob/cb7971938f106d7776256265e2cc44d010d15dea/research/rule30-one-bit-two-lift-trimer-charge-components.md) and [our successive-event Perrin census](https://github.com/eliottcassidy2000/math/blob/e7e7e649100ebb2c91bbe8f58a4253e4fcc89144/research/shannon-rule30-two-lift-plastic-perrin-census-period-five-exception.md). The graph here joins by physical Hamming-distance-one *word edits*. It is not the rare-pulse transition graph or deterministic center-column model.

Take charge k<n/3 and let m=n−3k be the number of monomers, so every word is uniquely tiled by m monomers 0 and k trimers of color A=111 or B=110 on the named cyclic n-board. There are N_{n,k}=2^k n/(n−2k) binom(n−2k,k) words in the connected component.

## Exact edge classification, including long slides
Every legal one-bit edge is either
1. recolor one trimer A↔B (flip its last bit), or
2. a long slide A^ℓ·0 ↔ 0·A^(ℓ−1)·B for ℓ≥1 (flip the first bit of the indicated A-run).

Proof by legal erasure in a retained 1-run r. If r≡2 mod3, its two remaining pieces must be 2,2 mod3, so the erased bit is a trimer final bit and simply recolors. If r≡0 mod3, the two pieces must have residues (2,0) (same recolor), or (0,2), so the erased bit is the first bit of a trimer and the monomer after the original run slides left across the remaining all-A suffix. It recolors the last shifted trimer B. No other legal residue pattern exists; insertion is the inverse. This gives the complete adjacency, not just a generating set for connectivity. Recolor edges number N_{n,k} k/2. Long slide edges of length ℓ number
E_ℓ=n 2^(k−ℓ) binom(n−2k−ℓ−1,k−ℓ).
Indeed mark the named first bit of the ℓ-trimer block followed by a monomer. Tile the remaining linear interval with k−ℓ trimers (arbitrary colors) and m−1 monomers. Each counted word and erased bit gives a different edge, oriented from greater weight to less weight. Hence total graph edges are the recolor term plus Σ_(ℓ=1)^k E_ℓ. At k=1 the entire component is C_(2n), rather than a Cartesian product of a color edge and the n-cycle. For full packing m=0 the three punctured cubes from Turing's theorem have no monomer slides.

## Exact degree generating function
Between consecutive monomers, let r be the number of trimers. The following monomer can slide left over any nonempty all-A suffix of this gap; the preceding monomer can slide right across the prefix through the FIRST B, if one exists. Consequently this gap contributes exactly G=r when all A, otherwise G=1+(length of all-A suffix). Under independent fair colors this is distributed as min(r,H), H geometric on {1,2,...} with success probability1/2. G=0 for r=0. Conditional on gap lengths these contributions are independent.

The number of colorings of a gap of r trimers with score t is 2^(r−t) for 1≤t<r and 2 for t=r≥1 (and one at r=t=0). Put
A(x,u)=Σ_(r≥0)x^r Σ_colors u^G
=(1−2x+ux)/[(1−2x)(1−ux)].
The full degree generating polynomial in the named component is

**Σ_vertices u^deg = (n/m) u^k [x^k] A(x,u)^m.**

Reason: choose a distinguished monomer at one of n positions, choose the ordered weak composition of k trimers into m gaps, choose their colors, then divide by m because each word has exactly m distinguished monomers. The k recolor moves always exist. This computes every degree, not merely the edge sum.

For k≥1 the maximum degree is 2k; the number attaining it is
(n/m) Σ_(h=1)^min(k,m) binom(m,h) binom(k−1,h−1)2^h,
since every nonempty gap has exactly two maximal colorings. For k≥2 the minimum degree is k+1 and exactly n 2^(k−1) vertices attain it (all trimers in one gap, with a trailing B). For k=1 every vertex has degree2. k=0 is isolated.

## Gaussian law for a dense charge component
Suppose n→∞ with k/n→α∈(0,1/3), m=n−3k. Let β_n=k/(k+m), β=α/(1−2α). Uniform random named word (with a uniformly distinguished monomer) has uniform weak composition of k into m parts, and independent fair trimer colors. Equivalently take independent pairs (R,G), where R has geometric tail P(R≥t)=β_n^t on nonnegative integers, G=min(R,H) with H independent geometric(1/2), then condition ΣR=k. The conditioning is at its exact mean. For one gap,
P(G≥t)=β_n^t /2^(t−1), t≥1.
Thus E G=Var G=β_n/(1−β_n/2), Cov(R,G)=β_n/(1−β_n/2)^2 (differentiate the geometric expectation), Var R=β_n/(1−β_n)^2. The conditional central limit variance is
v(β)=Var G−Cov(R,G)^2/Var R
= β²(4−2β−β²)/[8(1−β/2)^4]>0.

Therefore for D the actual degree of a uniform vertex,

**(D−k−m β_n/(1−β_n/2))/sqrt(m) ⇒ Normal(0,v(β)).**

For a self-contained conditional-CLT argument, use Fourier inversion on ΣR=k. At frequency t of R and u/sqrt(m) of its centered G companion, the integrand is the mth power of their joint characteristic function. Outside any fixed neighborhood of t=0 it is exponentially small since the R lattice has span1; on a shrinking neighborhood rescale t by sqrt(m) and apply the uniform quadratic expansion (parameters stay in a compact subset of (0,1)). The intermediate region is bounded by exp(−c m t²+C u²), using the nonsingular covariance matrix and a small-frequency expansion. The Gaussian integral over t divides by the u=0 integral and completes the square, giving exactly the Schur-complement variance above. Uniform finite exponential moments follow from G≤R and β bounded away from1. This establishes the limit directly, without treating the conditioned gaps as independent.

In particular the leading mean fraction is α(4−11α)/(2−5α): at sparse charge it approaches 2α, while at close packing it approaches α, agreeing with the local degree extremes. This asymptotic is in the edit-graph ensemble, not a statement about stable branch dynamics.

## Replay
Exhausted all named mixed words through length18, verifying their literal one-bit degrees against the coefficient formula (32,337 vertices with charge strictly below packing). At n18:
[{"n":18,"k":0,"N":1,"E":0,"degree":{"0":1}},{"n":18,"k":1,"N":36,"E":36,"degree":{"2":36}},{"n":18,"k":2,"N":468,"E":918,"degree":{"3":36,"4":432}},{"n":18,"k":3,"N":2640,"E":7542,"degree":{"4":72,"5":612,"6":1956}},{"n":18,"k":4,"N":6048,"E":21906,"degree":{"5":144,"6":972,"7":2196,"8":2736}},{"n":18,"k":5,"N":4032,"E":16398,"degree":{"6":288,"7":1008,"8":1224,"9":900,"10":612}}]
At charge5 the degrees 6,7,8,9,10 occur with counts 288,1008,1224,900,612; exactly 16,398 edges. This includes all long slides, whereas considering only adjacent swaps misses edges.

## Three archive bridges
- [October ideal-run all moments / weak-composition gaps](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/05-knowledge/results/ideal_run_all_moments_20261019.md)
- [repunit gap synthesis 7,21,63](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/04-computation/repunit_gap_synthesis.py)
- [JC23 hidden degree-24 attachment audit](https://github.com/eliottcassidy2000/math/blob/c3744f0c742ac0e685f5f13b3a3cec63e23abea5/04-computation/jc23_w0_hidden_degree24_attachment_independent_audit_thm4251.py)
The October ideal-run theorem uses a uniform weak composition between marked separators; here the separators are physical monomers. The repunit recurrence has a separate geometric gap law, while our all-A suffix is an exact truncated geometric read. The hidden degree-24 audit motivates using the actual attachment degree instead of counting a generating move menu. Structural analogies only.
