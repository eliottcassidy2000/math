# Collision law for consecutive rough Gilbreath shapes

Combine the [carry-chamber gap law](https://github.com/eliottcassidy2000/math/blob/a530c8c0a35840568edeff47be878d01c13be06e/research/zeckendorf-ferrers-typical-chambers-and-gilbreath-color-transfer.md) with [Euler's CRT construction of consecutive rough sites](https://github.com/eliottcassidy2000/math/blob/75607885bf8fb35ca1d6b9b6118df144f1c2c4a5/research/euler-gilbreath-rough-adjacency-in-every-carry-chamber.md). This gives a statistical invariant that does not depend on the signed difference shape.

Fix any finite strictly increasing even tape. Make the fixed affine forms of Euler's construction for this tape. On X/2<u≤X retain exactly those seeds for which the designated tuple consists of consecutive z-rough integers, using z=exp(sqrt(log X)). The explicit CRT blockers ensure this is exactly the event of all designated forms surviving, for X sufficiently large. For two possibly different prescribed tapes, take independent uniform seeds in their respective pools, using the **seed** phase for both.

## Full marked distribution and collision

For any fixed δ>0, K≤(1−δ)log₂X, the distribution on all named carry chambers J is p_J=(1+o(1))|J|, uniformly in J. This is the all-chamber small-cutoff asymptotic from the spacing argument plus the fundamental lemma, normalized by the total count in the pool. In particular, two tape pools can be coupled on the *same* marked chamber with probability 1−o(1): match probability min(p_J,q_J) within J before distributing unmatched mass. This coupling does not identify their seeds or their primes.

By contrast, under independence and K→∞, the probability of a chamber collision is

    (C+o(1)) 2^(-K),    C = E[ Σ_(g∈G(R)) g² ],

with 0.6460015 < C < 0.6460092. Here G(R) is the multiset of finest-bin gaps of the named 2-adic label R, not of a uniformly chosen chamber. Indeed summing p_J q_J gives (1+o(1))Σ|J|²; rescale the N=2^K bins to length one and average the sum of squares. Inserting a cut that divides g into a+b decreases the sum of squares by 2ab≤1/2. The expected count of inserted cuts beyond depth K is 2^(-K), so the depth-K bin average C_K satisfies C_K−2^(-K−1)≤C≤C_K.

A numerically certified depth-16 enclosure is 0.64600917069 < C_16 < 0.64600917073. The following independent exact-rational recipe suffices. Set D=10^22, L=6180339887498948482045, U=L+1. Check L/D<α<U/D by the signs of s²+s−1. For every 1≤h≤16, compute
`a=floor((2^h-1)L/D)` and check that U gives the same floor. Install the interval

    [(2^h−1)L−aD, (2^h−1)U−aD]

in the bins r≡a mod 2^h, using integer numerators over D. In each bin sort these intervals with endpoints 0,D; they are disjoint. Bound each squared gap from below with (next.low−prev.high)² and from above with (next.high−prev.low)². Sum over bins and divide by 2^16·D². These bounds certify the stated enclosure and the geometric tail certifies the bracket for C.

The same normalization gives every integer-order coincidence law: for r≥2 independent tape pools, the shared-chamber probability is (C_r+o(1))2^(-(r-1)K), where C_r=E[Σg^r]; truncation after K changes C_r by at most (1−2^(1−r))2^(-K). Convexity gives the upper bound on the per-cut decrease, with equality only at an equal bisection of a unit interval.

The identity tests exactly the difference between a *uniformly sampled chamber* and the chamber of a *uniformly sampled rough seed*. The latter samples by phase length. It preserves the full named carry partition and even rough adjacency; it does not preserve actual prime adjacency. The input tape may therefore be changed without perturbing this coarse statistical observable, even though the complete integer comparison pattern changes.
