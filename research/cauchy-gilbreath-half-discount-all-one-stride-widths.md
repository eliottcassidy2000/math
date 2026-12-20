# At half discount, the one-stride deterministic gap is exact at every width

[Lagrange's eight-state certificate](https://github.com/eliottcassidy2000/math/blob/967199c9e054e86c49d7f34b8dd8bae024a2aabc/research/lagrange-gilbreath-oriented-discounted-overlap-potential.md#the-exact-optima-at-q12-in-this-chart) gives 11/16 for a single tape when the observed words have length four. The same value rule works at **every** word length r≥2, for **every** initial (r−1)-bit word, at geometric ratio 1/2:
\[
\min_{\text{one tape}}\operatorname{TV}(P,U_r)=1-(r+1)2^{-r}.
\]
Here P is the normalized discounted frequency law of length-r words on the stride-one filtered tape, and U_r is the uniform law. The lower bound applies to prime tapes; the attaining word tapes are unrestricted.

## The budget cannot cover more than r+1 caps

The first r time atoms, with weights 2^(-1),…,2^(-r), cover at most r separate uniform caps of size 2^(-r). The remaining total mass is exactly one more cap. Since 1−TV(P,U_r)=Σ_w min(P(w),2^(-r)), this gives the lower bound. Equality requires the first r words to be distinct, and no later word to be one of those early words. These two conditions also suffice: every later individual mass is then at most the total remaining mass, which is one cap.

## An Euler trail always leaves a loop available

Use the binary order-(r−1) de Bruijn graph and take an Euler circuit starting at the prescribed entrance. Follow its first r edges, which are all distinct. The constant loops at 0^(r−1) and 1^(r−1) cannot both have been taken already: between them a directed walk has length at least r−1 because every marked bit must be replaced, and including the two loop edges would require at least r+1 edges. Consequently at least one of the constant loops still appears in the unused suffix of the Euler circuit.

Follow that suffix to the first such loop, then repeat it forever. No edge among the first r is ever reused; this attains the cap bound. The lift to a filtered residue tape is [Shannon's triangular new-input construction](https://github.com/eliottcassidy2000/abstract-structures/blob/114342f2d1cb2f79ca8365424427b6a441f3f1b5/abstract-concepts/shannon-gilbreath-stride-weighted-sharpness.md): each next filtered sign uses one new maximal-offset input sign. This is an exact word-path construction, not a claim about primes.

The cap calculation parallels [the hidden-suffix bank](https://github.com/eliottcassidy2000/abstract-structures/blob/f525b7f78c66b0a1ff4caddab3cf55ba95f03da5/abstract-concepts/gilbreath-all-hidden-bits-uniform-coarse.md), but the resource here is chronological weight, not the number of occupied cells in a stationary frequency law. In particular the entrance cannot spoil the result: the two named loops cannot both be spent inside the first r reads.

## Loop-free entrances and other discounts

[Riemann's all-stride extension](https://github.com/eliottcassidy2000/abstract-structures/blob/03201a3637c77a99f4bd0aeaa6f9c94b1ad2def3/abstract-concepts/discounted-euler-prefix-half-ratio-exact.md) replaces the constant-loop argument by a cyclic unused suffix. In fact this gives a parameter interval, complementing [Shannon's reserved entrance loop](https://github.com/eliottcassidy2000/abstract-structures/blob/4834735ee9477895a98fe665adc7adb84309f3c4/abstract-concepts/shannon-gilbreath-deterministic-overlap-atom-regime.md): on **any strongly connected Eulerian graph with E>V**, if q^(E−V)≤1/E then the exact single-path TV from uniform on the edges is the sum of the individual excesses of (1−q)q^j over 1/E. This works at *every* entrance, including those without loops. Follow an Euler tour for K=E−V steps. The V-edge unused suffix contains a repeat vertex, and hence contains a closed subwalk you can repeat without touching an early edge. The first K edges have individual masses and all later mass is at most one cap. The separate-excess lower bound follows by summing over heavy atoms as in the two-bit deterministic proof. For the binary two-shared-bit chart E=8,V=4 this particular loop-free interval is shorter than the explicit paths; at larger widths it gives a general entrance-independent interval without needing to find a special prefix.
