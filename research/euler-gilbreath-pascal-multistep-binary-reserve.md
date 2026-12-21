# Pascal support reduces the sufficient multi-append reserve from exponential to polynomial

This extends the [two-append matching and moving-front criterion](https://github.com/eliottcassidy2000/math/blob/002fee8d6e7b83c2783ce7e81042fd02d5616d78/research/gilbreath-two-step-uniform-right-edge-matching.md). Suppose an actual right edge d^0 of length m has all entries at most G (an integer at least 2), and its binary tail from depth h has B ones. Then the whole cube of k successive hypothetical appends drawn from [0,G] is safe whenever
```
B >= sum_{j=0}^{k-1} (2^popcount(j)*(G-2) + j + 1).
```
Safe means the new bottom half-gap entry is binary after every append, not that a specific overload proxy necessarily passes. The previous geometric reserve grew exponentially with k. At k=2^r this sufficient reserve is (G-2)*3^r + k(k+1)/2. The top G hypothesis holds automatically if G bounds the old entries and all entering gaps, because absolute differences never exceed the maximum input.

## Proof with moving cuts and exact binary comparison

For append layer j+1 the recurrence is
```
d^{j+1}_{i+1} = |d^{j+1}_i-d^j_i|.
```
Keep a common binary starting depth b_j for layers 0 through j, starting at b_0=h. Once the new layer reaches height at most 1 while consuming a binary old tail, it stays at most 1. Before cooling, each 1 in the old tail lowers the height by exactly one; at most G-1 ones suffice.

For i≥b_j with i+j within the same observed segment, all intervening layers are already binary. In that segment,
```
d^0_i = XOR_{0≤r≤j, binomial(j,r) odd} d^j_{i+r}.
```
Indeed each reverse adjacent comparison is XOR, so j reverse layers apply the binomial stencil. Over the field with two elements the polynomial (1+z)^j factors as the product of (1+z^(2^a)) over the 1-bits of j. Exactly W_j=2^popcount(j) coefficients survive.

Take an old interval [b_j,L) containing W_j*(G-2)+j+1 ones in layer 0; choose the *first* such L. At most j of those ones are in the last j sites, so more than W_j*(G-2) ones remain among the valid starts i≤L-1-j. Each 1 in layer j can occur in at most W_j valid stencils and a layer-0 one requires at least one layer-j one. Thus layer j has at least G-1 ones in [b_j,L). They cool layer j+1 by depth L. Put b_{j+1}=L. The reported threshold simply ensures enough layer-0 ones to repeat this allocation k times. Because b_j≤m and the layers become longer, their bottom entries are binary. Shorter old tails need not fail: the threshold is sufficient, not necessary.

A separate use of this argument is to dispense with rising depth as the only potential: at dyadic k, the number of original ones consumed by the binary comparison part is exactly bounded by (G-2)*3^r, and the k(k+1)/2 term pays the moving stencil endpoints. It is an exact same-tail Rule-90/Ferrers comparison, not an independence assumption on overlapping cones, and not a proof that prime gaps replenish the reserve indefinitely.
