# A parity-fixed counterexample to localizing the missing check to two arm marginals

In the capped integer model, two *actual* last arm values always determine the apex. But after ordinary parity is fixed, their separate feasible sets need not determine even the set of possible apexes. The missing check can have arbitrarily long support. This is a counterexample for screened tapes, not for actual consecutive prime gaps.

Choose d≥2 and a seed x₀,…,x_(d+1) with every seed height in {0,2}. Write y_i=|x_(i+1)−x_i| for 0≤i≤d. Pin x₀=0, pin x_(d+1)=2b for b∈{0,1}, and pin y₁=…=y_(d−1)=0. All ordinary parities in both models are zero, at every cell. The two unpinned first-row entries y₀,y_d each have possible set {0,2} in either model. Their possible pairs satisfy
```
(y₀/2) XOR (y_d/2) = b.
```
Indeed XORing the normalized first row telescopes to the endpoint XOR. Conversely choose the common interior x₁=⋯=x_d freely in {0,2}; this realizes both allowed pairs in each model.

After d−1 additional folds on the y row, the two actual arms are y₀ and y_d, respectively: each footprint contains just one unpinned endpoint with Pascal coefficient 1. Thus their separate feasible sets are identical in both models while the apex is forced to be 0 in one and 2 in the other. Each proper contiguous interval of the y row misses at least one of the two unpinned entries, so its exact projected feasible set is also identical in the two models. The endpoint relation is the missing high-bit equation, which can be kept as one global syndrome rather than as exact values in all the intervening cells.

This uses the [global binary Pascal syndrome](https://github.com/eliottcassidy2000/math/blob/e6d471164cae93e88806973a8e52628fb89eddaf/research/gilbreath_exact_global_binary_screen_by_pascal_syndrome_20261215.md) on divided heights; ordinary parity sees none of it. It complements the actual-prime one-bit example, which is a positive result for named windows, not a global locality bound.
