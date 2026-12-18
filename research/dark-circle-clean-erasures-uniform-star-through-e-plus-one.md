# Uniform star extremum down to t=e+1

The [fixed-rung clean-erasure theorem](https://github.com/eliottcassidy2000/math/blob/ca9d52b5d070311213997ae1656222bccf763304/research/dark-circle-clean-erasures-fixed-deficit-all-thresholds.md) holds **uniformly in the entire remaining range e<t**: set t=2e−3−k with 2≤k≤e−4. For every such e,k and sufficiently large admissible bank order, the exact worst clean finishing batch is
```
f(2e)+ceil(((2k−1)e−k+1)/2),   f(m)=mt+2e−binom(m,2)+m−1.
```
The erased matching in a star corona attains it. In particular no fixed-deficit or o(e) restriction remains. This does not cover t≤e, where larger flip shores can appear.

## Uniform chord realization

Use the [endpoint capacitated matching law](https://github.com/eliottcassidy2000/math/blob/5519342cd14d84fbce691029d2e457976820e053/research/dark-circle-clean-clustered-erasure-bmatching.md). Let m=2e−j, c be the components of the induced bank forest, g_v its degrees, a_v the erased degrees, K=k−j. Required chord deletions at v are b_v=(K+2−g_v−a_v)_+. For K≥2 their sum satisfies
```
D ≥ (K−1)m + 2c−j
  ≥ 2K(K+1)+4K−8+(K−2)j+2c,
```
since e≥k+4. Consequently D−1>2K(K+1). To attain ceil(D/2) deletions, reduce one positive demand by one provisionally if D is odd. Let D' be the resulting even sum. The degree sequence is graphical: for an Erdős–Gallai index s≤K, write A for the sum of the top s degrees, so A≤sK. The right side is at least s(s−1)+(s/K)(D'−A); this dominates A already when D'≥K(K+1). For s≥K+1 the s(s−1) term suffices.

Choose a realization minimizing forest edges used. A bad edge xy is shared with the forbidden graph. For its first switching endpoint u, exclude x,y and all realization or forbidden neighbors of x. Because xy is counted twice in the neighbor sum, the size of this excluded set is at most b_x+g_x≤K+1: the demand and the forbidden degree trade off, rather than both taking their independent maxima. Analogously exclude at most K+1 for endpoint v at y. The realization has maximum degree K, so at most 2K(K+1) oriented edges uv are excluded. With D' larger, switch xy,uv to xu,yv, removing a bad edge and adding none. This proves exact realization. In the odd case an extra unused chord can be added at the provisionally reduced site, since at most K+1 other sites are forbidden or already used there. For K=1 the leaf matching argument gives at most ceil(D/2)+1 deletions; for K≤0 none are needed.

## Uniform placement comparison

Write M=(2k−1)e−k+1. At j=0 use the fixed-rung forest deficit inequality:
```
D ≤ (2k−2)e+L−min(k−1,L−2c),   L≤e+i,
```
where i counts isolated pairs. If L<2c+k−1, the cost is at most f(2e)+(k−1)e+1, less than f(2e)+ceil(M/2) because e≥k+4. Otherwise D≤M+i; the component charge c−1 absorbs ceil(i/2) (c=1 has i=0, c=2 has i≤1, and c≥3 has i≤c). A star corona gives D=M, and embeds induced since its maximum degree e is smaller than bank degree.

For 1≤j<k, refine the leaf bound to L≤e+i+j. Indeed every erased component of q≥2 edges contributes at most q+1 leaves and takes q edges, with the sum of their excess endpoint losses q−1 equal to j. A singleton erased edge contributes at most one leaf unless it is an isolated pair of the whole forest. Thus D≤(K−1)m+e+i+j. After paying the component charge, drop i from the ceiling as above. Put D_0=(K−1)m+e+j. The continuous gap from the star bound is exactly
```
M/2 − [f(m)−f(2e)+D_0/2]
  = j(e−k/2−5/2)−(k−1)/2
  ≥ e−k−2 ≥ 2.
```
Integer rounding costs less than one, and the K=1 exception costs at most one more read. Every shared-endpoint placement here is strictly better for the decoder. Finally if j≥k all chords fit, and f(m)−f(2e)≤(k+1)(k+2)/2<M/2 using e≥k+4 and k≥2.

## Source transfers

- [Prime-power pentagon closure](./nemenyi-mac-lane-prime-power-closed-pentagon.md) tracks two transports on the same chart before comparing them. Here switch avoidance counts the common bad edge once, and bounds forbidden and rewiring neighbors **jointly**.
- [The closed knight tour's one-anchor proof](../05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) distinguishes the complete target from the required physical XOR probes by retaining unsupported components. Here the physical exclusion (no old chord reused) is retained through the degree-realization step.
- [Russell-cylinder collision-jet rigidity](../01-canon/theorems/THM-3612-russell-cylinder-even-fold-nongraph-collision-jet-rigidity.md) retains the extra non-graph direction rather than assuming a thin chart. Here the shared-endpoint cases likewise need their own uniform inequality, not an extension that only checks the matching stratum.
