# Exact cycle mixing separates the hexagon from the full three-name chart

There are two different three-name repair objects. In [Euler's hexagon bank](https://github.com/eliottcassidy2000/math/blob/b3a5dce74da8d6080ce16d1a482b504311e38840/research/euler-permutation-parity-hexagon-masking-law.md), a cycle tree drops one of six edges. A fixed hexagon omits one swap type and its readout averages the two remaining pair masks. **Uniformly resampling the omitted type** makes the readout uniform on the three nonzero pair masks, giving split character −1/3. For a fixed hexagon a split can instead have multiplier 0 or −1. See [Euler's corrected distinction](https://github.com/eliottcassidy2000/math/blob/82268dfb750ca11678cd4a8ad22a5b994bec66a1/research/euler-permutation-parity-hexagon-masking-law.md). In [Gauss's corrected full bank](https://github.com/eliottcassidy2000/math/blob/fe6129e74eda510798265a9ceba83ace3f1cb4e4/research/gauss-full-permutation-fence-uniform-prime-parity.md), the graph uses *all* transpositions and is K3,3. Its zero mask has mass 2/9 and each pair has mass 7/27, so the split character is **−1/27**, not −1/3. Every result below distinguishes the two. As in the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), one should keep which chart produced an apparently identical two-register move.

## Exact finite cycle law

Contract full-chart groups and take a cycle of L≥3 remaining groups. On each cycle edge put one independent three-name bank with two names at one endpoint (so its mask on the quotient is a random bit on that edge). Repeat the bank k times. Let λ_i be the split character of the bank on edge i; it may come from either construction above, and the formula also permits a fixed hexagon. Write η_i=λ_i^k for the edge-bit bias. The vertex output is the binary boundary of the independent edge bits; each even vertex mask has **two** representing edge strings c and c+1.

For a representative c define s_i=(-1)^c_i. Relative to uniform on the vertex parity space its exact probability density is
```
( prod_i(1+s_i η_i) + prod_i(1−s_i η_i) ) / 2.
```
The density is independent of the representative, and follows by adding the probabilities of the two edge strings. It gives the entire law, not just a mixing bound. With homogeneous λ and H the number of ones of an edge string, its value is
```
((1+η)^(L−H)(1−η)^H+(1−η)^(L−H)(1+η)^H)/2.
```
Consequently the exact total variation is one-half the expected absolute difference of this expression from one for H~Bin(L,1/2). The alternating bias on each physical seam disappears from the aggregate law on a homogeneous cycle because all odd products cancel.

## Sharp leading constant and comparison

For fixed L in the homogeneous case, expanding the product shows that the density minus one begins with
`η² ((L−2H)²−L)/2`, with a remainder O_L(η⁴). Thus
```
TV = |λ|^(2k) E[ |(L−2H)²−L| ] / 4 + O_L(|λ|^(4k)).
```
For a triangle this gives *exactly* 3|λ|^(2k)/4 (there are no fourth-order terms). In particular the clock for a homogeneous symmetrized hexagon triangle decays as 3^(−2k), whereas for the full three-name triangle it decays as 3^(−6k). Minimum cut size alone does not distinguish them: both have minimum cut size two. The coefficient counts a quadratic Rademacher statistic, not independent reads of the individual cuts. Its value grows as L/√(2πe) for large L, by the central limit theorem and bounded fourth moments; that is an asymptotic of the coefficient, not a joint k,L error guarantee.

A cycle is exactly uniform if and only if at most one edge bias is nonzero: every even subset product then vanishes, and if two biases survive their two-edge character product is nonzero. Thus fixed hexagons can give exact uniformity here, unlike the symmetrized or full three-name charts.

Mixed motifs need not have homogeneous bias. The same exact product shows that the leading terms are the pair-products of the two edge biases of largest combined magnitude. Because both resampled types have negative λ, repeating every edge the same number k of times again cancels all global sign alternation. Finite parity mixing in these fence models says nothing about actual prime adjacency.
