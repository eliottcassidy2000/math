# Hamilton counts on chorded Young boards have a two-endpoint product law

This is the Chan–Pak readout of the [exact chord–disk rejection law](https://github.com/eliottcassidy2000/math/blob/7e14fd194a6094604b4050266f1a2af0c132d4d9/research/chord-disk-catalan-loss-and-exact-collatz-descent.md). Put n=R−1. Draw a uniformly random permitted board L_R⊆λ⊆D_R at integer radius R, and let H be its one-hub Hamilton path count. Then H/4^(n−1) converges in distribution to X·Y, with X,Y independent copies of
```
X = Σ_(j≥0) 2^(−j) 1{step j is up}.
```
The steps are the Doob walk on nonnegative heights with P(h,h+1)=(h+2)/(2h+2), P(h,h−1)=h/(2h+2), started at zero. This law has no atoms. At each sufficiently large R these boards realize at least Ω(2^n/n^(3/2)) **distinct** Hamilton path counts. No arbitrary-target surjectivity is asserted.

## Keep both endpoint registers

Under the Young encoding w=B u A, the wrapper is source and sink, so H=1+P_u(0)+P_u(2). Put X_d=Σ_(j<d) 2^(−j)1{u_j=A} and Y_d=Σ_(j<d)2^(−j)1{u_(2n−1−j)=B}. If d≤n, the cross-product X_dY_d counts actual A-before-B pairs and gives the normalized contribution of pairs entirely inside the two endpoint windows. Every omitted pair has a first or second index outside the paired windows. Geometric summation gives, uniformly in every board,
```
|H/4^(n−1) − X_dY_d| ≤ 8·2^(−d) + (n+1)4^(1−n).
```
This is an exact decomposition with an explicit error, not an assumption that the endpoint streams are independent. Middle contacts enter at the discarded scale. The scale marks can also be extracted as in the archive's [weighted ordered padding code](./fermat-same-radius-hub-thirteen-obstruction-and-ordered-padding-code.md); unlike that code, no padding is used here.

## Limiting endpoint measures

Before conditioning on the disk, take u uniform Catalan. For fixed prefix and reverse-complement suffix of lengths d,e and heights h,g, their probability is B(2n−d−e,h,g)/C_n, with B the exact ballot transfer from the [paired chord law](https://github.com/eliottcassidy2000/math/blob/7e14fd194a6094604b4050266f1a2af0c132d4d9/research/chord-disk-catalan-loss-and-exact-collatz-descent.md). For fixed d,e,h,g, binomial cancellation gives the limit 2^(−d−e)(h+1)(g+1). One way to see the coefficient is to expand binom(N,N/2+s) about the center: at fixed s the shift contributes −2s²/N to first order; here the squared shifts differ by (h+1)(g+1). The same central factor appears in C_n via its reflection difference. The prefix and suffix therefore converge to independent Doob walks, whose path weights telescope to (h+1)/2^d. Conditioning on D_R changes probabilities by at most the exponentially small rejection probability. Let d→∞ in the uniform approximation to obtain the product law.

The limiting register lies in [4/3,2]: among nonnegative prefixes the lexicographically least stream is alternating up/down, and the most is all up. Any interval of length ≤2^(−d) meets at most three d-bit cylinders, each of mass at most (d+1)2^(−d). Thus X, and hence X·Y (condition on Y≥1), have interval concentration O(ε log(2/ε)), proving non-atomicity. Reflecting one end alone would miss the partner factor. The product law should be compared with the [Gaussian factors preserving dyadic reports](./gauss-circle-shared-radius-three-factor-dyadic-collision.md): here the measured data are endpoint weights of all Ferrers rows, not determinants of boundary points.

## A finite bound on collisions

Take d=n, namely the two complementary half-words. For a given H and a fixed suffix half, Y_n≥1 is fixed. The uniform error confines X_n to an interval of length O(2^(−n)). Since X_n lives on a uniform grid of spacing 2^(1−n) and determines the prefix half, there are O(1) compatible prefixes. Across all at most 2^n suffixes there are O(2^n) preimages for any H. The exact Catalan endpoint law gives W_R∼C_n∼4^n/(√π n^(3/2)), so dividing proves the lower bound for distinct H, despite transpose collisions. This is a restricted-family spectrum bound with no claim about 7, 13, 21 or other individual targets. The [arbitrary-hub finite census](./littlewood-chord-disk-arbitrary-hub-path-spectrum-101.md) concerns a different extension.

Next test: quantify exact equal-H collisions below the endpoint-product resolution, where the discarded middle weights and adjacency correction can resolve coincident leading products.
