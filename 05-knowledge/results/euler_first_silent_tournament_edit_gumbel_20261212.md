# The first silent edit in a random tournament has a Gumbel law

The [fixed-target onset](https://github.com/eliottcassidy2000/math/commit/4f8ebf0a3a6d8e01d632974a3dcdfa3a1db9d76a) asks whether a specified edit count is attained. The first positive edit count anywhere is a different experiment: minimizing over all counts shifts the leading coefficient from sqrt(3) to 2.

For a uniform labeled tournament let M_n be its smallest positive Hamming distance to a distinct relabeling on the same labels. Put
```
W_n = ((n−1−M_n)/sqrt(n−2))² − 4 log n + log log n .
```
Then with probability tending to one the minimum is below n−1 and comes from a single transposition. For x fixed,
```
Pr(W_n <= x) -> exp(- exp(-x/2) / (4 sqrt(2*pi))).
```
Equivalently W_n/2+log(4 sqrt(2*pi)) has standard Gumbel limit. The upper extreme among transposition distances has the same law, independently in the limit. The upper extreme over all permutations is not claimed to be governed by transpositions.

Proof. Let K_e=1+2 Bin(n−2,1/2) be the Hamming edit distance of transposition e, and let u_n(x)=sqrt(4 log n−log log n+x). A standardized one-sided binomial tail at u_n(x) is (1+o(1)) exp(-u_n²/2)/(sqrt(2*pi) u_n); this follows by Stirling uniformly at the boundary and the adjacent-term ratio 1−(2+o(1))u_n/sqrt(n), so summing the relevant lattice tail gives the Gaussian factor. Fixed O(1) unstandardized shifts change it by 1+o(1). Multiplying by C(n,2) gives asymptotic mean e^(-x/2)/(4 sqrt(2*pi)) for either tail.

Count transpositions in one or both tails. For each fixed factorial order l, disjoint support tuples have asymptotically independent tails conditional on the finitely many internal arrows; their only effect is bounded shifts. In overlapping tuples, the signs of the l pair mismatches at an outside vertex form a cut-code row with covariance identity, and different outside vertices give independent rows. Reverse the coordinates for any requested lower tails. The log moment generating function is ||theta||²/2+O_l(||theta||³), uniformly over the finitely many overlap shapes. Taking theta_i=u_n(x_i)/sqrt(n−2) gives joint tail bound n^(-2l+o(1)). The at most O_l(n^(2l−1)) overlap tuples therefore contribute o(1). Unlike the fixed-target law, no local central limit bound is needed because this is a tail event. The factorial moments give independent Poisson counts for the two extreme tails with their respective means. Zero counts give the claimed distribution.

Finally no permutation moving at least three vertices attains any distance <=n+o(n), except with exponentially small probability. For small fixed support s>=3, the comparison-orbit generating function at a fixed z<1 close to 1 is bounded by f2(z)^((s/2)(n−s)), where f2(z)=(1+z²)/2. The Chernoff factor at threshold n+o(n) yields an exponentially small bound since (log f2)'(1)=1 and s/2>1; for larger supports use the whole moved-pair bound f2(z)^[s(2n−s−2)/4] and sum at most n^s permutations. Thus the lower transposition extreme is indeed the *first positive silent edit* in the full tournament metagraph, not just a restriction to one relabeling type.
