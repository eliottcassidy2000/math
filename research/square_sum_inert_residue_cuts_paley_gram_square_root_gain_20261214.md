# A Paley Gram cut gains order 1/√p at inert center primes

For a fixed odd center C and an odd prime p|C with (2/p)=−1, improve the general [balanced type-cut guarantee](https://github.com/eliottcassidy2000/math/blob/225198bd4e3fbfdff430333b38a5d31e734dd3be/research/square_sum_all_inert_prime_residue_cuts_and_small_palettes_20261214.md) as follows. For **any** nonnegative weights on the allowed edges between distinct square types, a binary cut of the types crosses at least the fraction
```
1/2 + (1/π) arcsin(1/(√p+2)).
```
This bound needs no equidistribution of marked type pairs. It gives a physical cut of at least that fraction if v_p(C)=1, and asymptotic lower guarantee at least that fraction times (1−1/p) if p²|C, by the exact charge to the internal zero chart in the linked result. At a high prime the gain over half is of order 1/√p, not just 1/p. Keep the earlier exact small-prime palettes when they are better.

## The two signs and the square-zero matching

Index matrices by the set X of square types, including zero, of size h=(p+1)/2. Put K_(a,b)=χ(a+b) for the quadratic character with χ(0)=0. Its operator norm is at most √p: on all of F_p the character matrix has square pI−J by the elementary character-correlation identity, and compression to X does not increase norm. Let P be the partial permutation matrix matching a to −a when both are in X and distinct. Its norm is at most one. This extra matrix is necessary: the square-zero seam has K-entry zero, while a genuine edge across distinct types must be treated there too.

Consider the positive semidefinite matrix
```
G = I − (K+P)/(√p+1).
```
Its diagonal at zero is 1, and at nonzero types is 1+1/(√p+1), since χ(2a)=−1 for nonzero square a. At any allowed pair of distinct types, either χ(a+b)=1 or a+b=0. In both cases the off-diagonal entry of K+P is precisely 1. Consequently normalized Gram vectors for the types have inner product at most −1/(√p+2) on every allowed edge.

Choose a random isotropic Gaussian hyperplane and use its two signs to color the vectors. Two unit vectors of angle θ are separated with probability θ/π (project to their two-dimensional span). Thus on every allowed edge the crossing probability is at least the displayed amount. Averaging its nonnegative edge weights proves that some fixed assignment of signs for that weighted graph meets the bound. For the physical graph the maximizing assignment may depend on M; there are finitely many assignments, so at least one attains the guarantee on an unbounded subsequence even without marked tuple limits.

## The weight-uniform gain has the right order

For comparison, put weight one on each allowed distinct-type edge. This is an abstract comparison, not an assertion that physical edge weights are uniform. The simple adjacency matrix is
```
A_X = (J+K+P−D_X)/2,
D_X=diag(1+χ(2a)).
```
Only the zero type contributes to D_X. Hence the total edge count is h²/4+O(h√p). For any sign vector s the cut exceeds half the edges by −sᵀA_Xs/4, which is at most O(h√p) since the J term is nonnegative and the remaining operator has norm O(√p). The fractional gain is therefore O(1/√p) in this weighting. This makes p^(−1/2) the optimal order for a guarantee that is to hold for **every** weighting of the type graph. It does not bound the unrestricted physical MaxCut from above.

This uses a signed Paley Gram matrix in the opposite way from the [positive radial Gram on size cuts](https://github.com/eliottcassidy2000/math/blob/1f29ee01eac9b5ddcca661062b763135e809dc0b/research/square_sum_radial_closed_form_bands_and_binary_cuts_20261214.md): positivity of the constructed Gram permits vector signs with negative edge correlations, while positivity of the radial kernel itself supplies the half-edge ceiling for macroscopic size signs.
