# Condition the second moment on mismatches: stochastic exponent below 0.875

Refine the [translated latent codebook and constant state-budget proof](https://github.com/eliottcassidy2000/math/commit/5ed4a2d8779c26c34c4927ce82015715b69d7819), independently obtained at exponent 0.883769 by [Riemann](https://github.com/eliottcassidy2000/math/commit/eac81d477a11c4d4fdc141dc0b0a010050239ae6). At q=1/4 the new known-cut upper exponent is 0.874904905. In general
```
D(ε) ≤ ε^(−γ+o(1)),
γ=2/(3−r),       r=2 log₂(q+sqrt(q²−4q+2)),   0<q<1/2.
```
This remains a forecast bank for fresh fair-parity cap-two inputs, not an online updater or a prime result.

Take U fair and X,Y conditionally independent copies with crossover a=(1−sqrt(1−2q))/2. Use the same random codebook of M latent words for a j-bit layer. In every codebook and for every latent word, the mismatch vector Z=X XOR Y has precisely the target product Bernoulli(q) law, independent of the word. At a mismatching site X is fair and independent of the word. At an agreeing site, conditional on Z, X is a copy of U through a binary channel of bias
```
c=((1−a)²−a²)/((1−a)²+a²)=sqrt(1−2q)/(1−q).
```
If z has K agreeing sites, the exact expected chi-square distance of the empirical conditional mixture of X given z from uniform is M^-1[(1+c²)^K−1], by independence and the one-site second moment. The target is uniform because the original U is fair. Since the mismatch marginal is exact, joint TV is the *average* of conditional TVs. Bound each by its second moment before averaging over K~Binomial(j,1−q):
```
E_code TV ≤ (1/2) M^(-1/2) E(1+c²)^(K/2)
          = (1/2) M^(-1/2)[q+(1−q)sqrt(1+c²)]^j
          = (1/2) M^(-1/2)[q+sqrt(q²−4q+2)]^j.
```
This is a strict Jensen improvement. Convert joint error to average row error and use j+1 shifts for the uniform bound as in the linked proof. Then use exact short layers j≤d and M=2^d for every longer stopping layer. The geometrically weighted conditional error is O(2^(−d(3−r)/2)), where d≈γ log₂(1/ε), giving the asserted exponent.