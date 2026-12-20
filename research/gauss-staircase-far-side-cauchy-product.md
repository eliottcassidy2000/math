# All far reciprocal probes on one side cost 2^(−s²+o(s²))

In [Neményi's conditional far-location law](https://github.com/eliottcassidy2000/math/blob/822550a5acc732a4bc4cd5d30fa44f024958ceb9/research/nemenyi-staircase-cofactor-joint-far-column-tails.md), first let the far radius R tend to infinity at fixed s. Let M be the number of positive locations among the s selected reciprocal points. Its limiting unanimous-side probability is exactly
```
Pr(M=0 or M=s) = 2^(1−s) ∏_(1≤i,j≤s; i odd, j even) [(i−j)/(i+j+1)]²,  s≥1.
```
For s=2 this is 1/32, and as s→∞ its logarithm divided by s² tends to −log 2. This is a large-order statement **inside the limiting location law**, not an exchange of the radius and active-bank limits.

## Cauchy product

Use the exact side PGF det(H_-+zH_+)/det(H_-+H_+) from the location law, with (H_+)_(i,j)=1/[2(i+j+1)] and H_- obtained by conjugating H_+ by diagonal signs (-1)^i. The all-positive probability is det H_+/det(H_-+H_+), and symmetry gives the same all-negative probability. In the denominator the even and odd monomials split into separate Cauchy blocks. The Cauchy determinant formula cancels all same-parity factors, leaving exactly the stated across-parity product. To compute its logarithmic rate, the odd/even double Riemann sum has density 1/4. With x=i/s, y=j/s the limiting integral is
```
∫_[0,1]² (log|x−y| − log(x+y)) dxdy = −2 log 2.
```
The logarithmic diagonal causes no additional contribution: for |i−j|≤δs its absolute log sum, divided by s², is O(δ(1+|log δ|)) by grouping differences. The same bound or better holds near the corner x+y=0. Thus the limit follows even though no odd/even pair lands exactly on the diagonal.

## Which part of the count really is fair?

Let H=H_-+H_+, and P=H^(-1/2) H_+ H^(-1/2). It is a positive contraction and the PGF factors as independent Bernoulli choices with parameters the eigenvalues of P. In parity coordinates P=(1/2)I plus a symmetric off-diagonal block; its nonzero deviations from 1/2 are paired as ±singular values. The cross-parity block has full rectangular rank, since it is a nonsingular Cauchy minor times invertible matrices. Thus **odd s has exactly one fair Bernoulli factor; even s has none**. The count is reflection-symmetric without being binomial. This is a weighted form of the difference between the [signed permutation parity law](https://github.com/eliottcassidy2000/math/blob/fe6129e74eda510798265a9ceba83ace3f1cb4e4/research/gauss-full-permutation-fence-uniform-prime-parity.md) and the [reciprocal far-probe exponent](https://github.com/eliottcassidy2000/math/blob/9d3fc03f17aa1cb5513c67069ccb2c9a2ed6cede/research/gauss-staircase-reciprocal-joint-tail-exponents.md); the [cross-clock analysis](https://github.com/eliottcassidy2000/math/blob/9b360d49e541c7ffdffb63402baabe560b48f436/research/shannon-permutation-fence-cross-clock-parity-and-modular-mixing.md) uses the same Bernoulli-factor concept for a different ensemble. No prime-adjacency assertion is made.
