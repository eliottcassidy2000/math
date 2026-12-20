# A flat-top convolution sharpens the carry square sieve in progressions

Let X be large, fix δ>0, and restrict the odd base q∈[X,2X] to one compatible odd progression of modulus d≤X^(1−δ) (absorb parity into d if needed). Put L=1+X/d. For central non-reflected five-site ties, the number of these bases with gap at most M is
```
O_δ((M+1) sqrt(L log(2L)))
```
uniformly when 1≤M≤√X/log log X (the last upper limit merely ensures M=o(√X)). Thus in every such progression, and for any fixed ε>0, a density-one fraction has no central gap below √L/(log L)^(1/2+ε). Together with the [uniform endpoint square-root gap](https://github.com/eliottcassidy2000/math/blob/f49bd79e1bb7867a5b9e846a9800fe1b0f2f4c4e/research/pascal-five-site-endpoints-square-root-gap-all-bases.md), the same assertion holds across all five-site branches. This improves the logarithm in the [interval square sieve](https://github.com/eliottcassidy2000/math/blob/31b996a0e4ba97565dad16c306c9781cfb95b081/research/pascal-five-site-density-one-near-root-gap.md), and works with a growing modulus and arbitrary residue. No primality of the bases is assumed, and the result gives no pointwise power bound.

## Smooth the count while keeping the mark

The [quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md) holds for any o(√X) gap window in [X,2X], by applying its sequence formulation to a hypothetical unbounded string of exceptions. As in the interval bound, this gives O(M+1) marked quartics F with coefficients of size X^O(1), one of eight fixed nonzero leading coefficients, and individually nonzero discriminant. Write q=a+dn with a representative of the progression; the n-window has length at most L. A candidate makes F(a+dn) a square. Choose primes P≤p≤2P, P comparable to √(L log(2L)), omitting those dividing 2d, the leading coefficient, or the discriminant. Because L≥X^δ, the excluded primes in this bank number O_δ(1) for each slice (all excluded nonzero integers have polynomial height in X). The remaining bank has K≫P/log P primes by the prime number theorem. For each nonzero square value in the window only O_δ(1) bank primes can divide it, so the sum of its quadratic characters is ≫K. There are at most four zero values per slice.

Center the n-window at an integer m, and majorize its indicator by w(n)=U⁻¹(1_J * 1_(-J))(n−m), where U=ceil(L), J={0,…,2U−1}. This nonnegative triangular weight is at least one for |n−m|≤U and has total mass 4U. For any two distinct primes p,ell in the bank put R=p ell. The key improvement over a hard cutoff is the exact bounded Fourier mass
```
(1/R) Σ_(h mod R) |w_hat(h)|
  = (1/(UR)) Σ_h |1_J_hat(h)|² = 2.
```
Here the transform of the finitely supported integer weight is reduced modulo R; translation contributes only a phase. Parseval applies with no collision since |J|≤R once L is large. This avoids the log R cost of completing a sharp interval.

The complete Fourier coefficients of χ_p(F(a+dn))χ_ell(F(a+dn)) have magnitude O(√R) by CRT and the one-variable [mixed character bound](https://web.math.princeton.edu/~nmk/charsum15.pdf), with the ordinary Weil bound at the zero frequency. The substitution remains invertible at both primes because primes dividing d were excluded. Consequently a weighted off-diagonal sum costs O(P), while a diagonal costs O(L). Expanding the squared character sum and dividing by K² now bounds the number of squares in one slice by
```
O_δ(1 + L/K + P) = O_δ(sqrt(L log(2L))).
```
Summing over the marked slices gives the estimate. The normalized exceptional proportion is O_δ((M+1)√(log(2L)/L)); with M=√L/(log L)^(1/2+ε) it tends to zero. As usual density here is measured among integers in the designated progression, not among prime gaps. 
