# The exact minimum conversion lives on a rarer speed than the maximum

Let R_k=Q_k/P_k for the #367/#935 block and take n uniform on the exact CRT period. Let c_k=min_n R_k(n), and μ_k=E log R_k. Then
```
Pr(R_k=c_k)=exp(−k/2 + o(k/log k)),
(μ_k−log c_k)/k → 1−γ+log 2.
```
This contrasts with the [exact maximum probability](https://github.com/eliottcassidy2000/math/blob/c93563b2b5e064503b2d442899701609b2063c6c/research/erdos-growing-width-exact-maximizer-probability.md), which has exponent on the slower scale k/log k. It also places the actual minimum half a unit below the lower endpoint of [Gauss's k/log k large-deviation law](https://github.com/eliottcassidy2000/math/blob/cb4279e60ec73867324937eae07faf36e1cdceba/research/gauss-erdos-powerful-conversion-large-deviations.md). Those still-lower values have infinite rate at that speed. The stated probability transfers to starts in [N,2N] if k→∞ and k≤(2/3−ε)log N.

## One deliberate square hit for each prime in the lower half

For p>k^(2/3) below k/2, set A=floor(k/p), f={k/p}. There are A multiples with probability 1−f and A+1 otherwise; here A≥2. Since p²>k, at most one can be divisible by p². The minimum seam exponent is A−1, achieved exactly by **A multiples and one p² hit**. Conditional on A multiples, their quotient run is uniform modulo p, so this event has probability (1−f)A/p. For p>k/2 the minimum is zero, achieved exactly when there is only one p-multiple (probability 1−f); two consecutive quotients cannot both vanish modulo p. Small primes have a minimizing residue of mass at least p^(−2), so their whole log cost is O(k^(2/3)). CRT multiplies all local probabilities. Consequently, extending the sums down to the small primes at an error o(k/log k),
```
−log Pr(R_k=c_k) =
 θ(k/2)
 + Σ_(p<k) −log(1−{k/p})
 − Σ_(p≤k/2) log floor(k/p)
 + o(k/log k).
```
The extension is harmless since the omitted terms have size O(log k) each, and Chebyshev's prime bound applies. The weighted PNT gives the limit of each sum after scaling by k/log k. For the first, the same truncated-log argument as in the maximum theorem works: the dangerous intervals now sit on the other side of each integer quotient, and the same short-interval prime and tiny-interval integer bounds apply. The second only grows as log(1/x) near x=0, which is uniformly integrable in the prime Riemann sums by dyadic Chebyshev bounds. Their constants **cancel exactly**:
```
∫_0^1 −log(1−{1/x}) dx = Σ_(j≥1) log((j+1)/j)/(j+1)
                         = ∫_0^(1/2) log floor(1/x) dx.
```
For the first identity put u=1/x and integrate by parts on each interval [j,j+1]. For the second, sum log j/(j(j+1)) over j≥2 and summation by parts gives the same series. The classical PNT remainder gives θ(k/2)=k/2+o(k/log k).

For the log gap, subtract the minimizing exponent from its expectation. Below k/2 and above the small-prime cutoff, this is f+1−k/p²; above k/2 it is 2f(1−1/p). The small primes have local range at most two and sum to o(k) after weighting by log p. The PNT integrals therefore give the earlier lower-end gap ∫_(0)^1 w(x){1/x} dx, plus 1/2 from the enforced p² hit, totaling 1−γ+log 2. Finally use [Shannon's relative CRT discrepancy](https://github.com/eliottcassidy2000/math/blob/5c2059f166de1853ac4072cc5744fa4a462e26cf/research/erdos-powerful-seam-extreme-residue-atom-asymmetry.md): sum the at-most-one rounding error only over the maximizing or minimizing residues. The relative error on either event is O(W_k/N), regardless of its small probability. Use [Euler's reduced exact minimum period](https://github.com/eliottcassidy2000/math/blob/99b8b7b5987750e68f85045fc3faba3d02f5509d/research/erdos-exact-minimizer-reduced-prime-period.md), with one digit instead of two for p>k/2. Its size is exp((3/2+o(1))k), giving the indicated wider transfer. The new cancellation sharpens the minimum exponent from −k/2+o(k) to −k/2+o(k/log k).

The [repeat-prime seam](https://github.com/eliottcassidy2000/math/blob/83e8ea6cd43f5b51d1742c5c8937a79b180cb039/research/erdos-367-935-exact-prime-seam-and-density-bound.md) distinguishes p from p²; the [finite-depth dyadic maximizer](https://github.com/eliottcassidy2000/math/blob/1769331fa80b73ac158f2a9122cc263fbc9587e7/research/markoff-dyadic-finite-depth-maximizers-resonance-deficit.md) distinguishes an exact optimum from an endpoint limit; and the [overlap module for signed cycles](https://github.com/eliottcassidy2000/math/blob/b5073ab7f42cf741973c39b90179fb0eb3b241/research/koizumi-universal-cycle-holonomy-integral-seam-module.md) motivates retaining the extra local digit instead of pricing only a residue. This is an asymmetry of the conversion factor, not of the original pointwise powerful-part upper bound.
