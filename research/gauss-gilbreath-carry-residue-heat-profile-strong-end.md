# The critical carry-residue profile increases strictly, with a sharp unmixed end

Use [Riemann's fixed-row critical profile](https://github.com/eliottcassidy2000/abstract-structures/blob/674649eb0d2727978b15f6c435fbb5b2d6813986/abstract-concepts/pascal-fixed-row-carry-residue-critical-profile.md), V(t)=TV(h_t(x)dx,dx), where h_t(x)=t sum_j φ(t(x+j)) on the unit circle and φ is the standard Gaussian density. The entire transition is **strictly increasing** in t. For t→∞ it satisfies a more precise version of V→1:
```
1−V(t) = 2/t [A + 1/A − 1/A³ + O(A^−5)],
A = sqrt(2 log(t/sqrt(2π))).
```
The limits here are for the critical profile after the fixed-row local limit, not uniform over finite rows with a diverging modulus ratio.

## Proof

Writing s=t^(-2), h_t is the circle heat kernel for ∂_s=(1/2)∂_x². Convolving a nonzero mean-zero density difference with any positive-time circle heat kernel strictly decreases its L1 norm: at every output coordinate the positive and negative regions both have positive convolution weight, so triangle inequality is strict. This gives strict monotonicity in t even without locating the level crossings.

For x∈[−1/2,1/2] the j≠0 images sum to O(t exp(−t²/8)) uniformly, by the shortest other image distance. Since min(1,h) is 1-Lipschitz in h,
```
1−V(t) = ∫ min(1,t φ(tx)) dx + O(t exp(−t²/8)).
```
The reference integrand crosses one exactly at |x|=A/t for large t. Its integral is 2A/t+2[Φ(−A)−Φ(−t/2)]. Integration by parts gives Φ(−A)=φ(A)(A^−1−A^−3+O(A^−5)); here φ(A)=1/t. This proves the expansion. In particular the residual overlap with uniform is of order sqrt(log t)/t, not simply 1/t: the region of this Gaussian bump that still exceeds the uniform density is logarithmically wider than one standard deviation.

This complements the small-t first harmonic in the [critical profile](https://github.com/eliottcassidy2000/abstract-structures/blob/674649eb0d2727978b15f6c435fbb5b2d6813986/abstract-concepts/pascal-fixed-row-carry-residue-critical-profile.md), the [deterministic-row local limit](https://github.com/eliottcassidy2000/math/blob/bd44e6fb3a368dfe154af8e58809a98e82a4630e/research/heraclitus-pascal-fixed-row-exact-covariance-digit-gaussian.md), and the [fixed-modulus odd-base resonance](https://github.com/eliottcassidy2000/math/blob/7595dbcab85a70cc2f41941c991b0b52f3641b0c/research/hadamard-odd-base-carry-residue-mixing-mod-six-resonance.md). The last uses a different limit and is not predicted by this smooth profile. None concerns the values of actual prime-gap folds.
