# Unmarked eta cells: sharp zero and order reads without primitivity

The [primitive common-scale decoder](https://github.com/eliottcassidy2000/math/blob/52e99c2ae193cd07aa9b321e66bf764155642605/research/gilbreath-eta-projective-blind-anchor-sharp-radius.md) recovers bounded integer amplitudes under a gcd-one promise. That promise is unnecessary for the zero set or the weak order of the entries. These have larger sharp radii than full primitive recovery, and keep genuinely relevant features of deep absolute-difference rows.

Let x be a **nonzero** vector in {0,...,K}^n with n≥2, K≥1. Observe Y=s(x+e) with unknown common s>0 and ||e||∞≤ε. No gcd promise. The sharp uniform radii, with strict inequality required, are
```
recover the support (zero vs. nonzero)             1/(K+2)
recover all weak pair orders, including equality   1/(2K+1)
preserve a known-strict pair's sign in the read    1/2 .
```

**Support.** Put M=max Y_i>0. A zero coordinate has Y_i/M≤ε/(1−ε), while a positive coordinate has Y_i/M≥(1−ε)/(K+ε). The intervals separate exactly at ε<1/(K+2). The sharp collision is between (0,1) and (1,K). At ε=1/(K+2), in the projective pair test of the source, choose u=1−ε; the two residuals are −ε and +ε. Each vector is nonzero and both are valid without a gcd promise.

**Weak order.** The source's pair-separation formula applies without assuming primitivity: the two noisy rays can intersect only at error at least
```
|x_i y_j−x_j y_i| / (x_i+x_j+y_i+y_j)
```
for every indicated coordinate pair. If x_i=x_j=k≥1 while y_i,y_j differ, this lower bound is at least k/(2k+2K−1)≥1/(2K+1). If x_i=x_j=0, a strict comparison in the other vector creates a support change, already excluded at this error. If the two vectors have opposite strict comparisons, the same read is impossible at ε<1/2: each genuine difference has magnitude at least one while its perturbation has magnitude at most 2ε. The sharp weak-order collision is between (1,1) and (K,K−1); the pair formula gives exactly 1/(2K+1). The sharp strict-sign collision at ε=1/2 is between (1,0) and (0,1). Padding by zeros extends the examples to all dimensions.

A zero vector must be excluded: when the scale is arbitrary its error alone can imitate arbitrarily small nonzero observations. In the eta application, one fresh transformed gap can certify nonzeroness of the joint vector, without giving any numerical ordinary gap or prime mark; a deep-only bank can use another source of that promise if available. The separation constants above are for the real-valued bounded-noise model, not claims of exact prime-generated collisions at those radii.

## Unconditional density-one application to deep eta cells

Take a length-t prime cone above 3, and choose an arbitrary supplied set of positive-depth eta cells in it. Define Y=24 D^j Q by those cells, x=D^j p/2, and s=4 times the *unread* central prime value. Apply the [one-center square-root Pascal estimate](https://github.com/eliottcassidy2000/math/blob/5982db16688ec19353ca485f9abb842d379f3cc4/research/gilbreath-eta-central-density-one-square-root-pascal.md) in the proof, not in the decoder. For all but O(1/B) of starts in [X,2X], the physical span is O(B t log X) and the uniform scaled noise is
```
ε ≪ B² (log X)² 2^t sqrt(t) / X.
```
The first assertion is Markov on sliding spans, and the second is Markov on the weighted first-moment statistic from that proof. Positive-depth absolute differences never exceed the largest original gap, so one public deterministic bound K≪B t log X covers all selected half-heights on that retained set; take its absolute implied constant into the decoder. Therefore, for ℓ=log₂ X and a sufficiently large absolute C, the same O(1/B) exceptional fraction gives recovery of the zero set and all weak orders when
```
t ≤ floor(ℓ − (9/2) log₂ ℓ − 3 log₂ B − C),
```
on supplied nonzero banks, without a stored prime value, starting index, or gcd-one promise. This distinguishes the noisy-ray radius from the [two-fresh-gap inverse](https://github.com/eliottcassidy2000/math/blob/45afe08d91dfa0f8df66d90b740842a032f0b7b5/research/gilbreath-eta-two-gap-unmarked-prime-reconstruction-through-64-bit.md), which gets all ordinary values but requires more first-row information. Strict comparisons known a priori not to be ties have the larger 1/2 radius and keep the 5/2 log-log depth coefficient.

The lack of a universal primitive promise is a real obstruction on actual prime inputs. [Shiu's strings of congruent primes](https://www.cambridge.org/core/journals/journal-of-the-london-mathematical-society/article/abs/strings-of-congruent-primes/72849BC6261272AEC21BBEA94E2CAFBE) supply arbitrarily long consecutive blocks in residue 1 modulo 2d, for each fixed d≥2. Every ordinary half-height at every positive depth in those blocks is a multiple of d. This does not estimate how often that obstruction occurs at growing depths; it rules out changing a marked decoder into a uniform gcd-one decoder by mere appeal to consecutivity. Recovering amplitude or proving the prime-2 leading wall remains separate.
