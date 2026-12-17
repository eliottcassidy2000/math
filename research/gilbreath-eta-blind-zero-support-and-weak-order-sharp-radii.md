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


## Sharp thresholds with a coarse scale band

Suppose now that the unknown scale belongs to a supplied interval [L,U], with ratio ρ=U/L. Unlike the fully blind decoder, this uses a scale band, but still not the exact scale, input location, or a primitive-vector promise. Two vectors x,y can return the same observations at relative noise radius ε exactly if for some r∈[1/ρ,ρ] every coordinate satisfies |r x_i−y_i|≤(1+r)ε. This is just intersection of the two possible observation intervals coordinate by coordinate; any such r is a ratio of scales in the band.

* Zero support has sharp radius 1/(1+min(ρ,K+1)). The scale interval forces a zero-versus-positive coordinate to cost at least 1/(1+ρ). The fully blind theorem supplies the other lower bound. For equality use x=(0,1), y=(1,k), with r=min(ρ,K+1) and integer k∈[1,K] within 1 of r.
* With ρ=2, weak order including ties has sharp radius k/(6k−1) for k=floor(K/2)≥1, and 1/3 at K=1. Indeed, opposite strict orders cost at least 1/2 on subtracting the coordinates, and a tie of two zeros versus a strict order costs at least 1/3 by the support result. For x=(a,a) with a>0 and y=(b,b+d) with d≥1, the residual is (d/2+|ra−b−d/2|)/(1+r). If d≥2 it costs at least 1/3. If d=1, the residual decreases up to r=(b+1/2)/a and increases thereafter; if this center is outside [1/2,2], the clipped residual is at least 1/3, since at 2 the distance is at least 1/2 and at 1/2 the numerator is at least 1/2. For centers inside the interval the cost decreases as the center increases. For a≤k the largest possible center is ≤2−1/(2a)≤2−1/(2k); for a>k it is ≤(K−1/2)/(k+1)<2−1/(2k). The extremal pair is (k,k) versus (2k−1,2k). At K=1, (0,1) versus (1,1) attains 1/3, and alternate strict order costs at least 1/2.
* Exact amplitude has a different threshold. For K≥2 the sharp radius is max(0,(K−ρ(K−1))/(1+ρ)). At a differing coordinate swap vectors if needed so the coordinate of y is b+1 or larger with x-coordinate b≤K−1. The normalized residual is then at least (K−ρ(K−1))/(1+ρ) if this expression is positive. The distinct collinear inputs (K−1,0) and (K,0) attain the result at r=min(ρ,K/(K−1)). At ratio 2 not even noiseless data suffice for general amplitude.

For any bounded ρ, the zero and weak-order radii are bounded away from zero uniformly in K: use 1/(1+ρ) for zero support, and 1/[2(1+ρ)] for a strict gap versus a tie. Thus if a coarse height band is known, both properties recover with the 5/2 log-log depth coefficient in the above density estimate, consistent with the [independent projective decoder](https://github.com/eliottcassidy2000/math/blob/227d1d4f148a470460305b7f2b963f63dae7e2fe/research/gilbreath-eta-address-free-integer-relation-and-projective-decoder.md). The sharp constants describe the bounded-height vector noise model; they are not asserted sharp over actual prime gap banks. A finite check over K=1,…,14 compared 22,050 ordered pairs of sorted two-coordinate vectors for the factor-two thresholds, testing band endpoints and the intersections of the signed residual lines.
