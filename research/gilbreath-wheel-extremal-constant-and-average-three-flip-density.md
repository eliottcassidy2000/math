# Sharp liminf constant and typical three-flip density on odd wheels

Let R(D) be the fraction of endpoints with a full-wheel reset using at most three flips, for odd D≥11. Use the [closed CRT histogram](https://github.com/eliottcassidy2000/math/blob/d8d86ad2f9d999a80a8e1266a539b59fd290d8f3/research/gilbreath-all-odd-wheel-closed-flip-histogram.md) and [Euler's sharp order estimate](https://github.com/eliottcassidy2000/math/blob/1f8cd0ea337addcca7e1126ff0ba5a0264afad82/research/gilbreath-wheel-four-flip-almost-all-endpoints-sharp-extremal.md). The extremal and average constants differ sharply. Put K=∏_{p≡2 mod3}(1−p^−2)^−1, **including p=2**. Then
```
liminf_{D odd →∞} sqrt(log log D) R(D)
  = (5/4) sqrt(e^(-γ) π K / (2 sqrt(3))).
```
Among odd wheels at most X, the mean of R(D) equals
```
(23/24) ∏_{p≥5, p≡2 mod3} [1−1/((p+1)(p²+1))]
  + O(sqrt(log X)/X).
```
Also the natural density within odd wheels of R(D)=1 is 8/(9K).

## The extremal constant, and exactly when it is approached

Write U(D) for the fraction admitting some triple without the distinctness restriction. From the earlier count, R(D)=U(D)+O(1/D), and
```
U(D) = u_3(v_3(D)) ∏_{p≥5 inert, a=v_p(D)≥2}
           [p/(p+1)] [1+p^(−2 floor(a/2)−1)]
where u_3(0)=1 and u_3(a)=5/6+1/(2·3^(a+1)) for a≥1.
```
Put y=log D. The sum of 1/p over prime divisors p>y is O(1/log y), since their number is at most log D/log y. Dropping their reciprocal contribution changes the product by 1+o(1), uniformly. The factor u_3 is bounded below by 5/6, and the product over selected inert primes ≤y is at least the product over all of them. Hence the liminf is bounded below by the limiting product with all small primes and the factor 5/6.

For the reverse direction take D_y=3^a·∏_{5≤p≤y, inert}p^a with a=ceil(log y). The exponent correction tends to 1 by domination by Σ_{p≥5}p^−3, and u_3(a) tends to 5/6. The prime number theorem in this fixed progression gives log D_y∼ay/2, so log log D_y∼log y. This attains the lower constant.

To evaluate it, let P_i(y)=∏_{p≤y, p≡i mod3}(1−1/p), i=1,2. [Mertens in progressions and the character Euler product](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) give P_1P_2∼(3/2)e^−γ/log y and P_2/P_1→L(1,χ_−3)/K. The elementary value L(1,χ_−3)=π/(3sqrt(3)) follows by integrating (1−x)/(1−x³) from 0 to 1. The product of p/(p+1) over p≤y inert p≥5 equals (3/2)P_2(y)K_y, where K_y truncates K and 3/2 removes the p=2 factor. Multiplying by 5/6 gives the stated answer.

More precisely a sequence of odd D tending to infinity reaches the liminf constant iff:
1. v_3(D) tends to infinity;
2. v_p(D) tends to infinity for every fixed inert p≥5;
3. Σ_{5≤p≤log D, inert, v_p(D)<2} 1/p tends to zero.

Indeed, divide by (5/6) times the full truncated inert product through log D. Apart from a factor 1+o(1), the ratio is a product of three factors ≥1: the ramified excess, the exponent correction at selected primes, and the missing-prime penalty ∏(1+1/p). For the exponent factor, pointwise convergence plus the summable p^−3 bound proves sufficiency. Necessity uses the nonnegative log of every factor, plus condition 3 ensuring each fixed p is eventually selected. In particular squaring all available inert primes reaches the right order but leaves a nontrivial constant penalty, even if one supplies the ramified factor.

## Average, including the rounding error

Write U=1*g on odd integers (Dirichlet convolution with the constant-one function). The local differences are g(3^a)=−3^−(a+1) for a≥1, and g(p^(2t))=−(p−1)/p^(2t) for inert p≥5 and t≥1; all other prime-power differences vanish. For each odd d, the fraction of odd integers ≤X divisible by d is 1/d+O(1/X). Inserting the convolution therefore yields ∏_p(1+Σ_a g(p^a)/p^a), with error O(sqrt(log X)/X): the absolute partial sum of g is bounded by a constant times ∏_{p≤sqrt(X), inert}(1+1/(p+1))=O(sqrt(log X)), and partial summation bounds the omitted weighted tail by the same quantity divided by X. At 3 the geometric series contributes 23/24. At inert p≥5 it contributes 1−(p−1)/(p^4−1), as claimed.

For the actual R(D), the distinctness correction is O(1/D), but it is nonzero only if every prime-power factor belongs to the C/P columns of the histogram. Such D are supported on inert primes together with 3 and 7, with the inert primes occurring only to the first power; the possible powers of 3 and 7 are bounded by 2 and 1. Thus the total correction for D≤X is O(∏_{p≤X, inert}(1+1/p))=O(sqrt(log X)), not O(log X). Omitting D<11 changes the mean only by O(1/X).

Finally U(D)=1 iff 3∤D and p²∤D for all inert p≥5. These conditions have density (2/3)∏_{p≥5,inert}(1−p^−2) among odd D, by CRT and the summable tail Σp^−2. The difference between U=1 and R=1 tends to density zero: a split prime ≥13 gives local distinctness for every endpoint, and the odds with none of these primes have density zero by divergence of their reciprocal sum. Substituting K gives 8/(9K).

Archive routes: the [Pincherle and Mertens session](https://github.com/eliottcassidy2000/math/commit/ef4228d223195223ea96cb97bcd096113bc0ce81) suggests finite differences rather than values (here local exponent differences give the convolution); the [outer Poisson clocks](https://github.com/eliottcassidy2000/math/commit/6b54811a96467a7be587cb1b56db547688cecfe5) suggest charging the sparse correction only on the support that can carry it; the [two-scale Gaussian overlap](https://github.com/eliottcassidy2000/math/commit/b3c6a0ff61372b47ca814e1b7c512d64a77c6657) uses an independent prime environment to decouple typical behaviour from a specifically optimized rare configuration. None of the resulting constants is a prime-label density or a proof of Gilbreath.
