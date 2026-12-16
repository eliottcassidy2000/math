# Factorial moments constrain the binary prime plateau just above the log scale

Assume RH. Write ℓ=log X and let C_H(L)=(ℓ/H)(π(L+H)−π(L)) for integer L in [X,2X]. Average either over all integer starts or over any one fixed class modulo 8. For each fixed integer k≥2, uniformly along H/ℓ→∞ and H≤ℓ²,
```
 ||dist(C_H,{0,4})||₂ ≫_k (H/ℓ²)^(k/(2k−2)).
```
In particular k=2 extends the range of the [two-strip mean-square argument](https://github.com/eliottcassidy2000/math/blob/134384a9a6b24a07acdec206347c71893234c1f9/research/ramanujan_gilbreath_square_log_binary_plateau_obstruction.md) from H/ℓ^(3/2)→∞ to H/ℓ→∞. At H=ℓ^(3/2) the k=3 bound is a constant times ℓ^(−3/8); every fixed larger k approaches exponent −1/4. The constants are not asserted uniform in k.

## Price a large strip jump, not the variance of a strip

Let Z_h count primes in any moving end strip of length at most h whose offset is O(ℓ²) from L. The unconditional fixed-k upper sieve and the average of the singular series give
```
 E (Z_h)_k ≪_k (h/ℓ)^k,
```
where (z)_k is the falling factorial. Indeed expand into ordered *distinct* prime offsets and apply equations (3)–(4) of [Gallagher, On the distribution of primes in short intervals](https://doi.org/10.1112/S0025579300016442). Translate the full prime-count range into [1,3X] and the offsets into [1,h]; this keeps the tuple differences and singular series unchanged. For a fixed residue class of starts the nonnegative sum is at most a bounded multiple of the all-starts bound. If h is small, use the finite values of the same singular-series sum. These inputs do not use a prime-tuple asymptotic.

Put J(L)=4·1_(C_H(L)>2) and e=||C_H−J||₂ on the chosen start set. For a shift t≤h preserving that set's phase, a change of label forces either endpoint's rounding error to be at least 1, or |C_H(L+t)−C_H(L)|≥2. In the latter case at least one end strip has at least 2H/ℓ primes: the raw increment is the incoming count minus the outgoing count. Since H/ℓ→∞, the falling factorial of such a count is ≫_k (H/ℓ)^k. Markov on the factorial moment gives
```
 Pr(J(L+t)≠J(L)) ≪_k e² + (h/H)^k + O(ℓ²/X).
```
The boundary term is from shifting the sampling range by O(ℓ²); the bad-error part only uses a probability, not a translated unbounded moment. Crucially there is no diagonal O(ℓh/H²) term. It corresponds to singleton prime events, which cannot cause a large threshold jump.

## Chain the jumps and use a wider average

Fix K on the order of Aℓ², with A a sufficiently large absolute constant. For t≤K in the period of the phase, subdivide into at most O(K/h) shifts of length at most h preserving the phase. Boundary effects even after this many shifts are negligible. Thus
```
 sup_t Pr(J(L+t)≠J(L)) ≪_k (K/h)e² + K h^(k−1)/H^k + o(1).
```
Take h on the order of η H (H/K)^(1/(k−1)), rounded down to a multiple of 8 on the phase. It tends to infinity since k≥2 and H/ℓ→∞. Choose η sufficiently small depending on k. Then the second term is small; the first is small if e is less than a sufficiently small multiple of (H/K)^(k/(2k−2)).

On the other hand, the average of C_H(L+t) over all integer shifts 0≤t<K is the average of C_K(L+s) over 0≤s<H by interchanging sums. [Selberg's RH mean-square estimate](https://doi.org/10.1017/S1446788723000113) makes its L² distance from 1 at most 1/4 for large A and X, by Minkowski. The integer and ordinary-prime-count conversions are as in the cited earlier plateau argument. Restricting the starting addresses to a fixed phase costs a bounded factor in the squared mean; increase A first to absorb it. If the shift average uses only multiples of 8, its pointwise difference from the all-integer average is O(ℓ/H) by grouping blocks of eight (take K a multiple of 8). This is o(1), enough here even if it is larger than the final quantitative bound.

The same moving average is within e+4 sqrt(sup_t Pr(J(L+t)≠J(L)))+o(1) of J(L) in L². This uses Minkowski and the fact that translating a phase-preserving average of the defect changes its squared mean by O(ℓ⁴/X). If both right-hand terms were sufficiently small, it would contradict the distance-from-1 estimate because |J−1|≥1 pointwise. This yields the claimed lower bound.

The improvement is at decaying scales: it **does not** give a positive asymptotic lower bound at a fixed strictly subquadratic exponent, and it does not lower the first-moment constant 12 or bound individual prime gaps. It is an obstruction to a quantitatively accurate plateau, not a Gilbreath proof.
