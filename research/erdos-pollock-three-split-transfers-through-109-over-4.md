# Three split transfers clear the Pollock band through 109/4

[Hardy's four-transfer cover](https://github.com/eliottcassidy2000/math/blob/34f552cc13a29d6bbe2d9d4b5731382ae8475e3b/research/hardy-pollock-four-transfer-cover-beyond-27.md) asks whether three suffice. **Yes:** if the positive Eisenstein norm parameter Q=x²+3y², with x,y of the same parity, is divisible by **7·13·127 = 11557**, then Q ≤ (109/4)a² guarantees a representative with |x|<a and |y|<3a. The three primes are distinct; no lower bound on the positive integer center a is needed. This is the same split-center chart, with positivity only, not a claim of distinctness or full Pollock coverage.

## Seven-angle changes actually give eight phases

Permitting one factor transfer at each prime, use generators (4+2√−3)/2, (7+√−3)/2 and (19+7√−3)/2 of norms 7, 13 and 127. The three step angles modulo 60°, to six decimals, are 21.786789°, 27.795772°, 5.085848°. Any actual allocation supplies a translate of the eight subset sums: the conjugate-prime allocation can take one of two consecutive levels independently at each of these primes, irrespective of any remaining factors.

At the upper endpoint let L=arctan(1/√108) and U=arctan(2/√105). A phase whose distance from vertical is in (L,U) clears both strict walls there, and works for every smaller radius too. Each candidate direction t yields two open intervals of length U−L on the phase circle, with left endpoints t+L and t−U. So it suffices to bound the largest circular gap between the 16 left endpoints.

## One-sided rational certificate

The sorted left endpoints in degrees have the following floors after multiplication by 1000:
```
164  5496 10582 10742 15828 16751 21837 27283
32369 33292 38377 38538 43624 48955 54041 55078
```
They can be certified with alternating bounds on arctangent, without trusting rounded angles: bound each arctangent by the odd/even partial sums through 39/40 terms. For the step angles use respectively twice the arctangents of √3/2, √3/7, 7√3/19, subtracting 60° in the first and last. For degrees and radicals use 3.14159265358979 < π < 3.14159265358980 and 1.73205080756887 < √3 < 1.73205080756888; bound √105 and √108 by flooring the scaled integer square roots at 14 places and adding one unit. Monotonicity lets one evaluate the polynomials at the bounding arguments, rather than widening them term by term. The same bounds put 1000L between 5496 and 5497 and 1000U between 11044 and 11045. Thus U−L>5.547°, whereas every circular left-endpoint gap is <5.447° (including the wrap, which is <5.087°). The strict slack proves coverage even at the endpoint.

## The two-prime comparison at exactly 27

The full half-box criterion of [Weil](https://github.com/eliottcassidy2000/math/blob/1fcc68ce8865412330db6111014f6674d7008979/research/weil-pollock-hexagonal-27-boundary-sharp-six-half-allocations.md) handles all mixed profiles except two single primes. At 27, fold their step angles to 0<α<β<30° and set θ=arcsin(1/√27). The exact test for those two named primes is simply **α<θ or β−α<θ**. The sum step cannot rescue a failure: if β−α≥θ then α+β≤2β−θ≤60°−θ, and if α≥θ then the unwrapped sum is no help either. This is a triangular forbidden region. Under a uniform pair of independent folded angles its relative area is (1−θ/15°)², about 0.0677. That is a geometric benchmark, not a prime-density claim.
