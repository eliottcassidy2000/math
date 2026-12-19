# One admissible progression preserves both untouched probe-blind windows

This is an infinite **conditional** extension of the [small untouched witness](https://github.com/eliottcassidy2000/math/blob/e5e3285a683c173c0ec78f986de6f88850d6db2d/research/littlewood-gilbreath-untouched-prime-probe-blindness.md). Its offsets are fixed: no scaling of the 0/1 cooling threshold and no omitted primes. The hypothesis is the [prime-tuple conjecture for admissible linear forms](https://dms.umontreal.ca/~andrew/PDF/BaltimoreLecture.pdf#page=33), not an assumed distribution of prime gaps in Gilbreath rows.

The two prime lists, each including the actual next prime, are
```
120587 120607 120619 120623 120641 120647 120661
134093 134129 134153 134161 134171 134177 134191
```
The two local right fronts after the penultimate primes are (3,6,1,2,1) and (3,2,1,6,1). The separating half-gap set is {1,5,6,8,9,10,11}. Form the guard set of all non-prime sites in the two closed intervals spanned by the lists, together with every proposed label at a separating half-gap from either base. There are 168 distinct guards. Every guard is already composite. Trial-dividing them gives the following set of smallest prime divisors:
```
2 3 5 7 11 13 17 19 29 31 41 43 53 59 67 71 83 103 109 113 163 223
```
Their product is M=875273172146205945104749921554390. Every translation by Mk (k≥0) preserves the divisor of each guard and leaves each guard larger than that divisor. In particular, if the 14 translated marked labels are prime, there are no additional primes in either window, and none of the seven separating half-gaps proposes a prime at either base.

## Admissibility and conclusion

Write the 14 desired forms as Mk+b, for b ranging over the two lists. If a prime ℓ divides M, none of the constants b is divisible by ℓ: all are primes larger than 223. If ℓ does not divide M, necessarily ℓ>14 because the six primes up to 14 all divide M. There are then at most fourteen forbidden classes of k, not enough to cover all classes. The forms are distinct and have positive slope. Hence there are infinitely many good translations under Dickson's conjecture. Both local rows keep exactly the same heights, mod-4 masks, common actual next half-gap 7, and equality of first-cooling answers on the union of their prime-valued probes. With a quantitative Hardy–Littlewood asymptotic for these forms one gets a positive constant times T/(log T)^14 for k≤T.

The general reusable step is to fix *both* finite windows and the entire finite set of hypothetical labels on which they differ, and then preserve every composite guard before testing prime admissibility. It proves neither the prime-tuple conjecture nor any failure of the full anchored prime-2 wall. An unconditional repetition would need more than showing one or many of the marked labels are prime.
