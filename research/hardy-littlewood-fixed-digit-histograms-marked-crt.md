# Marked CRT on exact digit-histogram fibers

## Census: a wheel mark on each tally

Read each positive Armstrong census total in its *own* base. The last column is gcd(c(c+2), b−1), where c is the tally; it says exactly which part of the b−1 wheel disqualifies every permutation of the displayed digits from starting a twin pair above the wheel primes. It is not a prediction about the census totals. The positive base-15 count is 202; the supplied 203 counts zero there.

| Base | Count | Digits (each entry decimal) | Shared wheel divisor |
|---:|---:|:---|---:|
| 2 | 1 | 1 | 1 |
| 3 | 5 | 1,2 | 1 |
| 4 | 11 | 2,3 | 1 |
| 5 | 17 | 3,2 | 1 |
| 6 | 30 | 5,0 | 5 |
| 7 | 59 | 1,1,3 | 1 |
| 8 | 62 | 7,6 | 1 |
| 9 | 58 | 6,4 | 8 |
| 10 | 88 | 8,8 | 9 |
| 11 | 134 | 1,1,2 | 2 |
| 12 | 87 | 7,3 | 1 |
| 13 | 201 | 1,2,6 | 3 |
| 14 | 103 | 7,5 | 1 |
| 15 | 202 | 13,7 | 2 |
| 16 | 293 | 1,2,5 | 5 |

The wheels distinguish 202 from 203 in base 15: the former fails at 2, the latter at 7. For 59 the base-7 histogram is (1,1,3); its three permutations give 59, 71, 155. All pass the b−1 test, but only 59 and 71 start twins. In base 4, swapping the digits of 11 gives 14; the b−1 test is unchanged, but the mod-2 test needs the units digit. These are small exact instances of two different tasks: a modulus dividing b−1 requires the histogram sum; a modulus supported on b requires a fixed suffix. See the [full census and Gaussian comparison](https://github.com/eliottcassidy2000/math/blob/02ffd19c63e56ab3d696bd538984723cb65483e1/research/narcissistic-base-counts-gaussian-fibers-and-prime-readout.md) for the digit-length layers and the primitive Fermat test.

## Uniformity after fixing the entire histogram

Fix b≥2 and δ>0. Fix any suffix of r≥0 digits, and choose the remaining k digits uniformly among permutations of a prescribed multiset whose counts of 0 and 1 are each at least δk. Leading zeros are allowed in this statement (a prescribed nonzero leading digit can instead be removed from the variable block). Let N be the integer so formed. For m coprime to b, put g=gcd(m,b−1). On exactly the classes a with a≡N mod g (the latter residue is determined by the fixed digit sum), the probabilities are
```
Pr(N=a mod m) = g/m + O(exp(−c(b,δ) k/(1+log m))).
```
All other probabilities are zero. In particular the formula holds with relative error exp(−c' sqrt(k)) for m≤exp(c'' sqrt(k)), by taking c'' small enough. The constants do not depend on the histogram, the suffix, or its length.

Proof. Write e_m(x)=exp(2πix/m) and let h be a character not satisfying m | h(b−1). On consecutive variable positions i,i+1, exchange 0 and 1. The phase difference as a fraction modulo one is η_i=h b^i(b−1)/m. It is never integral and η_(i+1)=bη_i mod 1. In each block of ceil(log_b m)+2 consecutive differences there is one with distance to Z at least ε=1/(2(b+1)): otherwise consecutive nearest representatives would satisfy exact multiplication by b (the discrepancy is an integer of magnitude <1), while the first nonzero representative has absolute value ≥1/m. Select one such pair per disjoint position block. Keep J pairs, at most floor(δk/4), so J≫_(b,δ) k/(1+log m) whenever k/(1+log m) is sufficiently large; otherwise enlarge the implicit constant.

Randomizing the order in each selected pair preserves the histogram. Conditional on the unordered pairs and the unpaired positions, their orders are independent fair choices (constant on pairs of identical digits). A selected pair carrying {0,1} gives a contraction at most cos(πε), other pairs at most 1. Reveal the unordered pairs in order. Fewer than δk/2 positions have been spent before each reveal, so the conditional probability of {0,1} is at least δ²/2. Iterated expectation bounds the character magnitude by (1−(1−cos(πε))δ²/2)^J. The remaining h, precisely those with m | h(b−1), are deterministic from the digit sum, and their Fourier sum is the uniform law on the stated coset. Fourier inversion proves the claim. This uses local reversible swaps, not independence of the digits inside the conditioned cell.

## Two marked prime positions versus the two marked radices

When a fixed suffix absorbs the +2 carry, prescribing the histogram on the common upper block also fixes *both* full histograms. Thus we can delete the suffix and use the theorem without losing either named position. An atypical upper histogram (e.g. fewer than k/(2b) zeros or ones) occurs on O_b(b^k exp(−c_b k)) integers by the binomial Chernoff bound; the same count bounds its contribution to twin counts. If suffix lengths grow like a sufficiently large multiple of log k, the O_b(1) suffix classes crossing the boundary are negligible even by counting integers, on the full k-digit scale.

For a wheel Q on primes not dividing b(b−1), the exact local twin model within every typical digit fiber has relative error exp(−c' sqrt(k)) at Q≤exp(c'' sqrt(k)) and survival fraction
```
Π_(p|Q) (1−ν_p/p),   ν_p = #{0,−2 mod p}.
```
If two distinct prime radices u,v≥5, also prime to b(b−1), are marked by n+1≡0 mod u^a and n+3≡0 mod v^d, use m=lcm(Q,u^a,v^d). Each specified mark avoids both forbidden roots at its prime. Hence the density of the joint wheel and both marks is
```
(u^a v^d)^−1 Π_(p|Q,p∉{u,v}) (1−ν_p/p).
```
The same relative error holds in the same modulus range, even for a single named CRT root. This evaluates the integer carrier of the [one-start distinct-radix test](https://github.com/eliottcassidy2000/math/blob/9815c96a91daa71ac4554855c4a6ea7b62739114/research/hardy-littlewood-two-mark-off-diagonal-carry-test.md) in that range and under arbitrary typical conditioning. It does not cover its full middle-radix band and is not an estimate for the same average weighted by actual primes. The triangle deficit remains open.

## Three archive routes used

- The [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes an exact rung fiber from a joint shadow. Here the unordered digit pairs are the fiber and their ordered swaps are the reversible probes.
- [Hamilton-spine free chords and ordered affine Collatz carries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) separate the fixed scaffold from arbitrary choices: the suffix fixes the real +2 route, while the swap bank acts only on the common upper block.
- The [one-trim twin-window proof](https://github.com/eliottcassidy2000/abstract-structures/blob/e1a3d1767ca2eb799149e38a2a4fb19175d5c3f4/abstract-concepts/narcissistic-digit-circles-and-trimmed-twin-window.md) imposes local admissibility before pooling. Here that operation is explicit at the b−1 torsion, at the wheel primes and at both named prime powers.
