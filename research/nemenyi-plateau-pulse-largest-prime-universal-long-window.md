# Every odd-prime plateau bank eventually has a largest-clock distance law

Extend [Fermat's exact 5/7/11 fault windows](https://github.com/eliottcassidy2000/math/blob/d56eb427e406f9ccc7a4df34d5daf9f0beb1150e/research/fermat-triangular-plateau-all-prefix-distance-and-mixed-fault-budget.md). Let a nonempty bank of k distinct primes ≥5 carry the XOR of two adjacent pulses on each prime's cyclic clock. Each slot has unknown starting phase; optionally it may be absent. Let P be the largest prime, and Q the second largest when k≥2. Define
```
δ = 2/P                               (k=1),
δ = min(2/P, 2/Q−2/P)                  (k≥2),
E = (9^k−1)/2.
```
For every n with nδ > E+1, write n=Pq+r, 0≤r<P. The minimum consecutive-window Hamming distance is exactly
```
2q + 1[r≥P−2]       (all slots active),
2q + 1[r≥P−1]       (absence allowed).
```
The size threshold here is a uniform sufficient bound, not optimized for 5/7/11. It uses at most a quadratic factor in the largest prime times a factor depending only on the number of slots; it does not require scanning their common period.

## The exact two smallest distinct period densities

Subtract two allowed inputs. The p-slot difference has weight w_p=0,2,4. By CRT its XOR density is ρ = (1−∏_p(1−2w_p/p))/2. The least nonzero density is 2/P and occurs only from a single changed slot, of weight two at P. The next distinct density is 2/P+δ. To check this, for a positive product with every factor nonnegative, two changed slots give product at most (1−4/P)(1−4/Q), smaller than the single change at Q. A single weight-four change has best possible product 1−8/P (which is a valid signed factor even when negative). A negative product cannot beat the single change of weight two at Q when Q exists. A positive product involving negative factors needs both 5 and 7 changed with weight four, in which case its magnitude is at most 3/35, also smaller than 1−4/Q. Every candidate for the stated second density is attainable with a legal adjacent-pulse pair. For k=1 a single weight-four change gives the asserted gap directly.

## A prefix bound without enumerating phases

For each nonempty subset I of slots, their simultaneous ones occupy ∏_(p∈I) w_p residue classes modulo ∏_(p∈I) p. The count in any consecutive window differs from its length times the density by at most that number of residue classes. The integer formula for XOR is the sum of these intersection indicators with coefficients (−2)^(|I|−1). Thus the window distance differs from nρ by at most
```
(∏_p (1+2w_p)−1)/2 ≤ E.
```
In particular every nonsparsest difference has distance at least n(2/P+δ)−E, strictly greater than 2n/P+1 in the stated range.

Among sparsest differences only the P-clock changes. A weight-two active-versus-active difference consists of two marks at circular gap 2 (complementary gap P−2). With absence allowed there is also a pair at gap 1, giving a longer blank run. For either pattern a full clock turn contributes two marks; the residual interval can avoid both up to length P−3 or P−2 respectively, and one is enough thereafter. Rotating the two marks attains these bounds. This supplies the displayed formulas and all sufficiently long mixed fault budgets by requiring distance ≥2e+s+1 for e wrong bits and s announced erasures. It prices reads from a given binary plateau tape, not computation of the tape from a group presentation.
