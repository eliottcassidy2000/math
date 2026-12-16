# Persistent mod-3 table blocks have orbit-range exponent 0.629127...

Let T_s be the signed shortcut, s=±1. Call a segment *marked* if successive odd shortcut times are separated by an odd number of steps. Leading and trailing incomplete gaps are unrestricted. This is the language of a single mod-3 common quotient across its odd-source table labels: for each odd-to-odd step of length j, the target label is divisible by 3 iff j is odd, by 2^j m_end=3m_start+s(2^j+1). To get all labels marked, include the mod-3 condition at the first odd source. We prove the bound for the language, without requiring that first condition.

For **any nonrepeating finite or infinite marked segment**, uniformly over its starting value and length, the number of its heights in any translated interval of length X is
```
O(X^theta / sqrt(log(2X))),
a = log_3(2),
theta = (1+a)/2 * H_2(2a/(1+a)) = 0.629127435969...
```
Here H_2 is binary entropy. This improves the unfiltered [fixed-time translated-interval exponent 0.949956](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) only on marked blocks. It also differs from the [Fibonacci 0.69424 seed count](https://github.com/eliottcassidy2000/math/blob/dc87aebfd97b84139451de9317cf4791fabf5400/research/ramanujan_collatz_mod3_persistent_golden_language.md): this estimate uses distinct heights of the **same orbit segment**. The earlier [individual-orbit note](https://github.com/eliottcassidy2000/math/blob/0872c84b679ab2d631a4c0ca3d7961eb99b130d0/research/collatz-individual-orbit-power-sparsity-from-parity-survival.md) identifies the collision obstruction for variable stopping times. We retain fixed times throughout. The argument also does not invoke [Tao’s first-passage stabilization, Proposition 1.11](https://arxiv.org/pdf/1909.03562): there first passage transports a probability distribution between height scales, while here the required transfer is a pointwise injection along one segment.

## Exact coefficient at a given number of odds

For a k-bit word with o≥1 ones, interior zero runs are even. Give the leading and trailing gaps remainder bits u,v∈{0,1}. Once these remainders are set, all remaining zeros are dimers distributed among the o+1 gaps. With D=(k−o−u−v)/2 a nonnegative integer, the count is binom(o+D,o). Sum this over u,v (and count the all-zero word separately). Thus the count is at most 4 binom(floor((k+o)/2),o).

For o≥a k−d with fixed d, this upper binomial tail is geometric on each parity of o. Indeed, stepping o→o+2 increases the upper index by one and decreases the complementary index by one, giving ratio (floor((k+o)/2)+1) floor((k−o)/2) / ((o+1)(o+2)). Its limiting value is (1−r²)/(4r²) at r=o/k, uniformly below one when r≥a−o(1), since a>1/√5. Stirling at the first relevant terms gives O_d(2^(k theta)/sqrt(k)), including parity and rounding.

## Recycle the interval capacity

Take k=floor(log₂ X). Each high-odd word has at most two starting representatives in a length-X interval (using half-open intervals). Thus o>a k−d costs O_d(X^theta/sqrt(log X)). Omit the last k vertices of a finite segment, at cost at most k. On every remaining cohort of exact odd count o the common affine multiplier is 3^o/2^k and every offset has magnitude at most (3/2)^k. The images stay inside the same marked segment, injectively, in one translated interval of length at most
```
X*3^(-d-j) + C X^gamma,
j=floor(a k-d)-o≥0,   gamma=log₂(3/2)<1.
```
Let Φ(X)=X^theta/sqrt(log(2X)). For fixed gamma<eta<1, cohorts with linear term at most X^eta cost at most O(log X) times the induction constant times Φ(C'X^eta), which is little-o of Φ(X). For larger cohorts their lengths are bounded by 2X*3^(-d-j), and their normalized cost is at most an eta-dependent constant times the induction constant times sum_j (2*3^(-d-j))^theta. For large fixed d this sum is small enough to absorb, as is the small-cohort term for large X. Every target interval is smaller than X. A uniform induction (including arbitrary translation and segment length) closes by absorbing the high words, last k positions and bounded X. This transfers the narrower budget only after checking that the full images stay on the named original segment, just as an abstract address restriction does not by itself tell how many image sites there are.

## Consequence and open boundary

If an escaping orbit eventually keeps the mod-3 mark, count heights in its marked tail and compare height with its bare shortcut multiplier A_j using the [signed table product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md). The multiplier exceeds j^beta at density-one times for each beta<1/theta=1.589503..., and at beta=1/theta admits an extra factor (log j)^c for c<1/(2theta). The estimate also holds directly for heights, without that product. This does not prove that the marked escape is impossible and places no improved bound on a general orbit with frequent mark losses. A next test is to count words with a small positive density of off-mark arrivals using the same zero-run coefficient, while paying explicitly for the times an image would leave such a designated block.

Replay: the exact coefficient formula was checked on all 262,142 binary words of lengths 1 through 17.
