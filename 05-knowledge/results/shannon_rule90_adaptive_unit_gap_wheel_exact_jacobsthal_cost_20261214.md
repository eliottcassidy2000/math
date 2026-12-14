# Adaptive unit-gap Rule 90 writes are priced by a two-form Jacobsthal gap

Extends [the sharp fixed-codebook wheel repair](https://github.com/eliottcassidy2000/math/blob/409ed7855aa864e96312ee0caf1de869f2e539b3/research/gilbreath_half_lattice_rule90_unit_gap_wheel_repair_20261214.md). The adaptive writer keeps the same physical marked rail, and changes only how far out a one is written. This is an exact wheel-admissible construction, not a consecutive-prime occurrence theorem.

Let Q>=3 be odd squarefree. The marked half-gaps alternate 1 and 1+B with B positive even. Between marks use the midpoint m=1+B/2 for zero and m+kB for one, where the positive integer k is now chosen at that position. The all-zero word of arbitrarily large length forces B≡−2 mod Q by the earlier four-gap advance. Use the minimal such B=2Q−2. Changing the positive k does not alter the write: the opposite height is outside the two mark heights, and is in the same half-lattice class as the midpoint. After two ticks the marked rail is the programmed binary tape and both rails lie on the B-lattice.

## Exact state graph and optimal cap

Let s_j be the source residue just before marked gap j (j=0 initially). Since the two marked gaps are congruent to ±1 and the midpoint is congruent to zero, the update is
```
s_(j+1) = s_j + 2(−1)^j − 4k_j mod Q,    k_j=0 for a zero bit.
```
Remove the alternating offset by writing r_j=s_j−(1−(−1)^j) and then r_j=−4a_j. The source residues just before and after mark j are r_j and r_j+2 in some order. Thus the exact invariant is
```
a_j in S_Q = { a mod Q : gcd(a(2a−1),Q)=1 },
a_(j+1) = a_j+k_j mod Q.
```
The unmarked gap has no internal source label. An odd representative of the initial source phase always exists because Q is odd.

Extend S_Q to an increasing periodic list on Z. The least universal upper bound on a one-write k is the **largest cyclic gap** G(Q) in this list. Sufficiency is to advance to the next safe state on every one, regardless of the future; on a zero stay. Starting from any fixed safe state works. For necessity, the all-one word gives an increasing lift of a path with jumps in [1,K]. A largest forbidden gap must eventually be crossed, requiring K>=G(Q), even when the start can depend on word length. With K<G(Q), cut the safe list at every gap bigger than K. A word is encodable exactly when its number of ones is no greater than the largest such run size minus one; zeros do not affect the rule.

## Exact total span and a cheap universal estimate

Write the cyclically indexed safe list a_i with a_(i+M)=a_i+Q and M=product_(p|Q)(p−2). A word with w ones at a fixed start a_i has smallest possible sum of high-write multipliers a_(i+w)−a_i. Any increasing lift must visit at least w later safe sites; the next-safe writer attains equality. With free start, minimize this difference over one period. If w=qM+r with 0<=r<M, the optimal cost is qQ plus the optimal cost for r. Thus the long-word cost per one is exactly Q/M, compared with Q for the fixed codebook, and the added source-coordinate span is twice B times the multiplier sum. This separates worst jump size from typical or cumulative transport.

A direct interval bound, useful without enumerating Q, is G(Q)<=floor(3^omega(Q) Q/M)+1: inclusion–exclusion over the two forbidden residues at each prime gives, on H consecutive integers, HM/Q+O(3^omega(Q)) allowed addresses with additive error at most 3^omega(Q). Hence an interval of that length always contains an allowed address.

Examples, obtained by an exact scan:
```
Q       M        adaptive cap G(Q)    fixed cap
3       1        3                    3
15      3        9                    15
105     15       15                   105
1155    135      24                   1155
15015   1485     30                   15015
255255  22275    54                   255255
```
For Q=105, the maximum interleaved half-gap drops from 21,945 to 3,225, with the first half-gap still 1. For any fixed finite word, putting all odd primes up to the number of source labels into Q yields admissible offsets at every prime. This remains a local witness only: it does not keep arbitrary offsets prime at scale one, and does not forbid intervening primes.

The residue set is a literal two-form Jacobsthal problem for a and 2a−1, not an assertion about the spacing of actual primes. The retained phase is precisely what the fixed-codebook reduction forgot.

## A large new wheel prime has an exact gap-spectrum update

Let g_i be the cyclic gap word of S_Q. Let p not divide Q satisfy p>2G(Q)+1. Each old safe site has p lifted copies on the larger wheel, exactly two of which are vetoed by p. No two vetoed sites are consecutive in the lifted old safe list. In fact, the two forbidden residues mod p are 0 and 1/2; the smallest positive distance between any two forbidden indices is (p−1)/2>G(Q). Every veto therefore merges precisely its two adjacent gaps, and the merges do not overlap.

Let n_h count old cyclic gaps of size h, and m_h count old sites at which the sum of the left and right gaps is h. The new gap histogram is exactly
```
n'_h=(p−4)n_h+2m_h.
```
Each old edge has p copies, four of which are removed (two at each endpoint, disjoint), and each site makes two identical merged gaps. In particular G(pQ)=max_i(g_i+g_(i+1)); under this hypothesis the new prime's numerical value no longer enters the maximum. For Q=105, old G=15 and the maximum adjacent sum is 24, so adding **any** prime p>31 gives adaptive cap 24. The fixed high multiplier instead grows from 105 to 105p. This is an exact adaptive codebook transfer, unrelated to the spacing of actual prime values.

The forward-state residue check and the exact zero/one write were replayed for 4,096 bit programs across eight wheels.
