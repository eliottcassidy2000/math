# Mixed-prime collisions: a bounded-core quotient and the third threshold

Extending [Euler’s sitewise padding formula](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/research/mixed_prime_exact_common_padding_cost_20261214.md) and the [second-threshold rigidity theorem](https://github.com/eliottcassidy2000/math/blob/76905bc87fe2f589f7c1748a8d88873b34c99b00/research/mixed_prime_collision_rigidity_to_double_threshold_20261214.md). Let S be a nonempty finite bank of distinct sheet primes, t=|S|, P=∏S, and H=2^(t−1)P. A signed discrepancy is indexed by base cycle length j: w_j=j(m_j−m'_j), so a global sign merely exchanges the inputs.

**Classification.** There are no new discrepancies at degrees strictly between 2H and 3H. At exactly 3H there are precisely four new types up to global sign, for *every* bank:

1. Triple the multiplicities of the first checkerboard.
2. Triple every length of the first checkerboard.
3. If 2 is in the bank, write the signed weights on each 2-line at exponents 0,1,2 as P times (−1,−1,2) or (1,−3,2), with the sign alternating in the other coordinates. These are the two remaining types. The first has raw mass 2H and requires exactly H common padding; the second has raw mass 3H and needs none.
4. If 2 is not in the bank, the two remaining types instead put an ordinary checkerboard and its length-doubled copy on disjoint prime-free blocks, with relative signs equal or opposite.

The classification concerns signed differences, not all pairs of cycle types with that difference. Existing differences can still have common cycles. The next result gives a finite classifier at any fixed ratio, not just at three.

## Padding absorbed into a mixed-line norm

Each p-chain through j has incoming and outgoing signed prefixes a_(p,j) and z_(p,j), with z−a=w_j. An empty incoming prefix is zero. The forced difference of winding counts is z/j. Thus the least required padding mass at j is

    j C_j = max_p dist(z_(p,j), [min(0,w_j), max(0,w_j)])
          = (max_p (|z_(p,j)|+|a_(p,j)|) − |w_j|)/2.

All the winding counts are integral by the original chain argument. Consequently the exact minimum realizable degree is

    d_min(w) = (1/2) sum_j max_p (|z_(p,j)| + |a_(p,j)|).

This uses Euler’s sufficiency as well as the necessary winding constraints; in particular the sitewise max is inside, not outside, the sum. A p-line with precisely two opposite adjacent weights and no intervening zero pays exactly |w| at those sites and nothing elsewhere.

## Fixed-ratio quotient

Fix K≥1 and allow d≤KH. Factor j=b∏p^e, with gcd(b,P)=1. All p-lines lie in a single b-block, so both the line-sum conditions and d_min split as a direct sum over b. As in the second-threshold proof, every nonzero mass w_j is divisible by lcm(j,P), and every nonzero b-block costs at least bH in raw mass. Moreover, a nonempty slice at exponent e≥2 in a p-direction costs at least b p^(e−1) H in raw positive mass: the slice has at least 2^(t−1) entries, each with that divisibility factor, and the other slices must cancel its absolute mass along the p-lines. Hence b≤K, and p>K forces e∈{0,1}.

Keep just the s sheet primes p≤K, called the retained axes. All other axes are forced alternating binary factors: line sums determine their e=1 entry from the e=0 entry. Write

    w(b,e,f) = bP (−1)^sum(f) A_b(e),

where e is on the retained axes and f the remaining binary indices. The retained arrays have zero sums along every retained line and A_b(e) is divisible by ∏p^max(e_p−1,0). One need only enumerate 0≤e_p≤1+floor(log_p(K/b)), interpreted by integer powers. The norm becomes

    d_min/H = sum_b (b/2^s) sum_e M_b(e),

where M_b(e) is the maximum of the incoming-plus-outgoing absolute-prefix sums on the retained lines. If s=0 put M_b(e)=|A_b(e)|. Indeed, every omitted axis contributes exactly |A_b(e)| at a site, and when s≥1 this is never larger than any retained-axis contribution by the triangle inequality. The 2^(t−s) identical copies of the total cancel the same power in H.

Every term with max cost exceeding K is discarded. For explicit bounded enumeration use |A_b(e)|≤2^s K/b, since M_b(e)≥|A_b(e)|. Conversely any collection of arrays on this finite box obeying the stated divisibility, line and normalized-cost tests extends by the alternating factors to a legal discrepancy. Thus, for fixed K, classification depends only on which bank primes are ≤K, not on any of the large sheet primes or their number. Listing the full support can of course still take exponential space in t. This is an exact quotient of the collision problem, not a recovery claim for noisy data or an asymptotic book-gap result.

## Why only four at the third threshold

For b≥2, the candidate blocks are b=2 or 3, only if relatively prime to P. Their reduced budget K/b<2 leaves just the unit checkerboard on each such block. A 3-block alone is the length-tripled type if 3 is absent. A 2-block combines with an ordinary unit 1-block at cost exactly 3H, with two distinct relative signs; this can only occur if 2 is absent. In particular the two blocks cannot interact to lower the cost, since the lines never change the prime-free part.

In b=1, high exponents are possible only at e=2 in a 2-axis or 3-axis. If a high 3-slice is present, the bound is attained with equality. Its entries have magnitude 3P; it has minimum support, hence exactly a binary product on the other axes. For this last assertion use the elementary induction for equality in the zero-line support bound: each of at least two nonzero slices is itself minimal; if there are exactly two, their footprints coincide since they cancel pointwise. The entries of magnitude 3P forbid high 2-exponents by divisibility, so this footprint uses only the binary levels 0 and 1 on each other axis. Equality in the cancellation bound then forbids any additional footprint elsewhere in the block. Consequently the two low slices are alternating on that same footprint, with opposite sign to the high slice and masses totaling 3P at each position. The one-axis norm costs H times |c_0|+|c_2| on the length-three axis, for normalized coefficients c_i with sum zero. Since |c_2|=3, c_0=0 and the only choice is the length-tripled checkerboard on the adjacent high 3-levels.

If a high 2-axis is present without a high 3-axis, the other axes are all binary and factor out. Orient so c_2=2 (higher multiples exceed budget); then d_min/H=|c_0|+2. The value c_0=0 gives the old length doubling; c_0=±1 gives precisely the two new patterns. The norm along any other axis contributes no extra cost. If there is no high coordinate, an ordinary alternating cube has integral amplitude up to three and only the third amplitude is new. These cases exhaust all banks and explain the absence of a fractional threshold between two and three.

## Transfer checks from the archive

- [Knight-torus defensive cuts](https://github.com/eliottcassidy2000/math/blob/8c626077a7544d289bc6145220a3e0192b0c98bb/04-computation/experiments/sixseven_20261006_knight_torus_block.py) quotient edge-blockers by point-group symmetry but retain orbit witnesses. Here the alternating orbit extension is uniquely forced rather than selected by a symmetry convention; that is what makes the norm descend without a correction.
- [Pisano split/inert clocks](https://github.com/eliottcassidy2000/math/blob/8c626077a7544d289bc6145220a3e0192b0c98bb/04-computation/experiments/wall_sun_sun_20261014/pisano_facts.py) distinguish global return time from the individual fields’ clocks. In the present setting the simultaneous register is a sum of sitewise maxima, not a maximum of single-read totals. In either case swapping the two aggregations requires a proof.
- [Type II code enumerator versus realizability](https://github.com/eliottcassidy2000/math/blob/8c626077a7544d289bc6145220a3e0192b0c98bb/01-canon/theorems/THM-487-the-72-frame.md) separates formal nonnegative data from an actual object. Here the analogous gap can be priced exactly: the first new negative-prefix pattern at the third threshold has the same raw degree as the second threshold and still pays one full H.

## Exact fourth-threshold census

A finite enumeration in the bounded-core quotient gives **seven** additional discrepancies up to sign at exactly 4H, independently of the bank. Through 4H, normalized minimum degrees are integral, with counts 1, 2, 4, 7 up to sign; the four relevant small-prime signatures all give the same census. This is an exact finite computation in addition to the analytic third-threshold classification.

The code below reproduces the exhaustive check. It uses exponents 0..3 on the 2-axis and 0..2 on the 3-axis, deliberately retaining zero rows/columns even when a block has a smaller bound. For a 3-line represent its weights by (u,v−u,−v); the contribution of this direction before the sitewise max is 2(|u|+|v|). For a sole 2-axis, every entry is bounded by half the absolute mass budget because the line sums to zero. These facts prove the enumeration bounds. The last row is determined by the column sums. The final convolution joins the independent prime-free blocks and retains orientations until the end.

~~~python
from itertools import product
from collections import Counter
from fractions import Fraction

def census(S):
    s = len(S)
    m = 4 if 2 in S else 1
    n = 3 if 3 in S else 1
    result = Counter({Fraction(0): 1})
    for b in range(1, 5):
        if any(b % p == 0 for p in S):
            continue
        cap = (4 * 2**s) // b
        if n == 3:
            h = cap // 2
            rows = [(u, v-u, -v) for u in range(-h, h+1)
                    for v in range(-h, h+1)
                    if v % 3 == 0 and abs(u)+abs(v) <= h]
        else:
            h = cap // 2 if m == 4 else cap
            rows = [(u,) for u in range(-h, h+1)]
        if m == 4:
            grids = (T + (tuple(-sum(R[j] for R in T) for j in range(n)),)
                     for T in product(rows, repeat=3))
        else:
            grids = ((R,) for R in rows)
        counts = Counter()
        for A in grids:
            cost = 0
            for i, j in product(range(m), range(n)):
                w = A[i][j]
                if w % (2**max(i-1, 0)*3**max(j-1, 0)):
                    break
                M = abs(w)
                if m == 4:
                    a = sum(A[k][j] for k in range(i))
                    M = max(M, abs(a)+abs(a+w))
                if n == 3:
                    a = sum(A[i][k] for k in range(j))
                    M = max(M, abs(a)+abs(a+w))
                cost += M
            else:
                if cost <= cap:
                    counts[Fraction(b * cost, 2**s)] += 1
        nxt = Counter()
        for i, a in result.items():
            for j, c in counts.items():
                if i+j <= 4:
                    nxt[i+j] += a*c
        result = nxt
    return result

for S in ((), (2,), (3,), (2, 3)):
    assert census(S) == {0: 1, 1: 2, 2: 4, 3: 8, 4: 14}
~~~

The empty small-prime signature stands for a nonempty bank all of whose primes exceed four.
