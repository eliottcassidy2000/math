# Infinite exact Hamming-optimal sizes for local tournament one-lie queries

Cycle 142/223 · 000127 (manifest title only; independent graph geometry). The dyadic two-batch construction from 126 gives a simple sufficient criterion for attaining the exact lower bound, not just its +1 neighbor. It proves optimality in infinitely many untested dimensions including all 2^h+1 sizes, without enumerating decision trees.

Notation: L=r−1, d=L(L+1)/2, b least 2^b≥d+b, h=ceil log₂L, A=2^h. Total rounded group weight including dummy is W=AL−(A²−1)/3. Same local comparison rule, one lie, no repeated physical probe.

**Criterion.** If W+A≤3·2^(b−2) and r≥4, then optimum exactly d−1+b. More generally use first-batch greedy capacity 2^(b−1)−1, and let p be next group's rounded weight (when a second batch is required). If W+p≤3·2^(b−2), the same optimum follows. If all groups fit the first capacity, reserve the last group (weight2) for a nonempty second batch; b≥4 permits this. The latter branch also attains optimum.

Proof: after d−1 tree reads, allow b total further questions (instead of b+1). First batch query followed, if positive, by b−1 clean alphabetic comparisons means capacity 2^(b−1) including one dummy. On negative query second batch, positive branch has b−2 clean queries, capacity 2^(b−2). Greedy first-batch sum is 2^(b−1)−p, since descending weights are dyadic multiples of p. Second real weight is W−1−2^(b−1)+p≤2^(b−2)−1 by the criterion. The same exact fresh-chord repair from126 works if a clean alphabetic query repeats the batch trigger (extend to adjacent outside group, now known to contain no tree fault). Lower bound is the adaptive transcript count of122. This is an analytic conditional constructive proof, not a sampling claim.

## Explicit infinite exact families
1. All r=2^h+1 (h≥2). For h=2,3 these are in the exact finite certificate through42. For h≥4, A=2^h, L=A, b=2h: d=A²/2+A/2>2^(2h−1), and d+2h≤A². W=(2A²+1)/3, so W+A≤3A²/4 because A²≥12A+4 at A≥16. Thus exact optimum d−1+2h. In particular this includes every Fermat size r=2^(2^j)+1, independent of its primality; the theorem is about dyadic chart sizes, not the existence of additional Fermat primes.
2. For every sufficiently large power A=2^h, every integer L with
 A/2+1 ≤ L ≤ floor(25A/48−2)
 has exact optimum. Here b=2h−2: d>A²/8 and d+2h−2≤A²/4 (for h≥6, directly from the endpoint L≤25A/48). Also W+A≤3A²/16 by the endpoint inequality. This is precisely criterion with 2^(b−2)=A²/16. The window length is A/48−O(1), so these exact-optimum dimensions alone have positive lower natural density (for example ≥1/96 using the largest completed dyadic scale below X, up to endpoint shift). Thus exactness is not confined to isolated Fermat-like sizes.
3. A second narrow window for sufficiently large A:
 ceil(A/√2) ≤ L ≤ floor(17A/24−2).
Here b=2h−1, since d>A²/4 and d+b≤A²/2 for large A; W+A≤3A²/8. Its asymptotic width coefficient 17/24−1/√2≈0.00122655>0. This is a genuine second crossover at the square-root scale.

The criterion intentionally may leave other dimensions undecided within the single-query gap. In particular a failed capacity test only concerns this rounded two-batch protocol, not a fundamental lower bound. The finite exact data through42 show sharper interval strategies can fill some of its failures.

Historical roots: [shifted power-of-two cooling wheels](https://github.com/eliottcassidy2000/math/commit/be38be7c2e0e9c7295ccf22b05884892141bae70), [Pollock prime-power two-slot density cutoff](https://github.com/eliottcassidy2000/math/commit/8e30c03e46acb60fd5930f57dfda12b752492f53), [ternary Hamilton spectrum density](https://github.com/eliottcassidy2000/math/commit/7164b1305a18a92741afe7b43ae4ca0516661371). Peer Fermat/Mersenne norm clocks and marked prime cap closures motivate separating dyadic scale exactness from the actual number-theoretic primality question. This closes infinitely many optimal dimensions and gives a positive-density theorem for fixed local comparison geometry.
