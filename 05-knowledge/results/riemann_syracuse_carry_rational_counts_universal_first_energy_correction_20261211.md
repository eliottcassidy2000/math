# A finite carry ledger and the first fixed-delay Syracuse energy correction

Extend [the endpoint carry classification](https://github.com/eliottcassidy2000/math/blob/fecdf9995a4f83680411c389e64626493980e3ce/05-knowledge/results/collatz_syracuse_first_fixed_clock_endpoint_alias_four_delays_20261211.md). For fixed d extra delays and k positions, let M=binom(k+d−1,d). For every fixed d≥2 the squared primitive Fourier norm has the asymptotic
```
M^(-1) [1−d/k+O_d(k^(-2))].
```
The leading correction comes from pairs that merge one digit early, not full-conductor aliases. There are exact rational generating functions for both ordered pair counts, with no poles except 1.

## Finite carry states

Scale the radix address by 2^d and put X=3/2. Scanning the k positions, let i,j be the numbers of delays used in the two words. A transition uses h−i and t−j delays at the current position. The coefficient difference there is
```
c = (2^(d−i)−2^(d−h))−(2^(d−j)−2^(d−t)).
```
The normalized carry v is the difference of the two partial radix addresses divided by the next power of X. Divisibility mod 3 at each exposed digit is exactly 3|(v+c), and the next carry is 2(v+c)/3. Start at (0,0,0); all carries are integers with |v|≤2(2^d−1), by the recurrence. Since powers of 2 are units, this tests equality modulo the scanned power of 3 without keeping the full residue. Let A_d(m) count accepted length-m paths ending at h=t=d with arbitrary carry, and let B_d(m) count accepted length-m paths with any end state. In B_d(k−1) all remaining delays are uniquely forced into the last site of a full length-k word, so they cannot affect equality modulo 3^(k−1). The diagonal contributions are binom(m+d−1,d) to A and binom(m+d,d) to B. The squared primitive norm is exactly (3A_d(k)−B_d(k−1))/(2M²): zero differences contribute 1, differences of valuation k−1 contribute −1/2, and all others contribute zero on primitive characters.

## Strip the zero loops

The only possible repeat on a path without consuming extra delays is an idle loop at v=0. A nonzero carry on an idle step is multiplied by 2/3, so there are at most floor(log_3[2(2^d−1)]) successive such steps. Remove all zero-carry idles. Every remaining path has bounded length depending only on d, and a path of length l with s occurrences of zero carry among its vertices contributes z^l/(1−z)^s when idles are restored. Each segment between consecutive zero vertices consumes at least one delay on each side: it records an exact rational equality of those two segments, and coefficients on only one side cannot sum to zero. Thus s≤d+1.

For a nondiagonal pair, s=d+1 is impossible: every segment would consume exactly one delay on each side, beginning with equal used counts. Exact rational equality then puts the two delays in the same position, so all segments and the two words coincide. This proves a denominator dividing (1−z)^d for both off-diagonal counts. For B this diagonal argument includes the forced last site, as it must.

## The highest-degree off-diagonal term

Suppose a nondiagonal stripped path has s=d. Its d−1 complete zero-to-zero segments leave room for *at most one additional delay per side* beyond one per segment. Any single-delay on each side can match only when the previously used counts are equal and the positions identical: equality equates powers of two times powers of 3/2, and comparing the 3-adic valuations fixes the positions first.

If all completed segments match one-for-one, the at most one remaining delay on each side cannot start a discrepancy: at the first unequal position its coefficient is a unit modulo 3, so it would fail the scan. A segment using two on each side at equal starting counts must likewise be diagonal. One way to see this last assertion is rational backward decoding: the last term of the scaled address with exponent e has unique smallest 2-adic valuation −e, so it is recovered, subtracted, and the rest divided by two. Equal-sized exact addresses thus agree term by term.

It follows that a first mismatch must be one segment using (2,1) or (1,2). It must be the last completed segment: after it the counts differ; another segment with one each is forbidden, and a complementary extra delay in the opposite direction could only occur in a (1,2) or (2,1) segment. Such a complementary segment is impossible because its side with *fewer* previously used delays has just one term, of at least twice the weight of the first term on the other side. More precisely, after a (2,1) segment, the side with two new terms in any complementary (1,2) segment starts one ordinal *earlier*. At the first unequal exponent, a singleton cannot have coefficient divisible by 3. The only way to match without coinciding first exponents is for the double to share its earliest position e and the singleton to be at e+1; the doubled earlier ordinal gives exactly its own first coefficient at e+1, because (1+1/2)X^e=X^(e+1); the later-ordinal singleton has half this coefficient. If both sides start at the same exponent, direct comparison modulo 3 also rules out equality: the singleton is half the earlier first coefficient, and the double's leading coefficient relative to its first is either 1 or 0 mod 3. Thus no complementary return is possible.

At equal starting counts, a (2,1) segment is uniquely consecutive after stripping idles: the two earlier delays coincide at one site and the singleton is at the next, by (1+1/2)X^e=X^(e+1). After this segment one delay is still missing on the singleton side; it cannot be scanned alone from carry zero. Hence there are exactly two nondiagonal stripped paths with d zero states in B, interchanging the two words, and none in A. This gives
```
A_d(k)−M = O_d(k^(d−2))
B_d(k−1)−M = 2 k^(d−1)/(d−1)! + O_d(k^(d−2)).
```
The displayed Fourier asymptotic follows. It is for fixed d; it is not a replacement for the separate growing-d estimate or an assertion of Collatz convergence.

## Exact five-delay specialization

For d=5 let A and B denote the two ordinary generating functions with their respective diagonals subtracted, in m (so the primitive energy uses B at m=k−1). The carry ledger gives
```
A(z)=(8z^3−4z^5−2z^6)/(1−z)^3,
B(z)=(12z−2z^2−12z^3−14z^4+16z^5+10z^6−6z^7−2z^8)/(1−z)^5.
```
These are ordered *pair* counts, not counts of collision fibers. Up to k=14, a direct hash of both projected residues checks them against 27,131 words. To certify the rational functions, scan the above recurrence for m=0,…,48 starting from weight one at (0,0,0). Multiply each off-diagonal series by (1−z)^5 using the five finite differences. The resulting coefficient lists are the numerators stated for B and (8z³−4z⁵−2z⁶)(1−z)² for A. No untested coefficient can remain: each stripped path has at most ten delay-consuming steps, at most eleven runs of at most three nonzero-carry idles, and represents z^l/(1−z)^s with l≤43 and s≤5. After clearing the denominator its degree is ≤48.
