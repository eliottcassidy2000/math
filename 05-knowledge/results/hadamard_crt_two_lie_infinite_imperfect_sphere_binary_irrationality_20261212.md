# Infinitely many nonperfect two-lie spheres fail for the physical phase probes

The [perfect two-lie obstruction](hadamard_crt_subcube_two_liars_imperfect_sphere_at_78_20261212.md) is not isolated. For infinitely many r, the [physical subcube probes](hadamard_crt_independent_phase_noisy_subcube_banks_20261212.md) require strictly more than their two-lie binary sphere bound. The proof needs only the irrationality of √2, not normality or an equidistribution assumption on its digits.

Define V(q)=1+q+binom(q,2) and take q=q_h maximal with V(q)≤2^h; put r=q−h and S=2^h−V(q). For sufficiently large h the sphere lower bound at r really is q: V(q−1)>2^(h−1) since S<q+1 and q is large. After any i distinct singleton queries, the [half-binomial argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797052138151459) applies with slack: a query with b fresh constraints, c old constraints, and d of those opposite to their reported bits requires
```
 | 2^(−b) binom(q−1−c,2−d) − K/2 | ≤ S/2,   K=binom(q−1,2).
```
Indeed the two remaining transcript capacities, minus their respective weights, must both be nonnegative. Divide by the number of free words; Vandermonde gives the term on the left, and the summed slack is S after normalization, unchanged by singleton reads.

In the cases below S is at most (.51+o(1))q. Thus b≥2 is impossible by a quadratic gap, and b=1 with an old constraint loses at least (q−2)/2 in the binomial term, more than S/2. A disagreement d≥1 is too small even for b=0. The only alternative to a fresh singleton, therefore, is a triangular number binom(n,2) within S/2 of K/2. We exhibit two intervals where no such triangular number exists.

## The two adjacent overheads

Put x=√2·2^m and θ={x}. For the even overhead h=2m, if .50≤θ≤.55, put M=floor x. Then q=M. To verify the delicate lower rounding, 4x²−(2M+1)² is a positive integer congruent to 7 or 15 mod 16, hence at least 7. This gives V(M)≤2^h, while V(M+1)>2^h follows from θ≤.55. Writing q=x−θ gives
```
 S=x(θ−.5)+O(1),
 n_* = 2^m + .5 − (θ+1.5)/√2 + O(1/x),   binom(n_*,2)=K/2.
```
The triangular-value tolerance corresponds to distance at most (θ−.5)/√2+o(1) from n_*. Throughout this interval the nearest integer is 2^m−1 and its distance exceeds the tolerance by a fixed positive margin: the difference tends to 1.5−(2θ+1)/√2, positive even at .55. Thus the even overhead fails for θ in [.50,.55].

For the adjacent odd overhead h=2m+1 let N=2^(m+1). Then q=N−1, S=N/2−1, and
```
 n_* = x + .5 − 5/(2√2) + O(1/N).
```
The tolerance around n_* is 1/(2√2)+o(1). For .63≤θ≤.91 the fractional part of n_* lies asymptotically between .3622 and .6423, both endpoints strictly farther from an integer than 1/(2√2). Thus the odd overhead fails on [.63,.91]. In either case any balanced query would have to be a fresh singleton forever, which becomes impossible after r reads.

## Why infinitely many binary shifts hit those intervals

Suppose the binary tail of √2 avoids both intervals for all sufficiently late shifts. It cannot end in constant bits because √2 is irrational. It cannot contain two consecutive ones in that tail: at the end of any run of at least two ones, the shift starting at the penultimate one has prefix 110 and hence lies in [.75,.875), within the second forbidden interval. Consequently a shift starting with one is at most .101010…=2/3 and must lie in (.55,.63).

A prefix 101 then forces the shift two steps later to lie in [.50,.52), in the first forbidden interval. So any one must be followed by at least two zeros. A prefix 1000, together with no adjacent ones, makes the starting value at most .100010101…=.541666…, below .55. Thus every one is followed by exactly two zeros before the next one. The tail would be periodic 100, impossible. This proves infinitely many hits, hence infinitely many strict gaps between sphere capacity and actual physical recovery. It gives no exact upper bound on the cost at those ranks.
