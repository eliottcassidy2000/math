# A203069 at second order: gaps 2, 4 and 6 leave different fingerprints

Let a(n) be the [OEIS greedy permutation](https://oeis.org/A203069): start at 1, then choose the least unused opposite-parity positive integer making the adjacent sum composite. Use the [4,826-state window certificate](https://github.com/eliottcassidy2000/math/blob/d8dd131d0782519de8222ce4be5daaf051701f2d/05-knowledge/results/a203069-sharp-window-and-isolated-prime-displacements.md), which verifies the sharp displacement 8 and jump 11. Write P_g(Y)=#{p<=Y : p and p+g are prime}; the pair need not be consecutive. Then, with all counts on the left through X,
```
#{n : a(n) != n} = 2 pi(2X) − 2 P_2(2X) + P_4(2X) − 2 P_6(2X)
                  + O(X/log³ X),
#{n : |a(n)−n|>2} = 2 P_2(2X) + P_4(2X) + O(X/log³ X),
#{n : |a(n)−a(n−1)|>3} = 2 P_2(2X) + P_4(2X) + O(X/log³ X).
```
For jumps use n>=2. One can also count jumps above one: their number is 2 pi(2X) − P_4(2X) − 2P_6(2X) + O(X/log³ X). These refine the first-order isolated-prime law. No lower bound for the number of twin, cousin or sexy prime pairs is assumed or obtained.

## Bounded arithmetic windows and exact two-prime profiles

Every candidate up to the accepted one at step i has the required parity and lies between i−8 and i+8: all smaller integers have already appeared by the sharp displacement bound, and the chosen one lies within width eight. Adding the preceding term puts the tested odd sums between 2i−17 and 2i+15. When there are no primes in the union of these windows for eight successive steps, the procedure consumes the least unused labels by parity. At the end of those eight steps all labels through the current index have been consumed: the earlier used labels are at most that index, and exactly four labels of each parity were missing. One further prime-free step synchronizes the last term as well as the used set. In particular a displacement at i must be within a fixed distance (in 2i−1 coordinates) of a prime. The same holds for a non-unit jump by looking also at i−1.

Partition sufficiently large odd primes into clusters by joining successive primes with gap at most 128. Thus different clusters are separated by gap greater than 128. An isolated cluster has a clean natural prefix before its first possibly obstructed step, by the reset rule; away from its at most 40-unit flanks there is no influence from outside primes. For one prime P=2n−1 with natural prefix, the only nonidentity block, indexed from n, is (n+2,n+1,n), then normal order resumes.

For two primes P and P+2d, reset the origin to n. All unlisted offsets continue in order after the displayed block. Table entries are the **outputs minus n** in successive positions starting at n:
```
d=1: 4,1,2,3,0          (two moved; both displaced by four)
d=2: 2,3,4,1,0          (five moved; one displaced by four)
d=3: 2,1,0,3            (two moved; the second prime makes no extra move)
d>=4: two disjoint single-prime transpositions
```
All of this follows by testing the first unused label of the current parity and then increasing by two past the blocked sums. In the last case the first pulse is fully reset at n+3 without testing any sum above P+4, so it cannot encounter the later blocker before its ordinary natural position. The last transition out of each displayed block is included when counting jumps. The corrections to the two-single-prime *moved* count are respectively −2,+1,−2,0. The corresponding corrections for jumps bigger than one are 0,−1,−2,0; for moves of displacement bigger than two and jumps bigger than three, the counts are 2,1,0,0. The [direct exact replay](https://github.com/eliottcassidy2000/math/blob/4bb4782c43e044dc89a4a717df75f6de61d8e503/research/replays/a203069-second-order-prime-gap-signature.mjs) checks every possible pair gap through 128. The same table also shows that largest displacements 6 and 8 cannot be created by only one or two prime blockers.

## Third-order error without a prime-pair asymptotic

Every member of a cluster of size at least three is within a triple of diameter at most 256. The fixed-tuple upper-bound sieve (e.g. [Green–Tao, (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5)) bounds occurrences of each fixed translated triple by O(X/log³ X). Inadmissible triples add only finitely many exceptions; there are finitely many triples in this diameter. Thus the total number of primes in large clusters through 2X+O(1) is O(X/log³ X). They can affect only O(1) positions per prime, by the bounded reset neighborhood. Replacing isolated two-prime clusters of a fixed small gap by *all* such prime pairs changes the count by at most the same error since the extra pairs belong to a larger cluster. The finite window at the endpoint costs O(1). This proves the formulas.

## Analytic coverage transfers to other composite-sum walks

For any positive integer exponent k, start at 1 and greedily take the least unused opposite-parity y with x^k+y^k odd and composite. Choose two distinct odd primes p,r with k-th roots of −1 modulo both; for even k one can take primes 1 mod 2k. Each current x has infinitely many admissible neighbors by making y congruent to a root times x and choosing its parity. If a least missed b existed, then beyond the finite part using smaller labels, every opposite-parity y with y^k+b^k a sufficiently large multiple of p would have to remain unused (if such a y appeared, b would be next). This includes an entire tail of a fixed congruence class. From each sufficiently late predecessor of b's parity, additionally prescribe y as root-times-x modulo r. The Chinese remainder theorem gives an admissible unused y in that forbidden tail with a uniform bounded representative, contradicting the fact that the distinct infinitely many outputs tend to infinity. This recovers the analytic coverage of A203069 and also proves coverage of the [square-sum variant A203077](https://oeis.org/A203077); it implies no small displacement bound for the latter. If k has an odd divisor bigger than one, a sum-of-odd-powers factorization makes every opposite-parity sum composite and the greedy permutation is simply the identity. Only pure powers of two give nontrivial higher exponents in this family.

The useful bridge to the 64-row seam is the distinction between numerical budgets and retained local compatibility: the two-prime correction needs both blocker positions, just as the [affine residual certificate for 216](https://github.com/eliottcassidy2000/math/blob/cf668059e33a252fbd6ccb736f1851e01c37b6ad/research/ramanujan_additive_seam_cubic_exact_and_216_incidence_limits_20261213.md) needs both opposite-half counts. There is no numerical transfer of the constants 8 or 11 into the seam bracket.

## A marked exact twin-prime read at a synchronized frontier

For sufficiently large n with the synchronizing mark (already-used labels exactly [1,n−1], and a(n−1)=n−1), one has the exact equivalence
```
a(n)=n+4   iff   2n−1 and 2n+1 are both prime.
```
The two smaller same-parity candidates test precisely those two sums. If they are prime, 2n+3 is a multiple of 3 bigger than 3, so the third candidate is accepted. This read detects exactly the twin pairs whose left position has that mark. In particular every twin pair isolated from any third prime by the cluster buffer has the mark. All misses are therefore O(X/log³ X). Even without asking for the mark, the two-prime table gives
```
#{n<=X : a(n)−n = +4} = P_2(2X) + O(X/log³ X).
#{n<=X : a(n)−n = −4} = P_2(2X) + P_4(2X) + O(X/log³ X).
```
These separately recover twin and cousin pair counts up to the triple-cluster error. They do not yet prove either count unbounded. The marked implication avoids false positives from the larger clusters, while the unmarked count is simpler to read.
