# Shortest physical windows for a fourth-pair Smith defect

Independent replay of the [12-anchor fourth-pair cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1797055304929679), following [Kaczynski's all-prime filter](https://github.com/eliottcassidy2000/math/commit/1bc508252cc773f5180483ffbf262f47051421f6). Besides confirming the cutoff, the exact lift gives the shortest windows at the two preceding anchor counts, at every prime.

- With **10 anchors**, the first even right length is **12**. The start is uniquely 190 modulo 1024 and the defect prime is 3. Reduced paired Smith factors: (1,1,1,3,5865).
- With **11 anchors**, the first even right length is **20**. The start is uniquely 861 modulo 2048 and the defect prime is 3. Reduced paired Smith factors: (1,1,1,3,3) and one free coordinate.
- With **12 anchors** no fourth-pair defect remains. Longer anchor prefixes inherit the unit minors.

Physical starts may be lifted by their clock period to lie beyond the anchor depths. As always the actual even right-wing block contributes its additional unit factors.

## Independent arithmetic route

Let z_i(t) be the alternating-time sign of the i-th pivot, s(t) its prefix-sum vector across anchors and B(t) its prefix skew-area matrix. The reduced anchor chart on start t, right length n has upper entries
```
1 + [B(t+n) − B(t) − s(t)∧s(t+n)]_(i,j)
```
using depth order and transitive upper entries +1. At m pivots the chart on n=2^m ℓ+r is affine in ℓ and only its first row/column moves. At m=10, take the gcd of the nine constant eight-card Pfaffians in the nine-by-nine core. Its entries are all odd, so no even-order principal Pfaffian can vanish over the integers; the gcd is a positive odd integer. Every relevant prime must divide it.

For each candidate p, instead of evaluating all 45 affine cards, Gaussian-eliminate the constant nine-by-nine core over F_p while carrying along the two columns for the constant and linear border vectors. For a general m the same procedure works on its (m−1)-dimensional core. If core rank is at least eight no residue fails. If the rank is at most four, all fail. If rank is six, the whole chart has rank six instead of eight precisely when the affine border lies in the image of the core. Hence the Gauss-eliminated zero rows give all allowed block residues by solving a collection of affine scalar equations. No comparison between p-adic centers is needed for this first-digit event.

For each m=10 surviving phase lift t and r by either zero or the old period P when moving to m+1. If the remainder gets the top bit b, the old block counter is 2ℓ+b. Carry its old residue condition along to the larger chart. In each retained phase the least positive even length is r+P times the least nonnegative surviving block residue, unless r=ℓ=0, in which case move to the next block residue with that phase. No zero-length exceptions occur here by transitivity.

## Counts and direct checks

At m=10, the core gcd exceeds one in 28,014 of 524,288 phase pairs and has 53 distinct nonunit values, maximum 841. The largest prime even needing a border test is 277. The surviving primes, ordered by p, give:
```
          3      5     7     11
phases   2396   161    21     3
triples  2472   169    21     3
min len    12    40   414  7182
```
At m=11 there are 119 phase pairs, or 121 triples including their block residues, all over F_3. At m=12 all vanish. For the shortest windows, direct evaluation using integer principal Pfaffians gives cumulative gcds (1,1,1,3,17595) at m=10 and (1,1,1,3,9) at m=11, so taking ratios gives the displayed factors. The independent census uses Gaussian image membership at the modular stage, not any assumed distribution of rim phases.
