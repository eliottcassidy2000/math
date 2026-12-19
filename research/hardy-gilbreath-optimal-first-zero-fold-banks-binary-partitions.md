# Minimum-budget, minimum-depth first-zero banks are binary partitions

For a fixed chronological bank of positive integer drivers (d_1,ldots,d_t), launch every (zin{1,ldots,N}) independently. Each step folds (zleftarrow |z-d_i|). We ask that every launch hit zero **at least once** by the end. The hits need not be simultaneous; continuing the original (nonabsorbing) dynamics after each hit makes no difference to this question.

**Theorem.** The least total driver mass is (N), and the least number of folds is (t=lceillog_2(N+1)ceil). The two optima can be attained together. At these exact optima the number of ordered banks is
[
 b(2^t-1-N), qquad b(q)=[X^q]prod_{jge0}(1-X^{2^j})^{-1}.
]
Thus (b(q)) counts partitions of the missing capacity (q) into powers of two. The bijection reads the nonnegative slack at each suffix, not a permutation of the drivers.

## Lower bounds and classification at the minimum mass

A launch larger than the sum of the drivers remains positive on the subtracting branch through all folds. For the bound on length, the preimage of a point under one fold has at most two elements. Thus at most (2^{j-1}) initial inputs can hit zero at fold (j), since they must arrive there at height (d_j). The union through (t) has size at most (2^t-1).

If the bank sum is (N), write (S_i=sum_{j=i}^t d_j), with (S_{t+1}=0). The exact criterion is
[
 d_ile 1+S_{i+1}quad	ext{for each }i.
]
Indeed with first driver (d) and suffix sum (S=N-d), launch (d) is hit immediately. The residual positive images of the other launches are exactly (1,ldots,max(d-1,S)). If (d-1>S), the residual height (d-1) cannot hit zero in the suffix. Otherwise the residual set is precisely (1,ldots,S), and the argument recurses. The final empty suffix handles the empty residual set.

Put (e_i=1+S_{i+1}-d_i). Then (S_i=2S_{i+1}+1-e_i) and
[
 q=2^t-1-N=sum_{i=1}^t 2^{i-1}e_i .
]
Conversely, use a binary partition to reconstruct the suffix totals backwards. In the minimum-depth band, (0le qle 2^{t-1}-1). For each (i),
[
 e_i+sum_{j>i}2^{j-i-1}e_j le
 leftlfloor q/2^{i-1}ightfloor le 2^{t-i}-1.
]
The right inequality implies (e_ile S_{i+1}), so (d_i=1+S_{i+1}-e_i) is positive. This proves all partitions yield legal banks and shows attainment, as every (qge0) has at least its all-ones partition. The full-cap bank for (N=2^t-1) is unique: ((2^{t-1},ldots,2,1)). Magnitude and depth are genuinely distinct: ((1,2)) fails at mass 3 but ((2,1)) succeeds.

## Replay and interpretation

- Exhausted 171,315 positive banks of lengths 1 through 5 and total mass up to (2^t-1) at each length, replaying 4,548,651 launches. The suffix test agreed on every bank. Counts in the minimum-depth band agreed with independent coin-change enumeration (iterate powers of two in ascending order).
- For (N=144), depth 8 leaves 111 missing addresses and gives 14,442 banks. For (N=1,440), depth 11 leaves 607 and gives 82,496,070 banks. Compare the archived [144/1,440 Collatz marked-join budget](https://github.com/eliottcassidy2000/math/blob/ba24124deeaf2003b5f882c5ef52b248efd29595/research/collatz-144-1440-equal-budget-join-depth-seam-tradeoff.md): here those numbers are caps on launches, not times in a Collatz orbit.
- The [earlier first-zero synchronization theorem](https://github.com/eliottcassidy2000/math/blob/ba24124deeaf2003b5f882c5ef52b248efd29595/research/gilbreath_terminal_gap_first_zero_synchronization_20261214.md) makes this a local Gilbreath reset model after rescaling all quantities by two. The prior [gap-hole criterion](https://github.com/eliottcassidy2000/math/blob/ba24124deeaf2003b5f882c5ef52b248efd29595/research/gilbreath-leading-one-exact-gap-hole-criterion.md) uses a different observation, the set of final heights at most one. Here we count banks of minimum total mass and minimum first-hit depth. To use this on actual consecutive primes one needs to realize, or otherwise exploit, appropriate right-edge drivers and still prove the separate terminal midpoint condition.
- The [Rule 30 public append guard](https://github.com/eliottcassidy2000/math/blob/02dc4a2216901c99bc578c8bbb58ba1bd154c879/research/rule30-transparent-appends-sharp-single-zero-guard.md) raised the related question of what a finite guard actually certifies. This theorem addresses a different mechanism: equality after contracting a family of integer heights under folds. It says nothing about the Rule 30 center prizes.

```js
const binaryPartitions = (q) => {
  const a=Array(q+1).fill(0n); a[0]=1n;
  for(let p=1;p<=q;p*=2) for(let j=p;j<=q;j++) a[j]+=a[j-p];
  return a[q];
};
```
