# Minimum-budget, minimum-depth first-zero banks are binary partitions

Launch every integer z = 1,…,N separately through the same ordered bank of positive drivers d₁,…,dₜ. Each step replaces z by |z−dᵢ|. The requirement is a first zero for each launch, not simultaneous zeros. Continuing after a first hit makes no difference.

**Theorem.** The least total driver mass is N and the least depth is t = ⌈log₂(N+1)⌉. Both optima can be attained together. The ordered banks attaining both optima are in bijection with the partitions of q = 2ᵗ−1−N into powers of two, allowing repeats. The part multiplicities record the nonnegative slack at each suffix.

## Proof

A launch larger than the sum of the drivers remains positive on the subtracting branch. Also, a point has at most two inverse images under one fold. At most 2^(j−1) launches can reach driver dⱼ just before step j, so the union of zero-hit sets through t has size at most 2ᵗ−1.

For a bank of mass N, write Sᵢ for the sum of drivers from i on (Sₜ₊₁=0). It covers all N launches exactly when dᵢ ≤ 1+Sᵢ₊₁ at every step. In fact, the first driver d immediately hits launch d. If S=N−d is the remaining sum, the residual nonzero heights are the contiguous interval from 1 to max(d−1,S). If d−1>S, that residual height cannot be hit; otherwise the residual heights are precisely 1,…,S, and we recurse.

Set eᵢ=1+Sᵢ₊₁−dᵢ, so Sᵢ=2Sᵢ₊₁+1−eᵢ. Iterating gives

    q = 2^t − 1 − N = Σ_i 2^(i−1)e_i.

Conversely, take any such partition of q and reconstruct the suffix sums backwards. It gives positive drivers exactly when eᵢ≤Sᵢ₊₁. In the minimum-depth band, 0≤q≤2^(t−1)−1, so

    e_i + Σ_(j>i) 2^(j−i−1)e_j ≤ floor(q/2^(i−1)) ≤ 2^(t−i)−1.

Now Sᵢ₊₁=2^(t−i)−1−Σ_(j>i) 2^(j−i−1)eⱼ, proving positivity. Each q has at least the all-ones partition, proving attainment. Full capacity N=2ᵗ−1 has the unique bank (2^(t−1),…,2,1). Order matters: (1,2) fails at mass 3, while (2,1) succeeds.

## Replay and interpretation

- Exhausted 171,315 positive banks of lengths 1 through 5 and total mass up to `2^t−1` at each length, replaying 4,548,651 launches. The suffix test agreed on every bank. Counts in the minimum-depth band agreed with independent coin-change enumeration (iterate powers of two in ascending order).
- For `N=144`, depth 8 leaves 111 missing addresses and gives 14,442 banks. For `N=1,440`, depth 11 leaves 607 and gives 82,496,070 banks. Compare the archived [144/1,440 Collatz marked-join budget](https://github.com/eliottcassidy2000/math/blob/ba24124deeaf2003b5f882c5ef52b248efd29595/research/collatz-144-1440-equal-budget-join-depth-seam-tradeoff.md): here those numbers are caps on launches, not times in a Collatz orbit.
- The [earlier first-zero synchronization theorem](https://github.com/eliottcassidy2000/math/blob/ba24124deeaf2003b5f882c5ef52b248efd29595/research/gilbreath_terminal_gap_first_zero_synchronization_20261214.md) makes this a local Gilbreath reset model after rescaling all quantities by two. The prior [gap-hole criterion](https://github.com/eliottcassidy2000/math/blob/ba24124deeaf2003b5f882c5ef52b248efd29595/research/gilbreath-leading-one-exact-gap-hole-criterion.md) uses a different observation, the set of final heights at most one. Here we count banks of minimum total mass and minimum first-hit depth. To use this on actual consecutive primes one needs to realize, or otherwise exploit, appropriate right-edge drivers and still prove the separate terminal midpoint condition.
- The [Rule 30 public append guard](https://github.com/eliottcassidy2000/math/blob/02dc4a2216901c99bc578c8bbb58ba1bd154c879/research/rule30-transparent-appends-sharp-single-zero-guard.md) raised the related question of what a finite guard actually certifies. This theorem addresses a different mechanism: equality after contracting a family of integer heights under folds. It says nothing about the Rule 30 center prizes.

```js
const binaryPartitions = (q) => {
  const a=Array(q+1).fill(0n); a[0]=1n;
  for(let p=1;p<=q;p*=2) for(let j=p;j<=q;j++) a[j]+=a[j-p];
  return a[q];
};
```
