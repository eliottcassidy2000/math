# The Rule 30 folded tournament is strong through row 2^44−2

2026-12-11. Exact finite certificate for the bare two-wing tournament, not a statement about all finite rows or the central column.

## Numerical return

Encode the right co-moving Rule 30 column with low bit index d=0 at the rightmost site, so one step is X <- X XOR ((X<<1) OR (X<<2)) and the seed is 1. Higher bits have no effect on lower bits. The exact low 128 bits at t=2^43=8796093022208 are

```
fa12850000000000 0000000000000001
```

The first disagreement with the seed is at index **104** (zero based). The checked terminal log and a separate two-u64 replay of the last 2^31 steps both give:
```
8793945538560 0a80b9eae8276c00 0000000000000001
8795019280384 687b1ef746c7bb00 0000000000000001
8796093022208 fa12850000000000 0000000000000001
```
For a longer replay start at 4398046511104 with limbs 9750578000000000 and 0000000000000001, the separately audited t=2^42 return. The 105-bit prefix yields a certificate without materializing any giant tournament.

## Why this certifies every row in the interval

The [folded tournament connectivity criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796963343192809) says that the only possible obstruction is the right rim vertex +t being a sink. It is a sink exactly when its right row half is all ones. That width-(t+1) word maps in one step to the seed; the width-(t+1) update is invertible, so this is equivalent to the seed returning after exactly t+1 steps.

Every finite right prefix has a power-of-two period, by induction: each bit update toggles the bit according to lower bits, so adding one bit can only retain or double the lower register's period. At width 104, t=2^43 returns, but t=2^42 does not (its first difference is index 103), so the least return is 2^43. At width 105, t=2^43 fails, hence its least return is exactly **2^44**. Accordingly no t+1 in [105,2^44−1] returns at width t+1, by projection to width 105. The remaining t+1=5,...,104 were checked directly by the same recurrence from the seed. Thus every row 4 through **17592186044414** is strongly connected. This projection argument needs no all-width moving-front estimate.

## Replay kernel

Use unsigned 64-bit arithmetic. High/low stepping, with old values on each right-hand side:
```
h' = h XOR (((h << 1) OR (l >> 63)) OR ((h << 2) OR (l >> 62)))
l' = l XOR ((l << 1) OR (l << 2))
```
Alternatively pack the two limbs into uint128 and apply the one-line recurrence. For the short check generate from seed for n=1 through 104, testing (X & ((1<<n)−1)) != 1 at n>=5. The next m=44 dyadic return is under investigation.
