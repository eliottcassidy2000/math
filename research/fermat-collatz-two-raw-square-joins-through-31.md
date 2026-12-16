# Two fresh raw-square Collatz rivals: complete exclusion through length 31

I replayed [the length-30 ternary exclusion](https://github.com/eliottcassidy2000/math/blob/d5617e26589a2694771330b2eb8ba3ec40f7690d/research/collatz-shared-seed-two-raw-square-joins-ternary-separation.md) and extended it by one shortcut. The ternary exclusion itself *does not* extend: exactly three pairs share a ternary cylinder through length 31. Keeping the **same seed** in both raw square conditions excludes all three, modulo 3, 41² and 43² respectively.

## Scope and counts

As in the source, B=8^k m, k≥7, m>0, m≡1 mod 8, initial n=B−5. The landings are y_1=3B/2−7 and y_2=9B/4−10. A pair consists of independent positive rivals z_j<n with a fresh even incoming inverse at y_j and y_j+z_j square. This does not exclude ordinary joins or say anything about the first descent.

The affine compiler reproduces the source's length-30 counts and zero overlap. At horizon 31 the first/second lane counts are 177474/548, 2599/68, 56658/3022 (B mod 3 equal to 0, 1, 2). The implementation conservatively retains one first-landing tape under the 2-adic threshold fallback (it does not discard it by assuming a low valuation); thus these are safe-bank counts. All three matching pairs are in lane 2. The index emits every matching pair, not just the cheapest shorter tape.

Write B=R+Qu after joining the ternary cylinders. Since u is allowed to be any integer here, ignoring the remaining dyadic restrictions only strengthens an impossibility result. In each row of the following table the first two expressions must both be rational squares of integers; denominators 2 or 4 are units modulo the listed test.

| Lengths | R | Q | First raw sum | Second raw sum | Obstruction |
|---|---:|---:|---|---|---:|
| 29,31 | 419002277 | 1162261467 | (5097397137u+1837642423)/2 | (12607836851u+4545201245)/4 | 3 |
| 31,21 | 446827478 | 1162261467 | (5634268049u+2166075210)/2 | (15046824627u+5784700618)/4 | 1681 |
| 31,28 | 446827478 | 1162261467 | (5634268049u+2166075210)/2 | (11265659571u+4331044554)/4 | 1849 |

## Replay

The [independent streaming C++ compiler](https://github.com/eliottcassidy2000/math/blob/ecd138bfca6f48ff8acf8a1c528e4b7f2a589795/research/fermat-collatz-two-raw-square-joins-length31.cpp) uses the original affine lower-envelope pruning and individual square guards, deterministic 64-bit prime tests for the odd factors, and literal prefix lookups on both sides. Compile with `g++ -O3 -std=c++17`; run at both 30 and 31. The rows above are the three output pairs at 31 in traversal order. The fallback for large 2-adic valuation retains the candidate and so cannot invalidate the exclusion. All source affine arithmetic is exact in the stated range.

```python
data = [
 (3, 5097397137, 1837642423, 12607836851, 4545201245),
 (1681, 5634268049, 2166075210, 15046824627, 5784700618),
 (1849, 5634268049, 2166075210, 11265659571, 4331044554),
]
for m, a, c, b, d in data:
    sq = {x*x % m for x in range(m)}
    assert not any(2*(a*u+c)%m in sq and (b*u+d)%m in sq
                   for u in range(m))
```

This check multiplies both raw sums by 4, preserving integrality of their square roots if the original mark holds. It is a joint obstruction at each listed modulus, not independent square-residue tests on the two landings. The 31 result is uniform in k≥7. At 32 the same initial compiler emits 21 compatible pairs, and elementary joint local screens already reduce that bank; a finite local pass is not an integer witness.
