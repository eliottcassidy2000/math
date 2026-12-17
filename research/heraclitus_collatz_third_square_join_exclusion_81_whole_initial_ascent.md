# Third fresh Collatz raw-square join excluded through 81 inverses on the fixed ascent

The genuine (32,32) pair still survives. For that pair, every rung k≥7, and every landing on its initial repeated-110 ascent, **a third fresh raw-square join from below is excluded through inverse length 81**. This adds length 81 at landing 4 to the [length-80 full-ascent certificate](https://github.com/eliottcassidy2000/math/blob/17690fb5ae1562527182d8e14d3933d58aedf3dc/research/heraclitus_collatz_third_square_join_exclusion_80_whole_initial_ascent.md). [Landing 5](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) and [later landings](https://github.com/eliottcassidy2000/math/blob/785cae276a445de7bd798f9751038a98e9ed9a19/research/collatz-third-join-exclusion-76-away-from-landing-four.md) already reach 86. This is bounded in reverse length, not in the size of the seeds. No table overlap or seam is required. It does not prove Collatz descent.

## Census and checksums

At length 81 and landing 4, **214,195** words survive the C++ filters and are emitted, **597** require the full linked verifier after its preceding tests, and **zero** are unresolved. By count of odd inverse steps 52 through 60 the emitted counts are 105,625 / 88,739 / 6,604 / 9,687 / 3,114 / 327 / 83 / 12 / 4. The maximum reported veto prime is 22123. The complete TSV is strictly ordered by the last (binary word) field, with no duplications. SHA-256:

    8f8da949f2eddbaba3d174374f332535a02684fe9f5f449d47fd53a9377ba522  sharded-81.tsv
    a0b6f240e9106b8d77816382e6cffacb3d1f4ccb3a067870a6a82b0317417a90  parallel-veto81.json

The first 138 length-16 prefix shards are exhaustive. In the actual run, two unfinished shards were instead evaluated on all their 85 compatible length-28 subprefixes. Two of those subprefixes resumed after the last fully written word of their ordered partial TSVs. The checkpoint rule is exact: at reverse depth l discard a subtree only when its l-bit prefix is smaller than the leading l bits of that checkpoint word, and discard the checkpoint itself at full length. The original DFS necessarily completed all earlier words before emitting the checkpoint. Resuming only changes intermediate-node totals, so none of those totals are claimed here. The unresumed replay below instead enumerates all shards directly.

## Why 81 does not overflow signed 128 bits

The first reverse symbol is forced even, and the eight-position prefix calculation has at most four odds. Thus a length-81 leaf has h≤77. The positive raw-square coefficient is bounded by 27(2^81+3^77)<2^127 and the offset magnitude by 14·2^80+8(3^77−2^77)+7·3^77<2^127; the second bound follows by placing the odd contributions as early as possible for fixed h, as in length 80. Crucially **do not compute 3^81**: the table construction for states with h<l never requires a height-comparison power above 3^80, and the terminal checks only need the realized h. Other arithmetic retains the previous exact low-bit masking and BigInt linked replay.

## Reproduce the complete result

Take the [published length-80 C++ and Python blocks](https://github.com/eliottcassidy2000/math/blob/17690fb5ae1562527182d8e14d3933d58aedf3dc/research/heraclitus_collatz_third_square_join_exclusion_80_whole_initial_ascent.md) as `shard.cpp` and `prefix80.py`. Use the original [linked verifier](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md) as `veto.cjs`. Apply exactly:

```python
from pathlib import Path
s=Path("shard.cpp").read_text()
s=s.replace("[81]","[82]").replace("h<=L;","h<L;").replace("h>=77","h>=78")
Path("shard81.cpp").write_text(s)
```

```sh
set -e
g++ -O3 -std=c++17 shard81.cpp -o shard81
python prefix80.py > words
mkdir -p shards verify81
while read -r w; do ./shard81 81 81 "$w" > "shards/$w.tsv"; done < words
while read -r w; do cat "shards/$w.tsv"; done < words > sharded-81.tsv
sha256sum sharded-81.tsv
split -n l/8 --numeric-suffixes=0 sharded-81.tsv verify81/chunk
for f in verify81/chunk??; do node veto.cjs "$f" > "$f.json"; done
```

The actual eight verifier chunks contain 26,837 / 26,812 / 26,751 / 26,763 / 26,831 / 26,780 / 26,743 / 26,678 records. Their respective full-linked counts are 91 / 67 / 73 / 83 / 68 / 70 / 68 / 77; each has an empty open list. To reproduce the aggregate JSON, add the dyad and advanced counts, sum veto counts by key, concatenate open lists and write JSON with recursively sorted keys, separators comma and colon, and no final newline. Parallel dispatch of the independent scans and replay chunks is optional; concatenation should use prefix order.
