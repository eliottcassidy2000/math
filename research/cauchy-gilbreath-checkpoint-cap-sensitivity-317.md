# The same Gilbreath checkpoint under several future caps

The [earliest-depth renewal replay](./cauchy-gilbreath-multistage-original-word-optimal-depth-248.md) applies to any future half-gap cap H at least the largest half-gap in the old prefix. The actual prefix ending at 299,903 has maximum half-gap 43. Hence H=43 is the smallest valid uniform cap for the proof without an extra entrance estimate. Re-running the same exact plan with C_H(k)=2^floor(log2(k))(H−2)+(k−1)(k+2)/2+1 gives:

| allowed half-gap cap H | successive apices guaranteed | terminal depth |
|---:|---:|---:|
| 43 | 317 | 26,173 |
| 48 | 299 | 26,271 |
| 64 | 248 | 26,126 |
| 96 | 187 | 25,952 |

The H=64 entry uses the generic prices so that all four rows are directly comparable. [Exact small-width cooling](./cauchy-gilbreath-small-width-cooling-prices-249-appends.md) separately raises that entry to 249.

For finite replay replace 62 by H−2 and the search limit 340 by 470 in the linked program; replace its terminal assertion with the corresponding pair in the table. The witnessed batch sizes for H=43 are 7,7,7,7,7,15,7,7,15,14,15,15,14, followed by twelve batches of 15. For H=48 use 7,7 followed by nineteen batches of 15. For H=96 use 7,7,15,7, eight batches of 15, then 31. The final depths may extend beyond the *original* edge because the first edge of the final batch is longer by the previous appended count. The schedules do not use that extended depth to restart from the original parity word.

The table is about uniformly capped arbitrary continuations, not actual long-range upper bounds on prime gaps and not a certificate of the next failure.
