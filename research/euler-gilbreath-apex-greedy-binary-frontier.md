# The normalized-apex width/read frontier has an exact binary greedy rule

At the frozen tape let N=4,692,519=0x479a27. At widths 1498≤m≤5593, d=N+m−1=0x47a000+u with u=m−1498<4096. The normalized binary apex depends on the appended source labels in [N,d] that are submasks of d. Any submask missing a set bit of the fixed high-prefix 0x47a has index at most 0x478fff<N: the least set bit of 0x47a has value 2. Conversely any submask retaining that high prefix has index at least 0x47a000>N. Thus the exact raw parity cost throughout the block is **2^popcount(u)**.

Given a certified maximum width W in that block and budget 2^r, the largest eligible u retains the first r set bits of W−1498, from highest to lowest, and zeros all later bits. It is the largest binary integer at most W−1498 with at most r ones. At the first differing bit any proposed larger competitor either exceeds W or needs another one beyond the r used. Individual raw-bit necessity follows by changing that supported input between positive gaps 1 and 2.

For the [verified W=2838](./gauss-gilbreath-2809-hybrid-suffix-quota-replay.md), u=0x53c and the frontier through that endpoint is
```
1498:1, 2522:2, 2778:4, 2810:8, 2826:16, 2834:32, 2838:64.
```
If future cooling reaches W=3056, the readout frontier would instead be
```
1498:1, 2522:2, 3034:4, 3050:8, 3054:16, 3056:32.
```
The second line is conditional, not a cooling certificate. The inexpensive 4-bit target at 3034 gives a specific address to aim for rather than optimizing width alone. The original prime-2 wall remains a separate zero-read observable on each certified prefix.
