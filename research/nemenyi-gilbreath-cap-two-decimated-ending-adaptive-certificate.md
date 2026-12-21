# A cap-two collar replaces the binary reset in the decimated Gilbreath certificate

The [224-ending stride-32 certificate](https://github.com/eliottcassidy2000/math/blob/0b4c56fa9e68edcf35ab40cf10e70e610346b63d/research/lagrange-gilbreath-decimated-prime-endings-224-read-receipt.md) only needs **cap two** at row 144, not a binary reset at 146. Under that weaker verified finite hypothesis the same bank stops after **157.00 reads on average** (worst case 224) on its eligible million-gap endpoints. The scan of larger strides also finds **221 fixed reads** at stride 2048, but only from endpoint 450,560 onward.

## The first observed odd driver starts a lasting local binary phase

Assume the overall half-gap cap B, and suppose row R is capped by two throughout the slice of ancestry of a named right edge. For a fixed endpoint, the old-driver windows inside row R are nested: each one ends at the same right edge and adds one new entry on the left. If an odd driver at depth r≥R is observed it is exactly 1: its entire cone has cap two. Its window contains a 1 in row R, because an all-even cap-two window has only even differences. Every later driver window still contains that 1. By [the extreme-shelter lemma](https://github.com/eliottcassidy2000/math/blob/04b82804bea5074ff200e65b5fd4112056335d35/research/riemann-gilbreath-arbitrary-cap-extreme-shelters.md), the strict input excludes the value 2 from every later window. Therefore all later drivers on this right edge are binary, even if other right edges have not cooled at the same depth.

Thus **B−1 observed odd drivers at any depths ≥R suffice for B≥2**, even when other drivers in between are entirely unread. Before the first one the incoming height is ≤B by the overall cap. The first one and each later one reduce a height above 1 by precisely 1; once safe it stays safe because the later drivers on this edge are binary. No measurement or exact index for the first strict row-R input is needed. This is a persistent certificate, unlike a first hit without a suffix condition. It assumes cap two across the relevant old slice, not cap two only at a single checked cell.

In the [million-gap replay](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md) B=77 and the actual row-144 cap is 2. The same earlier contiguous parity count of 76 ones certifies endpoints j≥309 with its original cutoffs, now using that cap-two claim instead of the later global binary row. The first 309 cases are directly verified as before. Global cap two at any fixed row is still false on unrestricted prime prefixes by [the actual consecutive-prime obstruction](https://github.com/eliottcassidy2000/math/blob/c363b7776cdc6862edfc5d6bbae2954f2c865f83/research/nemenyi-gilbreath-no-fixed-binary-reset-consecutive-prime-tuple-obstruction.md).

## Sharp stride scans, keeping the old driver set for comparability

For p_j indexed from p_0=3, put b(j)=(p_j−1)/2 mod2. A stride L=2^s bank reads b(j−aL) for a=0,…,K−1 and obtains driver e_(aL−1)(j)=Δ_L^a b(j). Retain the old convention aL≥147 (this discards the newly eligible depths 144 and 145 if a stride happens to hit them). The smallest K for which every eligible endpoint j≥(K−1)L, j<N pays the required 76 under this convention is:
```
L        8     16     32     64    128    256     512    1024    2048
K      237    235    224    226    224    224     226     225     221
look  1888   3744   7136  14400  28544  57088  115200  229376  450560
```
Each minimum at K is exactly 76; at K−1 there is an eligible endpoint with 75. For stride 2048 that latter witness is j=531246, prime 7,864,247; it also attains equality at 221. For stride 32 the corresponding witness is j=482154, prime 7,086,437. The failing K−1 endpoint also fails all smaller budgets with the same stride, by monotonicity of the count on that endpoint. This is sharp only within these particular contiguous single-lane banks and the given count test.

Use feedback to stop at the first K for which the running count reaches 76. It needs no extra read. The endpoint's nested sequence of measurements makes this an actual stopping rule, not a retrospective choice of stride.
```
stride   endpoints with complete worst-case bank     mean     median   p90   p99   max
32                           1,041,440             156.999735    156    173   188   224
2048                           598,016             153.007410    153    169   184   221
```
For stride 32, exactly 651,850 eligible endpoints stop by read 160. The shorter average uses variable physical prime-ending reads, not counts of already-produced driver bits. No fault tolerance is asserted for this stopping rule.

Replay: sieve the stated finite prefix. Store b(j) on the whole endpoint index; at each step r compute its backward shift-XOR by L to obtain the next column. Starting at r=ceil(147/L), add the bits to endpoint counters. Test all currently eligible endpoints j≥rL for the fixed bound at K=r+1. For the adaptive histogram restrict throughout to endpoints where the full stated worst-case budget exists, and place each in the bin of its first threshold crossing. Independent bit-sliced counting uses a shift across words and ordinary binary carries on the per-endpoint counter planes. Neither computation uses an integer driver comparison. The only integer inputs are the supplied finite caps and the already checked early wall.
