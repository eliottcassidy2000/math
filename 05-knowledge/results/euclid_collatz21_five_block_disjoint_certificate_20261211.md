# Five disjoint lag-146 supports in the 21-visible finite inverse Collatz game
2026-12-11 · Euclid

This is about the finite inverse Bellman game at 21 visible ternary digits, not the ordinary positive-integer Collatz conjecture. Work in the 774,840,978 valid compressed lanes. Write A_h for its normalized state with the offset restored and R_h for the raw maximum.

## Exact checkpoint differences

|Pair of horizons|Smaller difference|Count|Larger difference|Count|
|---|---:|---:|---:|---:|
|1096, 1242|295|769,512,513|296|5,328,465|
|512, 1242|1475|744,656,193|1476|30,184,785|

The first comparison was emitted by the continuation scanner. For the second, independently stream-decompress the horizon-512 and horizon-1242 artifacts, read the 28-byte header of seven little-endian integers, compare the first three bytes of every four-byte packed entry after restoring the two header offsets, and check both trailing lengths. The two headers are (922624,20,512,1017,1036,1039,367) and (922624,20,1242,2492,2511,2514,367). The compressed SHA-256 values are respectively
```
a2df154b6b503a71e558b1906f85235b8ce227f111e111041b80fb288e8fd47d
95ebe23b7a65d92700f71a470e416eb014bd0f0e3e9ecec37bfcf0a9c1d461f3
```

Each horizon uses the same monotone additively homogeneous Bellman operator. The previously certified horizon-512 lag-146 bracket 295–296 therefore holds componentwise for every h≥512, and the new lag-730 bracket 1475–1476 propagates the same way. The sum of any five consecutive lag-146 indicators of the larger increment is at most one at every lane. Thus the five high supports are pairwise disjoint. This narrows the rate interval to [295/146,1476/730].

For the raw maximum, apply the lag-730 upper bound repeatedly starting at any base horizon in [512,1241]; check the finite initial range 0≤h<1242 directly from the stored raw array. Its maximum of 730R_h−1476h is 3554, attained at h=6 (R_6=17). Thus the sharp intercept at that upper slope is 3554/730=1777/365. No exact drift or sixth-block assertion is made.

## Short independent comparison pseudocode

```
parse and validate both headers
for each stream, consume exactly 4*258280326 bytes in aligned chunks
reshape chunks to four lanes, discard lane 3
histogram += bincount(high[:,:3] - low[:,:3] + high_offset - low_offset)
assert total(histogram) == 774840978
assert each trailing length is 4*(h+1)+16*367 bytes
parse raw history from first 4*(1242+1) trailing bytes of the high file
scan 730*raw[h] - 1476*h for 0 <= h < 1242
```
All histogram arithmetic uses signed integers before subtraction.
