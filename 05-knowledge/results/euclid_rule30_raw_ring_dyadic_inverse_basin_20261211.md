# Raw cyclic Rule 30 has a dyadic inverse-period law

This is the actual binary rule f(l,c,r)=l XOR (c OR r) on a periodic spatial ring, not the derived trit system. It is a statement about periodic rings and their zero basins, not the infinite single-seed center column.

**Theorem.** If a mixed binary target has least spatial period m, every spatially periodic one-step predecessor has least period m or 2m. The two types never coexist for one target. Every mixed target has at least one of these types. Consequently on a ring of width mD the entire iterated backward tree of the target is exactly the repetition of its tree on width m·2^v₂(D).

In particular every nonconstant periodic configuration eventually reaching zero has least spatial period 3·2^k. If 3 does not divide the width, the zero basin consists of only the two constant configurations. If the width is 3·2^k·s for odd s, its labeled zero basin is a copy, by repetition, of the width-3·2^k basin, at exactly the same first-hit times.

## Two seam bits and rank collapse

Sweep backwards through a target, with seam state (c,r). At the letter a the map on the seam is (c,r)↦(a XOR (c OR r),c). Read one target period and consider the resulting deterministic map on four states. A periodic predecessor corresponds to a cycle of this map. A seam cycle of length j closes after jm sites and yields least period jm: any period of the predecessor is also a period of the target, and conversely a repetition of its input seam marks precisely a whole spatial-period closure.

For a mixed target, start the sweep at a zero. After it the seam lies in {00,10,11}. Under the next output letter b, both 10 and 11 map to the same seam. So the return map has image size at most two, and its cycles are fixed points or a unique two-cycle. A two-cycle consumes the entire cyclic part, excluding fixed points. Thus the period can at most double at each backward step and no step can introduce an odd factor. The homogeneous all-zero target has just the two homogeneous preimages. The all-one target forces exactly the three phases of repeated 100 (each input one is followed by two zeros, and the gaps cannot exceed two). This gives the single factor of three and proves the zero-basin decomposition.

For comparison, [Wolfram Institute's formal catalog](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/CATALOG.md) includes the global preimage bound and the homogeneous or eventually homogeneous preimage formulas. The rank calculation gives the additional arithmetic closure on periodic rings.

## Exact census

Backward layers contain all exact first-hit words, with no repeats: forward evolution determines the unique parent and the all-zero self-loop is omitted. The first period-96 witness can be found **without enumerating width 96**. Scan the width-48 basin for the earliest previously mixed target of full period 48 whose return map on seams has a two-cycle. Every first insertion of period 96 must occur this way.

```
width    labeled zero basin   max first-hit time   earliest full period
  1                    2                  1                  0
  3                    8                  3                  2
  6                   62                 10                  4
 12                  242                 17                 10
 24                5,378                147                 18
 48           10,056,002             40,141                 66
 96            not counted       at least 40,141         2,129
```

Width 48 was exhaustively replayed using both 12-bit and 8-bit chunks, and the forward recurrence independently verifies the depth-40,141 witness `111001111100111011111111100000000001110001110111`. The modular layer checksum Σ depth·layer_size modulo 1,000,000,007 is 646333842. Width 96 has exactly 96 full-period words first hitting zero at its earliest full-period time, including `011111110010010100000011111001111111111001100110100000000100100011110100000010000000000010001000`. The direct forward replay confirms its first-hit time 2129. This does not assert a bound on the complete width-96 basin or a growth law past these depths.

[Exact reverse-seam replay](../../03-artifacts/scripts/euclid_rule30_raw_ring_inverse_basin_20261211.js).
