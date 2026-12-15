# Periodic supports meet the composite-order decoder cut bound

The [prime-order L1 decoder](https://github.com/eliottcassidy2000/math/blob/477740ad6e3736421564c76badf58ab4a94a2c2c/research/project04-native-cycle-bank-optimal-l1-fault-decoder.md) needs proper-support cuts of size at least 2h−2. Aperiodic composite supports still need a separate argument; here is the uniform periodic part. Write h=2k≥4, take g>2k names, and let Δ_j=|U △ (U+j)| for a nonempty proper support U. At these offsets each Δ_j counts the corresponding cut edges. Let t≥2 be the least period of the shore indicator.

If t<g, every nonzero Δ_j is a multiple of 2g/t, since Δ_j on a basic period is positive and even. Hence this class of support cuts needs no primality:
```
Σ_(1≤j≤k) Δ_j ≥ 2(g/t)(k−floor(k/t)).
```
The shore is nonempty and proper, so t≥2. If g/t≥3, this is at least 6 ceil(k/2), which is smaller than 4k−2 for large k when t=2. But then g/t=g/2≥k+1, and the precise first display gives the needed bound. In general if t≤k, g/t≥(2k+1)/t and also ≥2. Put c=g/t. If c=2, then t=g/2>k, contrary to t≤k. If c≥3 and t≥3, the display gives at least 6(2k/3)=4k. If t=2, c≥k+1 and 2c ceil(k/2)≥4k−2 for k≥2. If t>k, every tested offset is nonzero and c≥2 gives at least 4k directly. Thus the periodic-support case always meets 2h−2.

This partial result isolates the genuinely aperiodic composite-order issue, not an assertion of full-radius decoding there.
