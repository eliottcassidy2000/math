# Joint chord and incoming-height census on the million-gap panel

Combine the [incoming cap-and-parity box](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md) with the [prime-ending edit cost of a length-128 chord](https://github.com/eliottcassidy2000/math/blob/1dc5a7121d411b22def3f72f7a4a0920fa06b227/research/hardy-gilbreath-dyadic-chord-prime-ending-edit-distance.md). The exact joint minimum surplus on the supplied finite prefix is **nine** using only post-reset driver rows **146–255**. Taking the worst height and worst driver count separately would give minus five, so neither separate statistic proves this shorter band sufficient.

Use the first N=1,048,576 half-gaps starting at prime 3, and endpoints 256≤j<N, where j is the index of the newly appended half-gap. Set:
* U(j): the maximum incoming value at depth 146 in the independent-lift box, using the exact finite row caps and clean top parities, not exact individual driver heights;
* W(j): the number of odd drivers in rows 146–255 at that same endpoint (110 reports);
* D(j): the prime-ending edit distance to silence for the full dyadic band 128–255, using the 257 ending marks immediately up to the current endpoint prime.

Once the given binary reset is reached, U(j) can be reduced to the safe set {0,1} by W(j) binary ones if W(j)≥max(0,U(j)−1). The joint table gives:
```
global max U = 34
global min W = 28
global min [W − max(0,U−1)] = 9.
```
At the first tight endpoint j=481263, the current prime is 7,072,547 and (D,U,W)=(58,20,28). Thus clean incoming comparisons and the supplied finite caps/reset suffice even if nine of those 110 *post-reset driver reports* falsely lose a 1. The test does not cover nine corrupted raw prime endings, nor faults in the pre-reset readings.

The lowest edit cost class is quite different from the first tight surplus: D=38 occurs three times, always with U≤9 and W≥51, and has exact surplus minimum 43. The next classes are:
```
D      frequency      max U     min W     min joint surplus
38             3          9        51               43
39            12         17        50               36
40            19         16        45               36
41            74         20        43               35
42           102         19        41               29
43           233         24        43               26
44           466         27        38               24
45           672         25        38               21
46          1050         24        37               25
47          1557         24        39               29
48          2678         28        37               22
49          4571         26        37               22
58         83220         29        28                9
```
The exact joint minimum need not combine the extremes of its cost class either. The shape of a low-edit class supplies a useful finite screen here, not a monotone law or a bound in new prime ranges.

## Independent loop recipe

Sieve all primes through 16,290,089. Use 0-based p[0]=3 and a[j]=(p[j+1]−p[j])/2. Build exact row caps by iterating absolute differences through row146. In a separate pass start with b[i]=a[i] mod2. At row r, the old right driver read for endpoint j is b[j−1−r]. If r<146, update each endpoint's exact coset interval [l,u] by folding against the parity class [s,t] of that driver, where t is the row cap rounded down to parity s:
```
l' = max((l−s) mod2, s−u, l−t)
u' = max(|l−t|, |u−s|).
```
Initialize [l,u] to the parity class of the new gap in [0,77]. For 146≤r≤255 instead add b[j−1−r] to W; after each row advance the parity array by adjacent XOR. The joint scan reads U=u after the last box update.

For edit cost, let z[i]=(p[i]>>1 XOR p[i+128]>>1) mod2. For i=j−256 the chord endpoints are x=z[i],y=z[i+128], and let w be the rolling sum z[i+1]+⋯+z[i+127]. The cost is min(w+(x OR y),127−w+((1−x) OR (1−y))). Group only after pairing U and W from the identical j. Early endpoints still use the earlier finite checks.

[Arbitrarily large genuine silent prime collars](https://github.com/eliottcassidy2000/math/blob/c363b7776cdc6862edfc5d6bbae2954f2c865f83/research/nemenyi-gilbreath-no-fixed-binary-reset-consecutive-prime-tuple-obstruction.md) prevent extending this table as a global implication from chord cost alone. The present calculation uses all exact finite caps, including the reset, but no individual magnitude read in the incoming box or post-reset report. It moves the finite robustness bound, not the global leading-one conjecture.
