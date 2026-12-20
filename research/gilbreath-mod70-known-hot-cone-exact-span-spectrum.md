# The known mod-70 hot cone has a sharp fixed-span hole

[Gauss's local light-cone test](https://github.com/eliottcassidy2000/math/blob/6d4ee1630fd6324f73d1aaeb979e0c569776b998/research/gauss-gilbreath-shadow-local-lightcone-wheel-test.md) suggests freezing one hot cell's 21 named inputs, rather than the whole cap-six tape. Do this on [Euler's mod-70 depth-21 witness](https://github.com/eliottcassidy2000/math/blob/e6e736eb3ec34542603b457958f6227357a838ab/research/euler-gilbreath-cap-six-proper-wheel-reduction.md). Its only hot cell at depth 20 is the rightmost one, so freeze half-gap indices 18 through 38 (zero-based), while allowing every parity-preserving cap-six lift of indices 0 through 17 and all allowed starting residues. Then the original Euler shadow half-span 126 **cannot** be recovered. The nearest feasible half-spans 124 and 128 both do retain the hot cell, however. This obstruction belongs to the named cone, not every mod-70 lift of the shadow.

The complete finite count by total half-span for this fixed cone is
```
114  90
118  1260
120  4804
122  4201
124  3634
128  20901
132  14435
134  12792
138  10722
140  9346
142  4559
148  5346
150  1970
152  505
154  331
160  40
162  5
```
Total 94,941. Each count is of start residue/word pairs. To replay, take Euler's published 39-gap mod-70 word G, start with one copy at (x,0) for each unit x modulo 70, and at site i apply
```
D_(i+1)((x+2g) mod 70,S+g) += D_i(x,S)
```
only if the destination is a unit. For i<18 use all g in {1,...,6} of G_i's parity; for i>=18 use only G_i. Sum over final residues. The deterministic map uses just a named residue, a running integer half-span and the site index, so the omitted span 126 is an exact exclusion, not a sampling statement. At every permitted span the last depth-20 cell is still two because its entire causal cone was retained; this only forces first cooling at depth at least 21, not equality at every span.

As a separate unrestricted check, for the same shadow and total half-span 126 (do not freeze the cone), the identical recurrence gives 5,007,872, 180,316,672, and 574,221,106,735 start/word pairs on mod 30, 42, and 70 respectively. It does not classify the temperatures of those fixed-span families. Thus the count and the known cone obstruction are different readouts. No primality or actual prime-2 wall claim is made.
