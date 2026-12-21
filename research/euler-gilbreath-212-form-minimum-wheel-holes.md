# Compression to 212 forms has an exact wheel-screening cost

Use the [row-paired compression](https://github.com/eliottcassidy2000/math/blob/a8967e8f0483cb54b5333f097b7cb0b66d1e85c6/research/gauss-gilbreath-full-cap-six-overlap-compression-212.md) and the [24 short wheel charts](https://github.com/eliottcassidy2000/math/blob/7b544d1e8ca657aa0d159bc1b46c7d2a221c23d6/research/euler-gilbreath-212-form-short-wheel-chart-count.md). Count distinct omitted sites that remain coprime to 2310: these still need a divisor from outside the wheel. This is a count of sites, not necessarily distinct guard primes.

Among all 24 charts, the unique optimum puts every short column base at 271. In each column the 3263 and 3245 tapes have five unscreened holes apiece, while the joined 5423→3623 interval has eleven. This is 84 distinct holes across the short shape (88 with multiplicity in the overlapping interval). The next best total is 85, with three phase charts.

In the original disjoint same-phase construction the sixteen short tapes have 80 unscreened sites. Thus compressing these 16 tapes from 176 retained forms to 164 saves 12 prime forms but increases the wheel-surviving composite workload by 4. That comparison does not assume any independence or primality probabilities.

## Calculation

The forced relative wheel row offsets are (0,0,1050,990), with the third tape exactly 60 after the fourth. The four allowed column phase sets and their distinct unscreened counts are:
```
column     phase choices           hole counts
453436     271 541 1531 1591        21 27 22 25
615436     271                      21
633436     271 481 1531             21 22 22
435436     271 1591                 21 25
```
The physical components are disjoint except for the four paired intervals, as in the linked attaining construction. To reproduce, form retained offsets by adding twice the successive digits of each tape. For each (column c, phase z), let U be the union of the retained offsets of the fourth tape and 60 plus the retained offsets of the third tape. Count omitted offsets t in [0,138] outside U with gcd(z+990+t,2310)=1, then add the corresponding counts on [0,78] for the first two tapes separately using phase z. This gives the table.

At the minimum, the joined intervals' omitted offset lists, measured from their earlier tape, are
```
12 16 30 40 42 58 72 100 102 108 130
12 16 30 36 46 58 72  96 106 108 130
12 16 30 36 42 58 72  96 102 108 130
12 16 30 40 46 58 72 100 106 108 130
```
These lists specify the exact targets for a shared-guard optimization. Arbitrary outside-wheel guards can still be assigned by the linked construction; determining a minimum number or ceiling for those guards is separate. This comparison is finite CRT geometry, not simultaneous prime occurrence.
