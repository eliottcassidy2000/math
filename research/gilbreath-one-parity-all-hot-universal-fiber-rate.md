# The cap-four ambiguity rate is universal for all-hot rows

The [cap-four reflection grammar](https://github.com/eliottcassidy2000/math/blob/b6258697dd25f37cf52cb418d63073d9571bbdb0/research/gilbreath-one-parity-cap-four-reflection-and-fiber-rate.md) extends to any integer hot heights x_i≥2, with no upper bound. The largest fiber of all first-cooling queries of either single parity has log₂ size (log₂3)n/3+O(1). For every fixed height cap B≥4 (or no cap), supplying the exact histogram changes the logarithm by at most O(log n) at the extremal rate. No assumption on prime realization is made.

## Count delayed probes, not the whole reflected history

From the entire response read R_i: the largest allowed-parity append that first cools at i, obtained by rounding S_i+1 down, with S_i=Σ_{j≤i} x_j. Let b_i=R_i−S_i∈{0,1} and D_i=R_i−R_(i−1). These are positive even increments (all heights are hot). At the start S_(-1)=0 and R_(-1) is the parity bit; the odd probe h=1 may be set aside. For any probe in the nominal bucket R_(i−1)<h≤R_i, the previous part of the sweep was ordinary subtraction. In increasing order these probes give incoming heights
```
y = 2 + b_(i−1) + 2j,   0≤j<D_i/2.
```
They all satisfy y≤x_i+1. A probe fails to cool at its nominal position exactly when x_i−y≥2. Since x_i=D_i+b_(i−1)−b_i, the number of delayed probes in this bucket is
```
J_i = max(0, D_i/2−1−b_i).
```
The formula is exact even if delayed probes bounce many more times: the query only checks whether their eventual report is later than i (including no cooling). Thus every D_i≥4 reveals the new rounding bit b_i, regardless of cap. At D_i=2 there are only transitions 0→0, 1→0 and 1→1, because 0→1 would give height one.

## Bound and saturation

A run of t twos followed by any increment ≥4 has at most t+1 compatible paths from any given incoming bit: the bit can fall at most once during the run, then the following output bit is prescribed. A terminal run of t twos has the same bound. The product of these chunk counts is O(3^(n/3)), as in the cap-four proof. Any extra reflection observations can only reduce the count. In the other direction the cap-four packets 224, 233, 323 have identical complete responses after the appropriate fixed sentinel, and their concatenations already attain the exponent. A largest histogram subfamily loses at most a factor m+1 for m packets. Thus higher folds create no new hidden digits at the exponential scale.

**Exact checks.** Enumerate all rows at caps 4,…,9 and lengths 1,…,5, for both parities (144,034 row/parity cases including repetitions across caps). Sweep every probe through the row sum plus one; larger probes never cool. At every bucket the measured number of delayed reports matches the formula above. The upper bound itself is not computational.
