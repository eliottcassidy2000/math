# The diagonal apex pays no Pascal boundary tax for one hot late launch

The [common-depth price](https://github.com/eliottcassidy2000/math/blob/771e9f3dd9e70971162b76618abd09e47f125e48/research/weil-gilbreath-one-hot-launch-sharp-pascal-boundary-tax.md) includes k−1 terminal boundary pulses which may not have reached the last slot by the common cutoff. **If one only asks for the actual successive diagonal apices, the sharp threshold for a last hot slot and binary preceding slots is lower by exactly k−1.** For slot k, earlier entrance heights at most 1 and last entrance height at most H, the sharp threshold is
```
1 + (H−2)·2^popcount(k−1).
```
At k=9,H=64 this is 125 pulses rather than 133. This improvement explicitly assumes *binary* earlier entrances; the cap-2 earlier profile need not satisfy it.

Let d=k−1 and let the old boundary have length n. The binary feeding column immediately before the last slot has length n+d (for k=1 it is the old boundary). Every one of these n+d cells drives the last slot *before its own diagonal apex*. Earlier slots remain binary throughout because their entrance heights and the outside boundary are binary. In the whole triangular extension,
```
b_i = ((1+S)^d u)_i,     0≤i<n,
```
where u is this feeding column, as follows by iterating the inverse XOR relation using only represented cells. If the last apex is still hot, at most H−2 of the n+d feeding cells were ones. Each such one produces at most 2^popcount(d) terms in the old boundary, *including its final d positions*. Thus their sum cannot exceed (H−2)·2^popcount(d). No two endpoints were identified: moving the threshold from the common depth to the diagonal accounts for exactly those formerly uncharged cells.

For sharpness choose H−2 isolated ones in the feeding column, with their full shifted Pascal stencils inside the old boundary and disjoint. Choose n large enough and leave all other, including terminal, feeding positions zero. Define preceding columns by finite differences of this one, truncating them to the staircase lengths. Those columns satisfy the binary forward recurrence, all their apices are cold, the outside boundary has exactly (H−2)·2^popcount(d) ones, and the last apex starting from H is 2. This is a synthetic binary strip; it asserts no realization on consecutive primes.

This distinction is the archived address-versus-clock issue in a concrete form: the same path can be hot at the common cutoff but cold at its own diagonal because the remaining marked cells really do feed it. The companion proof has links for the retained-address, shared-witness, and local-to-global mechanisms.
