# The exact three-bit obstruction for four untwisted-wave probes

This extends [the one-error placement theorem](gauss-wave-all-banks-one-bit-and-many-whole-erasures.md) on an even spatial ring of size N, with full N-tick traces. An injective bank of at least five distinct probes always has scalar distance at least four. For an injective bank of exactly four probes, distance is three precisely when three of its probes form the equally spaced triple {x,x+N/3,x+2N/3} (so 6 divides N). Otherwise its distance is at least four. This is the threshold for one scalar wrong bit plus one announced scalar erasure, not for losing a full probe.

The earlier theorem excludes distance one and two in an injective bank of four or more probes. Suppose a nonzero difference has total weight three. There is a zero probe; move it to 0 and write the other traces as F_j v, where
```
F_j = z^(1−j)(1+z²+…+z^(2j−2))  in F2[z]/(z^N−1).
```
If any trace is a singleton, it forces v to be a unit. Thus every other probe is nonzero. Weight three can then occur only in a four-bank, with three singleton traces. The three F_j would need the same support size, whereas min(j,N−j) is attained at at most two distinct nonzero indices. This is impossible.

The only remaining case is one trace y of weight three. Every other zero probe d besides 0 satisfies F_d y=0. Multiplication by 1+z² implies z^(2d)y=y. If 2d=0 mod N then d=N/2, and F_d is a full parity class; its product with an odd-weight y cannot vanish (evaluate at z=1 on each parity class separately, or note that it yields the sum of an odd number of parity masks). Otherwise translation by 2d acts without fixed points and preserves a three-point set, so its order is three. Hence N is divisible by six and y is a translate of 1+z^(N/3)+z^(2N/3).

Within one parity class, regard step two as the unit step on the N/2 cycle. The three terms of y are evenly spaced there, separated by q=N/6 steps. Multiplying by the consecutive interval of length min(d,N−d) counts that interval by residue mod q, repeated across the parity class. This vanishes iff every residue count is even, i.e. the length is a multiple of 2q. The only positive possibilities are d=N/3 and d=2N/3. Thus weight three requires exactly the stated zero triple and cannot occur with a fifth probe.

Conversely, in an injective four-bank with that triple, let I be the common kernel of F_(N/3) and F_(2N/3). This is an ideal, containing y=1+z^(N/3)+z^(2N/3) by the interval calculation. The remaining probe multiplier preserves I and is injective on it by bank injectivity, therefore surjective on it. It hits y, producing total weight three. For example at width 36 the injective banks {0,1,12,24} and {0,1,2,3} therefore differ on this fault test: the former fails and the latter succeeds.

At any width admitting five probes, this delineates exactly when the weight-three obstruction at four calls for a fifth site. It does not model the twisted seam or infer prime-gap behavior.
