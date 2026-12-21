# The Gilbreath one-pulse overlap graph

This extends the [prime-ending chord tensor](https://github.com/eliottcassidy2000/math/blob/6c8b82dfb22ece8232a8c462722401af35cd7ee1/research/riemann-gilbreath-dyadic-prime-ending-chord-tensor.md) and the [joint zero kernel](https://github.com/eliottcassidy2000/math/blob/7d5b09618c11608c4c325650ab9bf49143a04c48/research/erdos-gilbreath-shiu-zero-driver-collars-exact-prime-ending-kernel.md) to bands with **at most one** nonzero driver per endpoint. All arithmetic in the overlap graph is binary. It describes parity, not the signed integer difference triangle.

Write (e_r(j)=\Delta^r x_{j-1-r}) for the driver at endpoint (j), where (x) is the raw half-gap parity tape. Let (H=2^m\ge4), (j\ge2H). The band (b(j)) consists of (e_{H+t}(j)), (0\le t<H). Write (E_t) for a single pulse at the zero-based position (t).

## Exact graph

The subgraph on band weights zero or one has only
```
0 -> 0
E_0 -> E_0
E_(H-2) -> E_(H-1) -> 0.
```
All other one-pulse states are isolated there. In particular, if an interior pulse is followed by another low-weight band it must be at the penultimate position, and must move to the last position. The only persistent nonzero branch is at the first position.

Proof: for a band (b) at (j) and (v) at (j+1), Pascal gives
```
b_t = v_t + v_(t+1),  0 <= t < H-1.
```
There is no restriction here on (b_{H-1}). If (v=0) the prefix of (b) vanishes; if (v=E_0) it is (E_0); if (v=E_{H-1}) it is (E_{H-2}). Every other (v=E_t) has two ones in that prefix. These cases give the graph for (H\ge4), including the directions of the transient arrows.

The equations are also sufficient on binary tapes, jointly for any number (J) of successive endpoints. Put (z_i=x_i+x_{i+H}). The band is the unit triangular binary Pascal transform of a reversed length-(H) window of (z), and the displayed equations assert exactly that successive windows overlap in (H-1) places. Thus a compatible chain determines, bijectively, its (H+J-1) input bits of (z). Those input bits are independently prescribable on an arbitrary binary tape: each equation for (z_i) solves for (x_{i+H}) from (x_i), in increasing order. Likewise (x_i) prescribes the next mod-four ending bit after the first one is chosen.

There are exactly **four** chains of any fixed length (J\ge2), representing the two loops, the transient starting at the last position, and the transient starting at the penultimate position (truncated at length (J)). On an IID fair model for prime-ending bits, therefore, the probability that each of (J\ge2) consecutive bands has weight at most one is (4\cdot2^{-(H+J-1)}), not the product of (J) single-band probabilities. The all-zero chain alone costs one quarter of that event in the fair model. This is not a prediction or an estimate for actual primes.

## What persists on the actual ending chord

For the zero loop the shared chord is constant. For the (E_0) loop the shared chord alternates: the inverse Pascal transform sends (E_0) to the all-one halo (z), and (z_i) is the consecutive difference of the chord. For the two transient arrows, the known pulse must remain next to the outgoing boundary of the overlapping reads. An arithmetic proof for long runs with at most one pulse can therefore focus on the constant and alternating chords, with at most two exceptional endpoints at the beginning. The [joint zero-kernel note](https://github.com/eliottcassidy2000/math/blob/7d5b09618c11608c4c325650ab9bf49143a04c48/research/erdos-gilbreath-shiu-zero-driver-collars-exact-prime-ending-kernel.md#Genuine-prime-collars-even-at-several-moduli) gives arbitrarily late genuine zero collars via Shiu; the constant branch cannot simply be excluded by primality. No occurrence assertion for the alternating branch in arbitrarily long consecutive-prime strings is made. No arithmetic reset or left-wall bound follows.

## Three archived mechanisms in the same calculation

* The [signed Collatz table arcs](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) distinguish marked dynamical edges from incidental overlaps. Here the edge actually is a registered overlap of (H-1) bits: it is a binary shift graph after conjugating by Pascal, not an independent reset at each endpoint.
* The [tagged divisor shore](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) turns a compressed incidence board into a unit triangular read. Here the triangular matrix identifies which common source is counted just once; it explains why (H+J-1), not (HJ), is the joint cost.
* The [odd-prime shared fold tensor](https://github.com/eliottcassidy2000/math/blob/f09153776de0e061a213953250e9bf752b50e83c/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md) counts named intersection addresses on two apices. Here signs disappear modulo two, and individual raw errors still act on whole Pascal columns; [Euler’s margin replay](https://github.com/eliottcassidy2000/math/blob/fbf27468767796b67ff19d108a56c386a7012f5a/research/euler-gilbreath-million-raw-parity-error-bound.md) uses exactly those columns. This overlap classification is a joint constraint on nearly empty bands, not a bound on how many raw errors are safe.
