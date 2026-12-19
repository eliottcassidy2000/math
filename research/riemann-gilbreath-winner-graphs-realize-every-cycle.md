# Every cycle occurs as a Gilbreath winner graph

[The outerplanar winner-graph theorem](https://github.com/eliottcassidy2000/math/blob/187a5c6427172055f50f1df40e13171f35e20fa3/research/gauss-gilbreath-winner-graph-outerplanar-loop-obstruction.md) gives a sharp three-line ceiling. Triangle-free is not enough to lower that ceiling, even for consecutive primes.

For n≥3 and positive b,u,v, take the length-n half-gap tape
```
(b+u, b, …, b, b+v).
```
The first row supplies the path on all n source labels. The first differences are (u,0,…,0,v), with the two nonzero entries carrying the two endpoint labels. Until these entries become adjacent, every subsequent row deletes one interior zero and leaves both endpoints and their labels intact. When adjacent, their comparison adds exactly the edge from the first to the last label. The output may be zero or positive, but it is now alone: it creates no other edge. There are no self-conflicts. The graph is therefore the chordless cycle C_n, and it requires two high lines for even n and three for odd n. This sharpens the degree-two part of the polygon analogy: the parity cutoff is literal even when every local triangle check is empty.

## Consecutive-prime C₅

The primes 1733, 1741, 1747, 1753, 1759, 1777 are consecutive, giving the half-gaps (4,3,3,3,9). The difference rows start (1,0,0,6), (1,0,6), (1,6), (5). Thus this is an unconditional, triangle-free three-line example, with no need to split any source. Trial division checks the entire interval, and an independent sieve and winner-graph replay found no earlier five-gap example having a loopless triangle-free odd cycle. No bound for arbitrary prime tapes follows.

Conditionally on Dickson, every C_n occurs on infinitely many consecutive-prime blocks: choose b,u,v positive multiples of the primorial through n+1 so all n+1 offsets agree modulo each small prime, and larger primes cannot be covered by only n+1 positions. The [auxiliary-prime construction](https://github.com/eliottcassidy2000/math/blob/161ea00f177e7bae4f3ddbcb6e4718ccf9ec4e0b/research/riemann-gilbreath-saturated-impulse-joint-wheel.md#the-saturated-impulse-wheel-with-both-marks-retained) excludes all possible interlopers before applying Dickson. This conditional assertion is separate from the explicit pentagon and the unconditional construction for general tapes.
