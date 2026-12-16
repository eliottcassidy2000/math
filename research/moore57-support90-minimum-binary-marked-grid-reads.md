# Exact minimum of binary marks for the joint incidence shadow

2026-12-16. Conditional on the 90-site mod-five equality layout. This answers the smaller typed read question from [unrestricted outside walk Grams](https://github.com/eliottcassidy2000/math/blob/bc7700825eebf91548854dc1df7cbf89497e79bb/research/moore57-support90-walk-grams-exact-28-index.md) and uses the cycle calculation in [the joint exterior Smith paper](https://github.com/eliottcassidy2000/math/blob/c121752981be87b7ad191652b3d4388eb9f71827/research/moore57-support90-joint-exterior-gram-smith-at-two-and-seven.md). It concerns an unknown binary vector on the 90 labelled support sites, for which the full joint incidence Gram response is already given. It does not reconstruct packet adjacency.

For each sign let d be the sum, over its support cycles of length l, of

    1 + [l is even] + 2 [3 divides l].

The exact additional cost is d_+ + d_- - 1 scalar bits. A bank attaining it uses **d_+ + d_- - 2 named two-packets and any one named five-packet**. No zero-packets are used. For two 45-cycles this takes four two-packets and one five-packet; for two all-pentagon banks it takes sixteen two-packets and one five-packet. With only two-packet reads the one global constant bit can never be read. The same chosen rows also remove the entire 2-primary obstruction of the stacked integer map, not just its mod-two nullity.

## Cycle stops and the covered bit

Work over F_2. Put P=56I-C-C² and G=P+J. On a cycle, after multiplying by the invertible shift squared, the symbol for P is

    (X+1)² (X²+X+1).

Its gcd with X^l-1 has degree as stated above. The kernel is exactly the cyclic solutions of the corresponding gcd recurrence (Bezout proves equivalence); the first d_l consecutive coordinates uniquely specify one, since the monic recurrence propagates and its solution dimension is d_l. Thus choose those consecutive coordinates on every cycle on each sign. This gives d_+ and d_- named coordinates. Each sign sum is now a linear functional of its selected coordinate values. Its coefficient vector has odd weight, since the constant-one bank has sum 45=1.

Each 45-site sign constant splits over F_2. On the centered spaces J vanishes and P acts, and on the two constants G acts by the two-by-two all-ones matrix (56-2-4=50 is even). Equivalently the full kernel is exactly x_+,x_- in the separate kernels of P with equal sign sums. It has dimension d_+ + d_- - 1. No adaptive procedure receiving one bit per extra probe can distinguish this many free bits in fewer steps. In this argument a two-packet reads x_i+x_j; a five-packet reads the sum of its five coordinates.

## Build the optimal read bank

If d_+=d_-=1 the remaining kernel is already the global constant, read by any five-packet. Otherwise take a sign with d>=2. Leave out one selected coordinate whose coefficient in the sign sum is 1. This leaves at least one selected named anchor on each shore. Take a spanning tree of their complete bipartite grid and read exactly its d_+ + d_- - 2 edges. To verify uniqueness, subtract two vectors with the same Gram and marked outputs. Every read on the tree is zero, so all its coordinates agree. The equality of sign sums then forces the omitted coordinate to equal the common value (both sign sums take the same value on a global constant, and the omitted coefficient is 1). The cycle recurrences give that value everywhere. Finally a five-packet has odd weight and kills this last bit. Full column rank modulo 2 implies a unit maximal minor over Z_2.

Independent modular elimination checked the per-cycle dimensions and consecutive-coordinate bank on every one of the 643 length partitions of 45. The construction and lower bound apply to every pair of partitions. This is a support-observer statement; it does not provide the much richer individual coverage masks for [the packet-edge peeling decoder](https://github.com/eliottcassidy2000/math/blob/8dfd39f2ba928391e5e9d1d3e5929b883618448d/research/moore57-support90-marked-five-packet-peeling.md). The same separation appears in the [Gilbreath half-time marks](https://github.com/eliottcassidy2000/math/blob/4de46c89241d33d92e3065c53ee084587447f88f/research/weil-gilbreath-half-time-carry-exact-kummer-read-budget.md): an exact minimum for recovering a specified linear layer is not a bound for the underlying nonlinear prime wall.
