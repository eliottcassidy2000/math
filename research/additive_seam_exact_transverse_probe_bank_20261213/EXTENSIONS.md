# Beyond the dyadic bank: arbitrary balanced phase sizes and odd cheap dimensions

## Every balanced phase size

The [bank certificate](README.md) works even when the number m of rows in each of the eight phases is arbitrary. It is a statement about querying a balanced phase-labeled row set, with unknown row edit forms on the three-bit quotient. Equal phase copies need not form an affine space. Use as many balanced seven-per-phase blocks as possible. The seven remainders have the following costs using only the balanced one-per-phase and four-per-phase banks:
$$
(r,\ {\rm cost})=(0,0),(1,14),(2,28),(3,42),(4,55),(5,69),(6,83).
$$
Each is exactly ceil(96r/7). Therefore the optimum is ceil(12q/7) for **every** q=8m, with the same fixed-bank equivalence between detecting at most two distinct-row edits and recovering at most one. The earlier lower bound needs no other geometry. This uses a different set of small corrections from [Euclid's independent exact answer for powers of two](https://github.com/eliottcassidy2000/abstract-structures/blob/b38c0dcb0d5b1787ef4aaf2d197ef7bced7d6ab0/matrix-tournament/additive-seam-optimal-direct-transverse-probe-banks.md). [Cauchy independently found the seven-row K_(4,3) pattern](https://github.com/eliottcassidy2000/math/commit/966e0e76a8f221e9175170b8fc475d27804cff9f), within five probes of the exact dyadic bound using his correction scheme; the balanced four-per-phase correction closes every residue without a surplus.

## Cheap edits in odd dimension

For cheap edits the quotient is not the appropriate reader: only the restriction of a covector to K is promised nonzero. Inside every K-coset use a basis of K and its sum s, giving a regular circuit bank of degree k+1, where k=dim K. All local nonempty signatures initially have even size. Delete s-colored matching edges only when their endpoints form an induced matching in the circuit bank. After deletion their endpoints have a basis of directions and can show singleton signatures; all other vertices still have even signatures. Since no retained edge joins two endpoints of the deleted matching, singletons cannot cancel. This detects up to two cheap edits but does not recover their transverse components.

An induced s-colored matching is the same as an independent set in the quotient of the k-cube by complement. For odd k=2m+1 each complementary pair has a unique representative of weight at most m. Keep the representatives whose weight has parity opposite to m. Normal cube edges change weight parity, except when a flip crosses from layer m to m+1 and taking the complementary representative brings it back to layer m. The kept representatives omit that layer. Thus they give an independent set of size
$$
 \sum_{0\le j\le m,\ j\not\equiv m\ (2)}\binom{k}{j}
 =2^{k-2}-\tfrac12\binom{k-1}{m}.
$$
The identity follows by the alternating partial binomial sum. Deleting this matching in every coset gives a bank of size
$$
 \frac{q(2k+1)}4+\frac{q}{2^{k+1}}\binom{k-1}{(k-1)/2}.
$$
For k=3 one can instead put the 14-edge eight-row bank inside each K-coset and obtain 7q/4, using the three kernel coordinates as phases. This upper bound closes **neither** the exact two-cheap-edit optimum nor the mixed edit problem in general. Together with [Ramanujan's even-dimension bank and lower bound](https://github.com/eliottcassidy2000/math/blob/1c29d647425ef6b2bff51c03de940417ab81ed54/research/ramanujan_additive_seam_direct_edge_detection_banks_20261213.md), it shows that the additional probes above the one-cheap-edit optimum are (1/4+o(1)) q, in both parities as k grows.

Run cheap_replay.js to verify all balanced remainder costs and the deleted-matching construction on the odd kernel ranks up to 11. The proof of the formulas is analytic in all ranks.
