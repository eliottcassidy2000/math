# Every folded XOR cycle is realizable, at a sharp vertex cost

[Euler's mod-32 correction](https://github.com/eliottcassidy2000/math/blob/e37277af5d4e3ec7e30aa213536e1b9423bf6eb2/research/euler-chan-pak-mirror-packing-mod-thirty-two.md) shows where an inconsistent cycle of orientation constraints can first matter. Those are not merely formal bad charts. For every g≥3 and **every** assignment of binary signs to the edges of a chordless g-cycle, one can realize the exact signed constraint cycle by g mirror orbits of directed triangles in an antipodal tournament. The minimum possible ambient vertex count, when each of those triangles is disjoint from its own mirror, is
```
2 ceil(3g/2).
```
Thus the triangle, square and pentagon constraints fit on exactly 10, 12 and 16 vertices respectively. Both consistent and inconsistent versions attain the same minimum.

## Construction

An antipodal pair supplies one *name*, with its two vertices labeled + and −. Give each of the g interfaces of a cyclic list of triangles its own name. Use a maximum matching of the constraint cycle to choose interfaces that get **two** names instead of one. A matched triangle now gets three names, and if g is odd give the one unmatched triangle its own private third name. This uses g+floor(g/2)+(g mod 2)=ceil(3g/2) names. Every triangle uses one vertex from each of its three different names; its mirror uses the opposite vertices.

For an interface, assign the signs of its names in the two neighboring triangles uniformly *the same* or uniformly *opposite*, depending on the prescribed XOR. If they are the same, the parallel choice intersects and the crossed choice is disjoint, forcing XOR 1. If opposite, the crossed choice intersects and the parallel choice is disjoint, forcing XOR 0. Nonneighbors share no name and have both choices. In particular the triple with all compatibility signs locally available can be globally frustrated when the cycle labels sum to one.

Now orient the triangles. Two different triangle orbits can ask for the same ambient edge, up to the mirror, only if they share **two** names. This occurs just at the doubled matching interfaces; each triangle is in at most one such pair. Orient one directed triangle freely there and orient the other cycle to agree with the shared edge, or with its reversed mirror when its endpoints are on the other sheet. At all other requested edges there is no conflict. Extend by the mirror and choose all remaining arc orbits arbitrarily. This is possible even for an edge joining antipodal vertices, since mirror **and** reversal fixes that oriented edge as a prescription. The construction is a genuine tournament, not a formal contact matrix.

## Sharpness

For g≥4, if one name occurred in three selected triangle orbits, those three would be pairwise adjacent in the constraint graph: sharing a name forces an intersection in at least one relative orientation. This would give a triangle in the chordless g-cycle, impossible. Since each selected triangle uses three names and each name occurs at most twice, at least ceil(3g/2) names are required.

For g=3, assume at most four names. The three selected triangles must use distinct name triples: if two triples used the same names and allowed one disjointness mode, their sign patterns would differ at all names or at none, and they would be the same orbit (on three fixed vertices a tournament has at most one directed cycle up to rotation). Three distinct triples of four names share one common name. Orient representatives so they all use its + vertex. Every shared name for a pair of triangles must then be used with identical sign, because that pair already intersects in the parallel mode and the crossed mode must remain disjoint. Thus the chosen representatives would be three directed triangles through one common vertex, each using one of the three pairs of its other three neighbors. Each such triangle requires one entering and one leaving arc at the common vertex. Three binary directions cannot be pairwise opposite. Four names are impossible, so five are necessary for either parity.

## Consequences of the marked chart

In the [folded packing formula](https://github.com/eliottcassidy2000/math/blob/d0ffbc791fac1bf2a9fcd7c999f9f0c59cce5611/research/chan-pak-folded-odd-cycle-xor-packing-and-mod-sixteen.md), selecting all g of these single orbits gives zero if the XOR around the cycle is odd and gives exactly two oriented packings, of weight 2^g each, otherwise. These actual charts witness the threshold 2^(g+2) for the contribution of that selection. They do not claim that other selections in the same tournament leave the difference visible in the full count.

The [large-prime centered Paley embedding](https://github.com/eliottcassidy2000/math/blob/07ae4d4831e6a9ff6aa2b47c9a16be830c788cb8/research/chan-pak-antipodal-paley-mod-eight-and-small-spectrum.md) places every such marked example in a Paley tournament for every sufficiently large prime 3 mod 4. This gives a precise triangle-to-pentagon transition in the named XOR model without asserting an unrestricted Chan–Pak realization.

Archive transfers: [the K4 flip receipt](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md) motivates treating each orientation as one bit; [the distinct-prime hexagon and repeated-prime square](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) distinguish local pair feasibility from a global loop check; the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps names that determine which overlaps actually exist.
