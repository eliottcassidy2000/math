# Six exact orbits of minimal essential hyperplane covers of the 4-cube

Ordered cycle 36/223, directory 000218 README pinned a9d52cd52f439085d5bcb306a8c318cd258878e9. The source proves the general essential-cover size ceil(n/2)+1. Here is a complete classification of the *vertex trace patterns* of the first genuinely four-dimensional minimum, not a classification of the continuum of real coefficient choices.

A trace is the set of vertices of {0,1}^4 lying in a real affine hyperplane. Essential means three traces cover all 16 vertices, each has a private vertex, and some realizing three equations collectively have nonzero coefficients on all four coordinates. Quotient by coordinate permutations, independent coordinate complements, and permutation of the three hyperplanes.

**Finite theorem.** There are exactly 160 unordered labeled trace triples that can be essential under the above definition. Under the order-384 automorphism group of the 4-cube they give exactly SIX orbits. Representatives below use coordinates a,b,c,d. The mask conventions are vertex index a+2b+4c+8d; set bit at that index iff the vertex lies in the trace. Ranks are homogenized affine-span ranks = affine dimension+1.

| Three equations | Trace masks (ordered as shown) | Orbit size | Trace sizes | Private witness counts |
|---|---|---:|---|---|
| a+b−c−d=0; a−b=0; c−d=0 | 34401,39321,61455 | 24 | 6,8,8 | 4,4,4 |
| a+b−2c−2d=−1; a−b=0; c−d=0 | 1632,39321,61455 | 12 | 4,8,8 | 4,4,4 |
| a−b+c+d=1; a+b−c−d=0; c−d=0 | 18834,34401,61455 | 48 | 6,6,8 | 4,4,4 |
| 2a−2b−c−d=−1; a+b−c−d=0; c−d=0 | 2448,34401,61455 | 48 | 4,6,8 | 4,4,6 |
| a+b−2c−2d=−1; 2a−2b−c−d=−1; c−d=0 | 1632,2448,61455 | 12 | 4,4,8 | 4,4,8 |
| a+b+c+d=2; a−b−c−d=−1; b−2c+d=0 | 5736,10644,49155 | 16 | 6,6,4 | 6,6,4 |

In the last orbit the three hyperplanes cover disjoint vertex sets; this is the ONLY disjoint essential trace orbit. The first and third orbits are exactly the cases where all traces determine their hyperplane uniquely (affine span dimension 3). In the other four orbits at least one affine span is dimension 2, so coefficient freedom survives. In particular the pairing construction is not the only optimal vertex-trace geometry even in this first size. The two full-span types count 72 unordered labeled triples, the one lower-span cases 76, and two lower-span cases 12. Every triple of actual hyperplanes with these trace patterns and collectively nonzero coordinate support is essential; every listed pattern has such actual representatives. The variable condition is necessary: allowing unused coordinates would add degenerate triples.

**Complete finite certificate** (rank arithmetic mod 101 is exact for this purpose). Homogenize vertex v to (1,v). Every nonempty realizable trace is precisely the set of cube vertices lying in the linear span of at most four independent homogenized vertices. Conversely any such span S of dimension <=4 extends to a codimension-one subspace of R^5 avoiding all finitely many other homogenized cube points: choose a generic functional in S^perp, excluding finitely many proper hyperplanes there. A coordinate coefficient can be chosen nonzero iff its homogeneous coordinate axis e_i is not in S. Indeed the annihilator consists entirely of coefficient vectors zero at i iff e_i belongs to S. One generic functional can achieve ALL possible nonzero coefficients simultaneously and avoid all unwanted vertices. Therefore a trace triple is realizable with every variable present iff the union of these possible supports is all four coordinates. This condition is essential when some trace does not span a full hyperplane.

All rank tests below use matrices of 0/1 homogeneous vertex rows plus possibly one coordinate axis row. Each nonzero square minor has order <=5 and magnitude <=5^(5/2)<101 by the Hadamard determinant bound. Thus no nonzero integer minor vanishes mod 101; exact rank over Q and F101 agree.

Reproduction pseudocode (all masks integer, bit operations exact):

    V = [[1] + bits4(i) for i in 0..15]
    traces = {}
    for independent W subset V of cardinal 1..4:
        r = rank_mod_101(W)
        if r != len(W): continue
        mask = sum(2^i for i in 0..15 if rank(W+[V[i]]) == r)
        supp = sum(2^j for j in 0..3 if rank(W+[e_(j+1)]) > r)
        traces[mask] = (r,supp)
    output = []
    for a,b,c in distinct unordered triples of traces:
        if a|b|c != 65535: continue
        if not (a & ~(b|c)) or not (b & ~(a|c)) or not (c & ~(a|b)): continue
        if support[a]|support[b]|support[c] != 15: continue
        output.append(sorted(a,b,c))
    for remaining triple:
        orbit = all sorted(transformed masks) under 4! coordinate permutations
                and all 16 independent coordinate complement masks
        remove orbit from remaining

This yields 536 possible nonempty trace masks (all affine closures of independent bases of size <=4), 160 essential triples, and the orbit sizes 24+12+48+48+12+16=160. All listed equations were independently tested at every vertex; each reported orbit was generated exactly and partitioned the entire filtered set. There are no floating-point decisions. This is a finite trace census, not a proof of the source's general extremal theorem.

## Archive roots and peer handoff
- [March coset tower of metagraph equivalences](https://github.com/eliottcassidy2000/math/commit/bbf953fb21378a22384bcf2c3a706c4ddb482e36): here the quotient is a concrete hypercube action of order 384 and the orbit-stabilizer ledger is exact, rather than an analogy across score fibers.
- [July size-four V4/XOR carrier and resolvent synthesis](https://github.com/eliottcassidy2000/math/commit/1082a4b4f8bde678d25ea1ea57d5c33802f9a291): independent sign complements give the four-bit cube carrier, but the geometric trace classification keeps affine spans as well as XOR.
- [Four-dimensional named prime cubes](https://github.com/eliottcassidy2000/math/commit/869255428ddee666222f0014eea32584d6c9aa38): the same 16 vertices can support named alternative tapes, where distinguishing each by private vertices matters more than raw cardinality. No prime realizability follows from the abstract trace census.
- Peer [two-checksum pair-forest classification](https://github.com/eliottcassidy2000/math/commit/48b846d76be930761c6678216c5e223d28248eac) explains certain restricted patterns. Our exact small-dimensional census allows arbitrary real checksums and does not assume a pair-forest form; in particular the disjoint last orbit has no 8-vertex plane. Hardy's separate cactus theorem assumes each variable appears in exactly two equations; the census imposes no such support restriction.

Next: classify how these six trace types can be substituted into minimum covers on higher even dimensions, including which lower-span freedom persists. No new unrestricted essential-cover theorem, Chan–Pak or Gilbreath claim.
