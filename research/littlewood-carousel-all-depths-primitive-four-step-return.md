# Odd tournament carousels: an exact four-step witness that all Hamiltonian tests can miss

The [five-vertex carousel calculation](https://github.com/eliottcassidy2000/math/blob/ccd683f7f598416892ba2504936236a377f24e00/research/carousel-pentagon-square-nemenyi-pressure-glyph-tensors.md) found one free return after filling the directed triangles. This extends it to **every odd carousel**, with an exact exponent for every closed walk, without requiring the edge transports to commute.

## Normal form

Let n=2k+1, k≥2. In its usual labels the carousel has arcs advancing 1,…,k modulo n. Relabel by multiplication by −2 modulo n. The arcs now have odd advances d=1,3,…,n−2, and a directed triangle has advances a,b,c with a+b+c=n (the only odd multiple of n in range). Put invertible transports on the arcs, inverses on backwards traversals, and require each directed triangular return to be identity.

Lift the vertices to integers. Let P_i be transport from 0 to i along unit steps on this line (backwards if necessary); B=P_n is the based unit-step return. Write L_d(i)=P_(i+d)^(-1) g_d(i) P_i, where g_d(i) is the original transport on the arc from i to i+d, with products acting right to left. Then L_1=1, and P_(i+n)=P_i B. For any positive odd d≤n−2 set a=n−d−1. The two triangles with advances (a,d,1) and (a,1,d) both go from i to i+n, with physical return identity. In lifted frames this says

```
L_d(i+a) L_a(i) = B^(-1) = L_d(i+a+1) L_a(i).
```

Cancellation makes L_d independent of i. Write G_j=L_(2j+1). Then G_0=1 and G_c G_b G_a=B^(-1) for nonnegative a+b+c=k−1 (here a,b,c index odd lengths rather than denoting those lengths). Comparing with (a+b,0,c) gives G_b G_a=G_(a+b). Thus **G_j=X^j and B=X^(-(k−1))**, for X=G_1. Conversely any X works: in the representative labels 0,…,n−1 assign an arc of length d the power j minus (k−1) times its wrap indicator:
```
g_d(i)=X^((d−1)/2 − (k−1)*floor((i+d)/n)).
```
Every cyclic triangle returns identity. Tree-normalize the n−1 unit edges not crossing the seam; the displayed assignment then uniquely represents the based gauge class. Equivalently the fundamental group of the graph with just its cyclic triangular faces attached is infinite cyclic: the argument eliminates the generators in the universal group presentation, and the explicit assignment works for X a generator of the infinite cyclic group.

## Reading the remaining register

For a closed walk let L be the number of forward arcs minus backward arcs, and w the signed sum of relabeled advances divided by n. Its return, referred to the unit-step frame at its basepoint, is
```
X^((3w−L)/2).
```
Indeed the sum of the signed j labels is (nw−L)/2, and the net number of wraps is w. The exponent is integral since each advance is odd. The old step-one perimeter gives exponent 2(k−1), and the old step-k perimeter gives −(k−1). At five vertices these are, up to a choice of generator sign, the doubled boundary and the primitive second pentagon.

For all n≥5, the advances (n−2,n−2,1,3) make a **simple directed four-cycle**: its noninitial residues before closing are n−2,n−4,n−3. It has w=2 and exponent +1. Since every directed triangle is already a test, four is the shortest directed length that adds information.

More strongly, the return exponent of a directed cycle of length L is congruent to L modulo 3. If 3 divides n, take X as a nonidentity three-cycle on the named register. **Every directed Hamiltonian loop** then has identity return and full copy tensor, as do all directed triangles, yet that directed four-cycle has nonidentity return and loses all three cycled labels. Conversely when 3 does not divide n, any Hamiltonian loop detects this particular order-three twist. The first all-Hamiltonian blind carousel is n=9 for this order-three obstruction. The exact four-cycle witness applies in every coefficient group, not just permutations. For the two step perimeters alone, first blindness to an order-five clock occurs at n=13; their exponents are 10 and −5 and the four-cycle still reads 1. On the [older five-primary clock](https://github.com/eliottcassidy2000/math/blob/ee6d2cc979d4016d3411d22dfeccd0cf547a57c1/05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/CLOSURE_AND_ASSOCIATORS.md), this applies to the order-five hidden generator, not to the full companion of order 5^(depth+1).

## What transfers from the archive

* The [registered tiling product and Frobenius braid archive](https://github.com/eliottcassidy2000/math/blob/9e80479a63eb1125f6281ed376091a21845a35f1/research/braid-transport-arithmetic-tensor-geometry-archive-concordance.md) identifies the common operation: compose over each named middle port. The two bracketings around [Mac Lane's pentagon](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf) give the same marked witness record for four transports. Neither forces its total return to be identity. The selected four-step word is particularly useful: bracket it any way, and its common output remains the primitive X.
* The [copy-tensor calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/f222fa7f2f5dea1f2421b9ea495b7de2e7944a41/research/braided-glyph-shared-index-tensor-holonomy-and-precision.md) computes fixed labels of the composed operator, not the intermediate factorization. At n=9 every Hamiltonian observation is blind to the order-three register even if the observer is given the **whole** endpoint operator. Using a different loop is necessary; improving the precision of the same loop does not help.
* The [Neményi fixed-net pressure-period computation](https://github.com/eliottcassidy2000/math/blob/73dc03e1e37e455b03e444d051ff936d611c9e07/research/nemenyi-three-hole-pressure-period-rank.md) supplies a separate source of X, an actual pressure translation arising from analytic continuation. Translation by t is replaced by translation by e t for exponent e, so the order-three blind spot does **not** transfer to nonzero real pressure periods. For the [chart-scaled pressure/deviator transport](https://github.com/eliottcassidy2000/math/blob/73dc03e1e37e455b03e444d051ff936d611c9e07/research/nemenyi-mac-lane-global-pressure-monodromy.md), the reflection case does transfer whenever the sampled power is even. One carousel with cyclic faces filled only represents one independent based period; it does not realize a three-hole net.
* The conductor example distinguishes the arithmetic return from the independently chosen coherent associator. Reading X is not a measurement of its associator cohomology class.

An independent modular incidence elimination gave one remaining coordinate for all odd n=5,…,31 over the fields of orders 2,3,5,7. The noncommutative elimination above is the all-size proof.
