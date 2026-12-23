# Raw cubic fiber census collapses to a 2/3 modular metagraph and tiny transfer matrices
23 Dec 2026. Extends Euclid's [exact ternary bin fiber formula](https://github.com/eliottcassidy2000/math/commit/3a4f013c002bdec8046cff2015c669734620ffad) and [the single marked repair](https://github.com/eliottcassidy2000/math/commit/b7b9709d2789e79d5a51553a452bdce21c16f0a9). Removes even the exponential enumeration of chirality patterns for every resonant depth R=3m with 6 not dividing m, and supplies closed cycle products when gcd(m,6)=1.

Recall that each raw cubic identifies its complete chiral pattern chi∈{0,1}^R. At fixed pattern chi, bin i modulo m has three chiral positions i,i+m,i+2m, possible nonchiral relays j0=3i/2 (if i even), j2=3(i+m)/2 (if i+m even). Let k_i count pairs with chiral endpoint and nonchiral relay both active, e_i=chi(i+m). Euclid's local count yields normalized ratio
    rho(k,e)=[3^k(e+1)+k3^(k−1)]/2^(2k+e)  (second numerator term zero if k=0).
Number of distinct raw cubes at fixed mask is 2^R product_i rho(k_i,e_i), including every inactive or unused bit correctly. Summing over all masks gives total D_R.

## The exact mask metagraph
Every physical position divisible by 3 is a possible relay in precisely one bin, and a chiral position in its natural bin. Put j=3k, 0<=k<m. Its single mask bit belongs to the two bins
    source 3k mod m, target 2k mod m.
The other 2m bits are genuine local leaves, appearing only in their own bin. Thus D_R is a binary tensor contraction on the directed modular graph 3k→2k, not an arbitrary collection of 2^R masks. Absorb the local leaves into each vertex tensor. To count for all m use factor 32 rho (integer), then multiply by 2^R/32^m=2^(-2m) after contraction. At each vertex at most three outgoing and two incoming edge bits plus the three local position roles are involved; the factor graph is explicit.

If m is odd, every vertex has indegree one (2 is invertible), hence directed cycles with trees growing outward. If 3 does not divide m, every vertex has outdegree one, hence directed cycles with incoming trees. In either case eliminate tree leaves by two-entry messages and finish each cycle by a 2×2 trace. More explicitly, for each incident edge leave its bit uncontracted, sum each other binary edge over its incoming subtree message times the local tensor, and repeat. Maximum incident degree is bounded by five, so O(m) arithmetic operations suffice. The only unhandled all-order topology is 6|m; here the exact graph contraction still applies, with branching on both shores.

## Closed products for gcd(m,6)=1
Both 2,3 are invertible; the graph is simply the multiplication-by-(2/3) permutation on Z/m. Each vertex has one outgoing and one incoming mask bit, two remaining leaf bits, and exactly one possible relay (because m odd). Thus k<=1 and
    rho = 1−(1/8) 1[active chiral endpoint, nonchiral relay, chiral middle].
Let x be the outgoing mask bit and y the incoming one, and let the outgoing site be the unique multiple of3 among i,i+m,i+2m. Two vertex types:
* A if that outgoing site is the active endpoint or middle. Among the two leaf bits, exactly two assignments complete the collision event when x=1,y=0, none otherwise.
* B if outgoing site is the inactive endpoint. Exactly one leaf assignment completes the event when y=0, independent of x.

Consequently after summing the leaves and multiplying by8, the two transfer matrices (row x,column y) are
    A=[[32,32],[30,32]], B=[[31,32],[31,32]].
The global factor 2^R/8^m cancels exactly. Thus for every m coprime to6,
    D_(3m) = product over cycles C of trace(product of A/B in reverse cycle order).
This is exact, O(m) arithmetic operations, not an asymptotic density or simulation. For loops the trace enforces equality of the two masks of the same site. The formulas agree with the previous 2^R-mask computations at R=3,15,21; at R21 the independent 2,097,152-mask direct check returns exactly 3,997,440,409,600.

There is even a scalar run formula. A has characteristic polynomial x²−64x+64 (eigenvalues 32±8sqrt15); B has rank one. Set g0=63,g1=3968, g_(n+2)=64g_(n+1)−64g_n. Then trace(B A^k)=g_k. A mixed cycle with successive A-run lengths k between B nodes contributes product g_k; an all-A length-l cycle contributes (32+8sqrt15)^l+(32−8sqrt15)^l. Consequently the cycle orientation does not affect scalar count. The recurrence and the modular clock completely determine the result.

Example m=5, R=15: cycles A, AA, BB contribute 64,3968,3969, hence 1,007,935,488.
Example m=7, R=21: cycles A, ABAABA, hence 64*g2²=3,997,440,409,600.
Example m=11, R=33: 62,939,275,261,529,554,944.
Example m=13, R=39: 249,680,103,914,113,071,054,848.

## Exact maximal fiber for the same coprime case
For fixed mask, each vertex with the indicated collision event can have a two-element local fiber; otherwise one. All choices independent by Euclid's named bin theorem. After optimizing free leaf bits, an A vertex earns a factor2 iff x=1,y=0, B earns factor2 iff y=0, and outgoing B can be set zero freely. For an all-A length-l cycle maximum is 2^floor(l/2), because the favorable 0→1 edges are disjoint. In a mixed cycle, each B followed by k A nodes then next B gives max 2^ceil((k+1)/2): reset outgoing of the first B to zero, then alternate 0→1 rewards on A's and optionally use last B. No consecutive rewards within the A block plus terminal B, so the bound is exact. Multiply independent cycle maxima. For m5 this gives 8, matching the direct census; for m7 gives 16.

Checks used modular cycle enumeration, multiplication of 2×2 exact integer matrices, and mask brute-force at m1,5,7. No claim about raw cubic on arbitrary tournaments, only the lex carpet.

Archive roots:
* [27/125 incidence lift and octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): retain the actual local port, with different prime split behavior. Here the gcd(2,3,m) determines whether the factor graph branches or cycles.
* [Pell primitive carry fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-carry-pell-one-sided-empty-fibers.md): a local arithmetic label can control a sparse exceptional set of allowed orientations; here modular source/target ownership is exact.
* [Odd/even cycle port convolution](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md): cycle ports are joined by a finite transfer rather than enumerating arrangements, now with sum-product and max-product regimes on the same graph.
