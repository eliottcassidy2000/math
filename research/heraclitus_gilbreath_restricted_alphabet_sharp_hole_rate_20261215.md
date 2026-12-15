# The exact chosen-driver hole rate for an arbitrary bounded alphabet

[Riemann's adjacent-pair repair](https://github.com/eliottcassidy2000/math/blob/ea4d47d31caa29e22ffffcd031d778314c226c86/research/gilbreath-bounded-reflection-address-walk-and-optimal-repair.md) gives a sharp weighted optimization at gcd one for the full alphabet, attained even by the two highest consecutive centers. Combine the original-address walk with [spatial reset](https://github.com/eliottcassidy2000/math/blob/39b054cae37061931977a4934576cedab30e449a/research/heraclitus_gilbreath_nonperiodic_fold_driver_spatial_period_20261215.md), and the sharp rate can be read for **every** restricted positive alphabet. The one-edge test generalizes to aligned strips of width g.

Let S be the permissible positive half-gap centers, with maximum A and gcd g. Warm the initial ceiling to at least A. Give the initial register addresses 0,…,A arbitrary nonnegative costs c_j. For each aligned strip I=[b,b+g], b a multiple of g and 0≤b<A, put
```
C(I) = (c_b + 2·Σ_(b<j<b+g)c_j + c_(b+g))/(2g).
```
For all infinite chosen-driver continuations, the liminf cost per emitted slot is at least min_I C(I), and the limsup at most max_I C(I). Both bounds are attained, by a finite prefix after which **every** choice of further allowed centers has the corresponding exact limiting rate. In particular for binary hole costs permanent hole-free emission is possible iff one whole aligned g-strip consists of accepted addresses. A pair of adjacent accepted bits lying across the wrong strip may not suffice.

## Lower and upper envelope for every driver

Each F_a(j)=|j−a| takes any g-strip isometrically to a g-strip: a is a strip boundary and cannot lie strictly inside one. Therefore every time-emission chunk of g steps traverses precisely one such strip, in either direction, reading the g vertices after its starting endpoint. To see the chunks line up, split every emitted segment T(1),…,T(a) into chunks of length g; their start and end addresses are T(0),…,T(a). At the next driver, its putative starting address is T(F_a(0))=T(a), exactly the preceding endpoint. For an oriented strip traversal from x to y, the cost is g C(I)+(c_y−c_x)/2. The endpoint corrections telescope over complete traversals, regardless of which strips were visited. An unfinished final traversal costs only O(g max c_j) and does not affect the asymptotic bounds. This proves more than a long-run estimate: the deviation from the length-weighted average of the visited strips is a single endpoint term at every chunk boundary.

## Any aligned strip can be chosen with the original letters

The [selectable Euclidean word](https://github.com/eliottcassidy2000/math/blob/51e26d2cdaddf78825035afa23d8b5e73a7845e4/research/gilbreath-two-driver-exact-euclidean-word-20261214.md) maps all of [0,A] onto [0,g] in point order. On the finite strip graph *every edge is reversible by an allowed word*. For a strip below a, applying F_a again undoes its reflection. For a strip above a, F_a subtracts a. On the image strip the inverse is F_A, then F_a, then F_A: an input y lies in [0,A−a], so these three operations give A−y, A−y−a, y+a. Therefore reverse the strip path of the selecting word to take [0,g] to any particular desired I. Compose the selector and this allowed path, then reverse the complete point word to obtain the chronological register driver. Its address-map image is I. Every later map precomposes this address map; emitted addresses cannot leave I, and the previous chunk argument forces every full chunk to traverse I. Hence the exact limiting cost is C(I) under any continuation.

For example, S={2,4} gives strips [0,2] and [2,4]. For costs (0,0,1,0,0) the two aligned strips both average 1/4. Despite a zero-cost adjacent pair, this alphabet cannot achieve a permanently hole-free ledger. With a single accepted pair and g=1 the optimization recovers Riemann's formula regardless of the particular bounded gcd-one alphabet. This is not a claim that the required finite driver prefix occurs in a prime triangle.

## Check

Exhausted all 1,023 positive alphabets with maximum at most ten. Verified reachability of every strip from strip zero, 46,652 exact inverse-edge checks, and the endpoint-cost identity in both directions on every strip for an integer test cost. The graph-free proof relies only on the marked folded-register carrier. One can allow signed costs too because the endpoint and partial-chunk terms remain bounded.
