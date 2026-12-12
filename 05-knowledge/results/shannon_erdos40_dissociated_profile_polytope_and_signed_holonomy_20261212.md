# Erdős #40: a convex profile formula for every dissociated shift bank

At ordered cap R=4 or 5, [the compatible-tile atlas](https://github.com/eliottcassidy2000/math/commit/b36b4c40cef502183c2f95116e10aedd0818275b) describes the limiting joint shift-overlap region as a finite union. [Hardy's seven-shift example](https://github.com/eliottcassidy2000/math/commit/8d90839fe508fb23525f45ed6ec71f7259b57e2f) shows that convexity may fail, while [the three-shift classification](https://github.com/eliottcassidy2000/math/commit/8a646a896cdd1c15ddb13ef6f3ca7b8a37eb1e53) is always convex. Here is a sufficient condition in every dimension, and an exact test for chirality compatibility of a proposed bank of tiles.

## The dissociated chamber

Call a finite positive shift bank S dissociated if its subset sums are all distinct. Then the exact region at cap 4 or 5 is

    x_s ≥ 0,     ∑_(s∈S) x_s + max_(s∈S) x_s ≤ 1.

Each point is a full prefix limit. In particular for m shifts the sharp common retention is 1/(m+1).

The atlas reduces the upper bound to finite Sidon tiles (unordered pair sums with repetitions are distinct). Connect two sites within a tile whenever their difference belongs to S. Each shift labels at most one edge, and any cycle would give a nontrivial signed relation with coefficients in {−1,0,1}. Thus each component is a tree and, with label set T, gives exactly u_T=1_T/(|T|+1). The one-point tile gives u_empty=0. All tile profiles are point-weighted averages.

For the lower bound pick one ordering of S once and for all. Simultaneously realize every u_T by the positive path of partial sums of the members of T in that order. Its positive differences are distinct, because they are sums of different subsets. By dissociation the only differences in S are the individual steps. All these path tiles, with the *same* chirality, can coexist. Indeed a cross sum of multiplicity at least three yields a triple in one of the two tiles that is a translated reflection of a triple in the other. For a triple in a path, its two successive gaps are sums of nonempty disjoint ordered subsets of S. Reflection swaps their order. Subset-sum uniqueness recovers the two gap subsets, and their shared global ordering rules out that swap. Thus the cross convolution peaks at most two; repeat realizations and mixtures are allowed by the atlas.

For clarity the vertex hull equals the displayed inequality: sort coordinates x_1≥…≥x_m≥0, put x_(m+1)=0, and use the coefficients (j+1)(x_j−x_(j+1)) on the u_T for the first j coordinates. Their sum is ∑x+x_1. Put the remaining mass on the origin.

The result is more general than using superincreasing shifts: e.g. the shift bank {3,4,5,13} is dissociated, though 5≤3+4 and 13>3+4+5 just separates the last pair of subset-sum blocks.

## General proposed-tile banks: the obstruction is signed-cycle parity

A Sidon tile contains at most one triple of any given unsigned three-distance signature: each of the three lengths labels a unique edge of the tile. Such a triple cannot be centrally symmetric, as that would repeat its short gap. Give each signature a canonical oriented representative, and give each occurrence a chirality bit relative to it.

For each signature common to two tile types draw a signed edge between the two types, labeled by the XOR of their occurrence chirality bits. The cross convolution has height ≥3 iff some translated reflected triple matches. Thus if ε_i denotes whether to reflect tile i, the exact compatibility constraint is ε_i XOR ε_j equal to the label on *every* shared-signature edge. There are no further cap-4/5 constraints: repeated copies of the same oriented Sidon tile have cross height ≤2. A compatible orientation exists exactly when the XOR vanishes on every signed cycle (allowing pairs of parallel edges), and can be found by integrating edge labels along a spanning forest.

In fact every finite simple graph with prescribed binary edge labels can occur as this exact test graph, with no spurious edges. Assign edge e a triangle T_e={0,10^e,3·10^e} with a private difference bank. In each vertex tile place a copy of T_e or −T_e for each incident edge, choosing the endpoint chiralities to give the required XOR. Assign every incidence its own carrier position M·5^j, with M larger than four times the largest triangle diameter, and give isolates private one-point tiles. The differences between distinct carriers have private coarse values. Within one carrier-pair bin a difference cannot repeat, since a repetition would use a common internal difference from two different edge triangles. Thus every tile is Sidon. Any triangle spanning multiple carriers has a long distance private to that one vertex tile, and cannot be shared across tiles. So exactly the desired signatures survive. An odd-labeled cycle of any length gives a proposed bank whose proper subbanks are compatible but whose full bank is not. This is about specified tiles; it does not assert that the corresponding shift profiles necessarily force those particular tiles.

## Three archive transfers

* [Global flip versus single arc reversal in tournament tilings](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e) separates a reflection of the entire tile from individual changes.
* [Halving on an elliptic curve and its quadratic twist](https://github.com/eliottcassidy2000/math/commit/f806282b4e8d1162b147a0bfdb7b53fd06a53580) suggested pairing the two opposite readouts of the same triangle signature.
* [Adaptive physical probes for semiprime spectral fibers](https://github.com/eliottcassidy2000/math/commit/5dc1b875170da3ef68ec694e95095fed9d543d53) suggested separating the coarse profile from the extra information needed for simultaneous compatibility.
