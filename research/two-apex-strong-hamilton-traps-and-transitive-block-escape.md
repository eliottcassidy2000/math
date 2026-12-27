# Two strong nine-site Hamilton traps and a universal escape from transitive-block padding

The [order-seven traps](https://github.com/eliottcassidy2000/each-problem/commit/98404539b99e080ed22181e7f1cf29b8a730a7ef) at masks 17976 and 22066 survive one [strong two-apex frame](https://github.com/eliottcassidy2000/math/blob/a91c26f4dd480ec308c29c3e9290513410cf89a7/research/strong-induced-boolean-cubes-two-apex.md) B→x→y→B, but not two iterations. Moreover no version B→x→L→B with L transitive of size at least three is a local Hamilton maximum, even if only strong neighbors are allowed.

## Exact finite checks

On B's seven vertices order the 21 pairs lexicographically. A one reverses the forward arc. Put x=7, y=8. Count paths by seeding a singleton at every terminal and appending each unused outneighbor, then repeat after every one-arc reversal. For the frame of 17976, H=2163, the highest neighbor has H=2113 (flip 0–7), and the best internal flip loses 186. For 22066 the corresponding values are 2151, 2105 (flip 0–8), and loss 186. All 36 flips are counted for each, including flips that break strongness; thus even the larger list proves a strict peak. The same frame of mask 85298 gives a higher strong board with H=2205. The barriers are **at least** 50 and 46; no global saddle replay is claimed. On the other seven-site traps, 5680 and 8992, the same frame has an ascending flip 0–7 with gains 30 and 60 respectively.

A second frame on each strict nine-site peak gives H=33999 and 33939. Reversing the old 0–7 or 0–8 edge respectively then gains 1290 or 1314, despite the first frame's local loss on that very edge; the outer frame keeps the new graph strong. For padding with a single x and a transitive two-site L with labels 8,9, the one-arc flip 0–8 increases the two original wrapped peaks by 2610 and 2618, respectively. This flip does not remove either cross direction between the three parts or their ability to traverse the cyclic shore itinerary, and direct checks are not needed for the size ≥3 case below.

## Exact run split and the size-three escape

Let F2(A)=sum over S⊆A of H(A[S])H(A−S), including both endpoints with H(empty)=1. For nonempty shores B,L and singleton x, put E=C3[B,x,L]. The path formula is

    H(E) = (F2(B)−H(B))(F2(L)−H(L)) + 2 H(B)H(L).

Proof: after contracting maximal shore runs, the word must move along the three-cycle. With one B-run and one L-run there are three cyclic placements of x. With two B-runs, one L-run the only word is B x L B; with one B-run, two L-runs it is L B x L. With two of both it is L B x L B. No shore has three runs because x is used once. Proper two-run contributions are F2−2H. The four types therefore expand to the displayed product. This recovers the two-singleton formula at |L|=1.

Now reverse the endpoint edge of any three consecutive vertices of the transitive L. The new L is an ordinal join of singletons and one directed triangle. Thus H(L) goes from 1 to 3, F2(L) from 2^r to 12·2^(r−3). The gain is exactly

    4H(B) + (F2(B)−H(B))(2^(r−1)−2) > 0.

The flip stays strictly inside L, so the resulting tournament is still strong. This is an obstruction to transitive-block scaling, not to arbitrarily large traps using other wrappers.

Archive lenses: the [triangle-level atlas header](https://github.com/eliottcassidy2000/math/blob/78af4faa3717a60caff3a0749865c1f81eea6f6b/00-navigation/METAGRAPH-ATLAS.md#L1-L4) distinguishes level width from gradient width; the [S173 sparse orientation](https://github.com/eliottcassidy2000/math/blob/78af4faa3717a60caff3a0749865c1f81eea6f6b/04-computation/metatournament_s173.py#L1-L17) explains why directional adjacency alone does not recover route structure; the [poset-tiling marked quotient example](https://github.com/eliottcassidy2000/math/blob/78af4faa3717a60caff3a0749865c1f81eea6f6b/05-knowledge/results/poset_tiling_bigospeedrun_20261130/ROUND-3.md#L10-L27) separates moves that stay in a class from genuine exits. Here inducedness preserves internal edges without saying that frame-edge or further-frame flips preserve height.
