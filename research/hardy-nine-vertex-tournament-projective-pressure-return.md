# Nine vertices are sharp for a nonfree three-block tournament return

[The full-filling law](https://github.com/eliottcassidy2000/abstract-structures/blob/9cb1bee12f09a1327485c6ad02d5c68648310cd8/research/cyclic-tournament-substitution-nonabelian-free-product.md) and [Riemann's 16-vertex Latin trade](https://github.com/eliottcassidy2000/math/blob/2a34e902075856c0cdbd9a787f7047d39d99e72e/research/latin-tournament-16-vertex-gram-blind-dihedral-quaternion-trade.md) motivate two different minimum problems. This settles the smaller one: the first nonfree loop group obtained by marking a subset of the cyclic faces in a cyclic three-block blow-up with transitive blocks. It does not carry the full D8 and Q8 Latin laws on two different fillings.

## The nine-vertex board

Use blocks 012, 345, 678, oriented cyclically between blocks, with transitive internal orientations. Keep the full tournament skeleton. Fill the following 16 cyclic faces:

    047 048 057 058 137 138 146 148 156 157 237 238 246 247 256 258

Their incident subcomplex uses 9 vertices and 24 edges: all cross edges except 03, 06, and 36. Each used edge belongs to two triangles. Vertex links are the following single cycles, labelled by the omitted vertex:

    0: 4758
    1: 375648
    2: 374658
    3: 1728
    4: 072618
    5: 071628
    6: 1425
    7: 042315
    8: 041325

Thus this is a connected closed surface of Euler characteristic 9−24+16=1, hence a projective plane. Its group is C2. The unused edges add free generators.

We can put back four more faces: **036, 037, 046, 236**. The last three solve for the three new cross-edge variables individually. The first is redundant: the projective-plane character has value 1 on the edges **38, 18, 14, 16, 56, 28, 25** and 0 on the other used edges (additive notation over F2). This assigns 0 to all 16 face boundaries, and 1 to each of 147, 158, 248, 257, proving that it is the nonzero character. Extend it by 0 on 03, 06, 36. The three eliminations then give boundary value 0 on 036. Since C2 is detected faithfully by this character, 036 imposes no new relation. The nine same-block edges are still completely free. The resulting full-skeleton group is **C2 * F9**.

Consequently this one carrier counts 6·8^9 based assignments into D8 and 2·8^9 into Q8: one factor counts the solutions of x²=1 (including the identity), the other counts the free choices. Filling all 27 cyclic faces instead gives F9 and 8^9 assignments to either target.

### Exact refill budget for this board

None of 147, 158, 248, 257 can be filled while retaining the order-two generator, since each already represents it in the projective plane. Of the seven remaining unfilled faces, six form three pairs (037,038), (046,056), (136,236); the character values differ within each pair for every choice of the three extra edge labels. So at most three of those six plus 036 can be added. Equivalently, after the first face of a pair solves for its missing edge, filling the other kills the projective loop. The 20/27 result is sharp for **extensions of these 16 faces**, not a claim about all markings of the nine-vertex tournament.

## Why fewer than nine vertices cannot work in this model

With fewer than nine vertices, some block A has at most two vertices. A cross edge bc opposite A lies in at most two chosen triangles. Collapse every triangle whose opposite edge occurs only once, removing that free edge with it. If A is a singleton, only a graph remains. If A has two vertices, the faces left are exactly the suspension of the B–C graph of doubly covered edges, with any remaining edges simply added. Suspending each connected component gives a simply connected piece by van Kampen. The pieces meet only at the two suspension vertices, giving a free group (rank one less than the number of nonempty components if that number is positive). Additional graph edges only add free generators. Empty face sets also give free groups. This proves the lower bound independently of any face census.

## What transfers to the older sessions

[Mac Lane and Neményi source crosswalk](https://github.com/eliottcassidy2000/math/blob/d825709044dbcd088e8e30dcd810bb5ecf7b77fd/research/hardy-nemenyi-marked-pentagon-tournament-compression-forest.md): reassociation keeps a named return word; changing the selected face set changes which words equal the identity. The new order-two loop is visible to integral Smith data, but any additive real pressure period kills it, whereas finite ordered ports can read it. This is a concrete test for that comparison, not a construction of a Neményi field. [Binary collars and matrix seams](https://github.com/eliottcassidy2000/math/blob/1a09b67801167c5f4b07dcc4a249517a753f8c8b/research/hardy-petersen-stretch-theta-collars-and-matrix-seams.md): there the boundary parity agrees while the marked seam contribution can differ; here the torsion loop is exactly what would disappear upon passing to real periods.
