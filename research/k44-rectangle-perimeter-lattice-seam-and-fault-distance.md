# The K₄,₄ perimeter register: a quarter phase, a seam read, and three fault distances

Unit [K₄,₄ on the Klein bottle](https://github.com/eliottcassidy2000/math/blob/0ac73d67731661407b03de0e31b880dd73061deb/research/parity-holder-klein-bottle-exact-nine-quarters.md) has a perimeter algebra different from the Petersen pentagons and Heawood hexagons. Its 36 rectangular perimeters have **one order-four phase and six order-two phases**. Comparing the torus and Klein face nets adds exactly one independent integral read. The full rectangle code has distances **9 modulo two, 6 modulo four, and 4 at every other modulus greater than two**.

## Full rectangles: integral blindness and optimal repairs

Let X=(x_ij) be the flag labels on K_(m,n), m,n≥3, with values in any abelian group A. Read each rectangle as the sum of its four entries, not the alternating sum. If all rectangles have the same value, fix a pair of rows: writing y_j for their sums in each column, all y_j+y_l are equal. A third column shows all y_j agree. Thus for each column j, the differences x_ij−x_i0 sum to zero in every pair of rows; a third row shows they are the same for every row and killed by two. Therefore X=t+r_i+c_j with r_0=c_0=0 and 2r_i=2c_j=0: for the row assertion apply the same comparison to the equality of 2(x_i0+x_k0) across row pairs. The common perimeter is 4t. Conversely all such assignments have constant perimeter.

For vanishing absolute reports the exact invisible group is A[4]⊕A[2]^(m+n−2); for relative reports t is arbitrary and the other parameters remain binary. Hence the absolute row lattice on K₄,₄ has full rank and index 4·2^6=256. The conclusion holds even at the bad prime two, without dividing by four. No rational blind direction remains for absolute reports.

Any spanning tree of physical edges (m+n−1 reads) repairs both versions over every A: one read sets 2t=0 on the invisible space, so the rest is an ordinary binary vertex cut, and the tree kills it. Necessity comes from the binary cut dimension. If only additional **closed circuits** may be read, one hexagon suffices and is necessary to saturate up to everything closed circuits can ever see. On the absolute blind group such a hexagon reads 6t=2t; on the relative blind group compare its reading to a rectangle, also obtaining 2t. All even circuits then vanish. Without a hexagon or another circuit of length two mod four, an order-four constant outside the binary cuts is still invisible. Open reads, rather than more closed circuits, are needed for the cuts.

## The two physical face banks differ by exactly one integral register

Identify the vertices by u=0,1,2,3 and v≡u mod 2 taken modulo four, with vertex code 2u+(v−(u mod 2))/2. Moving across the u seam negates v on the Klein bottle and preserves v on the torus. Order physical edges lexicographically from left shore (0,1,4,5) to right shore (2,3,6,7). A mask's bit i reads edge i, starting at zero. The square at lower-left (u,v) reads its four corners (u,v),(u+1,v+1),(u+2,v),(u+1,v−1), reducing across the seam.

    common faces: 771,12336,21760,43520,3084,49344
    Klein seam:   102,153
    torus seam:    85,170

Both dual graphs are K₄,₄, so an individual face bank is an unsigned incidence lattice of a connected bipartite graph. It is saturated of rank seven, as is seen by sign-switching one shore and taking a dual tree minor. The sums of the two differing seam reports agree: 102 OR 153 = 85 OR 170 = 255 and the masks are disjoint within each pair. As integer vectors this is the same sum. The union has rank eight: the first seven Klein rows followed by 85 have determinant −1 on physical columns 0,1,2,4,6,8,9,10. Thus the joined lattice is saturated too. No choice of modulus can turn the one extra seam direction into two.

An individual face bank requires nine additional physical marks for exact full edge recovery (take edges outside a dual spanning tree); the union requires eight (take the complement of the displayed unit minor). The same counts suffice if the objective is **all rectangle perimeters** and only additional rectangular reports are allowed. Lower bounds are given by rank. A matching integer certificate adds respectively the following masks to the first seven face rows, or to the listed eight union rows:

    Klein: 24582,2570,12291,49164,26112,20485,2313,1360,13056
    torus:   102,24672,51,2720,2570,2448,12291,1360,26112
    union:  40970,24582,2570,52224,26112,3264,24672,1360

In each case the full 16-row determinant is −256, checked by integer Bareiss elimination. Since all these rows are actual rectangular perimeters and their index matches the full rectangle lattice, this recovers the full rectangle reports over **every** coefficient group.

## Exact distance of full rectangle reports

Measure distance between distinguishable edge tapes as the number of differing reports (equivalently the least support of a nonzero syndrome). In characteristic two, writing U for the binary pair-sum code of four coordinates, the rectangle code is U⊗U. Every nonzero word of U has weight at least three (it is a nontrivial K₄ cut). A nonzero report array contains at least three nonzero rows, each of weight at least three, and a single nonzero matrix entry attains nine.

For any modulus, a nonzero unsigned pair-sum word on four coordinates has weight at least two: if five pair sums vanish then the last does as well, by the third-coordinate comparison. Thus the rectangle syndrome has distance at least four. If the modulus is neither two nor four and is greater than two, take the rank-one matrix whose two factors are (1,1,−1,−1). Its two pair-sum supports are disjoint-edge pairs with entries ±2. Their tensor has four entries ±4, nonzero exactly in the stated moduli. This attains four.

Modulo four, a syndrome with an odd entry has at least nine nonzero reports by reduction modulo two. If all entries are even, the reduction of the input is a binary vertex cut. Write X as a lift of row plus column bits, plus twice another binary matrix. Dividing the syndrome by two gives the binary code

    (U⊗U) + (U⊗1) + (1⊗U).

Let V=U+span{1}. Its minimum weight is two; every weight-two word is in 1+U, since U has minimum three. A weight-four word of V⊗V would have to be an outer product of two weight-two words (at least two nonzero rows and columns, each weight at least two). That would have a nonzero 1⊗1 coefficient in the direct-sum decomposition, excluded here. Weight five is also impossible: three or more nonzero rows need at least six entries, while exactly two nonzero rows have identical supports because each nonzero column has at least two entries. Thus at least six even reports are nonzero. For equality take factors (1,0,0,0) and (1,1,−1,−1) modulo four: the pair supports have weights three and two and the resulting six entries are ±2. The maximum numbers of adversarial wrong full perimeters uniquely correctable are therefore four bits at modulus two, two reports at modulus four, and one at each other modulus.

These are two actual maps of a square-grid quotient with a physical edge register, plus exact finite decoding properties. None asserts a packet law for deterministic Liouville.

## All rectangular sizes and the nested-tensor shortcut

For m,n≥3 put u_s=s−1 and v_s=min(u_s, binom(floor(s/2),2)+binom(ceil(s/2),2)). The rectangle code distances in every size are

    mod 2:  u_m u_n;
    mod 4:  min(u_m v_n, v_m u_n);
    every other modulus >2: v_m v_n.

Indeed the zero pair sums of a scalar word form a disjoint union of complete graphs on self-negative value classes and complete bipartite graphs between opposite distinct value classes. If there are two or more components at least s−1 pair sums are nonzero. A single self-negative class is the zero-syndrome case, and a single bipartite component leaves exactly the two parallel cliques as nonzero locations, minimized by a balanced split. This gives the lower bounds u_s (binary) and v_s (general) on nonzero pair-word weight. For moduli other than two and four, use factors that are either a single 1 or a balanced ±1 split as appropriate. All resulting nonzero products are among ±1, ±2, ±4, and none vanish in those moduli.

For mod four, let U_s be the binary cut code and V_s=U_s+span{1}. Its nontrivial coset consists of complementary cuts, so d(V_s)=v_s. Odd report arrays reduce to the binary product code and have weight at least u_m u_n. The syndrome divided by two for an even report array lies in

    (U_m⊗V_n) + (V_m⊗U_n).

This is the entire code of halved even syndromes, by the row/column lift argument. For any nested U_m⊂V_m and U_n⊂V_n, that sum has exact distance min(d(U_m)d(V_n),d(V_m)d(U_n)). To prove the lower bound, project columns to V_m/U_m. If the result vanishes then we have the first product code. Otherwise some linear functional on that quotient gives a nonzero word of U_n, so at least d(U_n) columns are nonzero and each has V_m weight at least d(V_m). Products of minimum words attain the two bounds. This also proves the exceptional mod-four line without a low-weight enumeration.

## Archive links

- [Heawood's Fano repair count](https://github.com/eliottcassidy2000/math/blob/dab347d8c99b02aaeb8ad229b0b0a1906f593672/research/heawood-distance-two-385-by-fano-incidence.md) distinguishes a named physical repair from a quotient shape. The two square face banks here have isomorphic duals yet together add a real new read on the same physical edges.
- [Square-sum endpoints eight and nine](https://github.com/eliottcassidy2000/math/blob/dab347d8c99b02aaeb8ad229b0b0a1906f593672/research/square_sum_8_9_rule90_endpoint_observability_and_chord_20261214.md) distinguish which marked phase a reflection preserves. Our seam changes two face masks while retaining their sum.
- [Dyadic half-trace gluing](https://github.com/eliottcassidy2000/math/blob/dab347d8c99b02aaeb8ad229b0b0a1906f593672/05-knowledge/results/prime_half_trace_dyadic_gluing_20261209.md) separates a missing integral direction from a prime estimate. Here the exceptional mod-four distance is a literal intermediate register, not arithmetic cancellation.
