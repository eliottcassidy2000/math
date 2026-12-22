# The twelve arithmetic-star Lagrangians form a marked rook metagraph with an exact slow mixing mode

Extend the [actual 12/2/0 arithmetic invariant-Lagrangian census](https://github.com/eliottcassidy2000/math/blob/a13f7e4e615f281129844ef27f62d72522c502ba/research/gauss-erdos-star-arithmetic-mod4-invariant-lagrangian-exact-twist-count.md) and its [nine/three integral socle split](https://github.com/eliottcassidy2000/math/blob/aeb09bb94e817957b091c74bb851a97df06ed228/research/gauss-star-arithmetic-twelve-first-lagrangians-integral-socle-two-stage-count.md). We work only in the specified untwisted full-six-class arithmetic star. There is a literal finite metagraph and a sharp continuation-weight bottleneck. Not the ordinary tournament isomorphism graph, a Chan–Pak proof, or a claim of rational full-chain completion.

## 1. Distance and twist windows

The exact 12 choices are H_(i,z) with i one of the 3 matchings of the four identical simple planes and z either 0 or one of 3 nonzero even lines in the triangular group. Relabel the nonzero lines by their matching in the integral socle table. Thus z=0,1,2,3 and i=1,2,3, and the high continuation class is exactly z=i.

Use intrinsic symplectic Grassmann distance d(H,H')=17-dim(H intersect H'). Two distinct multiplicity planes for the simple fourfold isotype share the all-ones line. Tensoring with their common two-dimensional simple module gives intersection dimension 2 instead of 4; hence changing i costs distance 2. In the triangular factor, z=0 corresponds to all six vertical coordinates. A nonzero line permits one horizontal coordinate and leaves vertical annihilator dimension 5, so a zero-to-nonzero move costs 1. Two distinct nonzero lines have no common horizontal part and vertical intersection dimension 4 because the two independent incidence conditions survive; thus their distance is 2. The other blocks are fixed.

Therefore
    d(H_(i,z),H_(j,w))=2*[i!=j] + d_star(z,w),
where d_star is the graph distance on K_(1,3). The ordered distance enumerator is
    (3+6x²)(4+6x+6x²)=12+18x+42x²+36x³+36x⁴.
At distance-one adjacency there are three disconnected K_(1,3) components. Including all pairs through distance two gives precisely K3 Cartesian K4, the rook graph, regular of degree 5 with 30 edges. Its eigenvalues are 5,2,1,-2 of multiplicities 1,2,3,6. Distinct high-continuation nodes (i,i) have distance FOUR, hence are an independent set even in the rook graph.

The exactly-two-equal correlated twist in the cited independent-class model retains one matching and z=0 plus its marked high leaf: literally one star edge. The all-equal case retains the entire graph, all-distinct none. This says which moves are actually connected once the arithmetic marks are imposed.

## 2. Continuation-weighted local dynamics

Uniform first quotients give the high set probability 1/4. Sampling admissible rational first-two chains instead, low vertex weight is Lag(13), high vertex weight is Lag(14), their ratio W=2^14+1=16385. More generally W can be any positive ratio >=1 (e.g. different supervised continuation weights).

On the distance-two rook graph, use the following explicitly defined reversible local walk, not a claim about a canonical geometric evolution: propose one of the 5 adjacent marked Lagrangians uniformly; accept with probability min(1,weight(new)/weight(old)). The stationary high-set weight is W/(W+3), here 0.9998169392..., although the three high sites cannot directly reach each other. Escape from any high site occurs at rate 1/W. This gives a genuine bottleneck when continuation-weighted sampling is attempted using only nearby marked choices.

The exact slow eigenvalue is especially simple. The simultaneous symmetry S3 on matching and nonzero line decomposes the 12-dimensional function space into three trivial coordinates, one alternating coordinate and four copies of the standard two-dimensional representation. For a zero-sum three-vector u let a function be H u_i at high sites, C u_i at zero-column sites, and P u_i+Q u_j on the offdiagonal sites (i,j), j!=i. The transition updates the four coefficients via
    H'=(1-1/W)H+(C+P+Q)/(5W)
    C'=(H-C+2P-Q)/5
    P'=(H+C-Q)/5
    Q'=(H-P)/5.
Writing x=5 times the eigenvalue, the characteristic polynomial of this block is
    f_W(x)=x⁴-4x³-8x²+13x+10+(5x³+2x²-17x-2)/W.
It occurs twice in the full spectrum. At W=infinity the root x=5 is simple, with derivative 133; its perturbation numerator is 588. Thus
    spectral gap = 84/(95 W)+O(W^-2).
For W=16385 the actual standard eigenvalue is between 0.99994603 and 0.99994604 by exact rational sign evaluations. It is the largest nonconstant eigenvalue: the reversibly symmetrized matrix's low-site principal block has spectral radius at most 4/5, so interlacing permits at most three eigenvalues above 4/5. The constant eigenvalue one and the two copies of this near-one root already occupy them.

There is also a direct hitting explanation for the coefficient. Absorbing at the three high vertices, the probabilities of hitting high vertex 1 from C1,C2= C3,O_1j,O_j1 and O_ij with neither label 1 are respectively 9,5,8,7,4 divided by 19. They solve the five linear neighbor equations. A high-site exit therefore returns to its own site with probability 39/95 and hits each other high site with probability 28/95. The effective three-state jump has nontrivial rate 84/95 divided by W. This matches the characteristic polynomial, but does not use an independence or fast-mixing assumption for the exact finite result.

## 3. The precise connection and nonidentity with A000568(5)

The ordinary size-five tournament isomorphism classes also number twelve, and their simple one-arc reversal graph has exactly 30 nonloop edges (census over 1024 orientations and all 120 relabelings). Its degrees sorted are 2,3,3,3,4,6,6,6,6,7,7,7, whereas the rook graph has all degrees 5. Hence equal population and edge count are a numerical echo, not an isomorphism. The genuine shared mechanism is the marked quotient/fiber weighting and the distance distinction; here the two independent marked factors give an exact Cartesian graph, while forgetting tournament labels destroys regularity. The eight size-five self-converse classes likewise cannot be identified with the three high-continuation leaf marks.

Three historical lenses:
- [October A000568 intransitivity and modular-tree fibers](https://github.com/eliottcassidy2000/math/blob/cfcc2cc550c421d6f594604a7038bac238ac4e8a/05-knowledge/results/a000568_intransitivity_families_20261026/INTRANSITIVITY.md) retains the corrected marked-fiber theorem rather than confusing unweighted graph classes with their labeled fibers.
- [Chan–Pak short-cycle Ferrers/Vitali capacity](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) separates a local interface from the actual fixed ledger; our high-continuation nodes are genuinely disconnected in the one-move graph despite their equal total weights.
- [November Chan–Pak SCC rewrite and pointed metagraph](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/METAGRAPH.md) preserves which local change is marked, not merely the count. Here allowing distance two instead of one is exactly the operation needed for connectivity, and then the continuation weights create bottlenecks.

This local mixing theorem describes one specified Markov chain on the exact invariant first Lagrangians. It does not assume that a geometric arithmetic process samples this chain, and does not settle third-stage descent.
