# A000568: exact tree-sector center recursions at both ends of the Walsh spectrum

Independent follow-on to Littlewood's graded sign-compatible graph partitions and Fermat/Cauchy's sharp high-end stabilization. The connected support trees at the two spectral ends have entirely different recursive languages. We can count them without enumerating graph isomorphism classes.

## Low end: the center-edge obstruction is the only one for trees

For a tree T let epsilon(sigma) be the sign from permuting its oriented edges (number whose orientations reverse), independent of the chosen orientation. A unique center vertex is fixed by all automorphisms; orient all edges away from it, proving epsilon=+1 for every automorphism. For a two-vertex center, orient the central edge and all other edges away from the center endpoints. Then epsilon=-1 iff the automorphism swaps the central endpoints. Such a swap exists exactly when the two rooted halves are isomorphic. Gluing two copies of any rooted tree of h vertices along their roots gives a 2h-vertex tree whose central edge is precisely that joining edge (the diameter across the edge is 2*height+1).

Thus if T_n is the ordinary number of unrooted trees of order n, R_n the ordinary rooted tree count, the connected low-end admissible tree count is exactly

L_n=T_n−1_{2|n} R_(n/2).

In particular all odd-order trees survive. Even order fails precisely the identical-half edge gluing. Standard multiset recursion R(x)=x product_(m>=1)(1−x^m)^(-R_m) and tree dissymmetry T(x)=R(x)−(R(x)^2−R(x²))/2 give the full sequence without testing automorphisms. Removing isolates, the stable forest-only low-end generating function is product_(n>=3)(1−z^(n−1))^(-L_n). Its first 12 coefficients (k=0..11) are 1,0,1,1,4,5,16,27,73,148,373,837; compare Littlewood's full low coefficients 1,0,1,1,5,6,27,52,200. The difference includes cyclic supports, not a failure of stabilization.

## High end: alternating rooted branch parity and the height-matched center

Call a tree sign-compatible if epsilon(sigma)=sgn(sigma on vertices) for every automorphism. Call a rooted tree good if every root-preserving automorphism has even vertex sign. A rooted tree is good iff all its rooted child trees are good AND no odd-cardinality rooted child type occurs twice. Proof: internal rooted automorphisms extend by identity; swapping two equal child branches of size m gives vertex sign (-1)^m; these generators generate the wreath-product automorphism group. Even types have unrestricted multiplicity, odd types at most one.

Let G_h(x)=sum g_(h,m)x^m count good rooted trees of height at most h, with G_(-1)=0. Define
M_h(x)= product_(m even)(1−x^m)^(-g_(h,m)) product_(m odd)(1+x^m)^(g_(h,m)).
Then G_(h+1)=x M_h, M_(-1)=1. This is an exact rooted boson/fermion analogue of the unrooted support-component split. Write D_h=G_h−G_(h−1) for exact height.

The **unique-center vertex** contribution is
V(x)=x+x sum_(h>=0) [M_h−M_(h-1)(1+D_h)].
Indeed center at the root requires at least two tallest branches of the same height h; remove the multiset with zero tallest and that with exactly one. Single vertex handled separately.

The **central-edge** contribution is
E(x)=sum_(h>=0) [(D_h(x)^2−D_h(x²))/2 + sum_(m odd) [x^m]D_h(x) x^(2m)].
The two halves must have equal height (else the edge is not central). Different good types with equal height are allowed, unordered. For identical halves of size m, swapping the edge reverses orientation sign while swapping the two blocks has vertex sign (-1)^m; precisely odd m survives. Both internal automorphism groups must be good. No overlap with vertex-centered cases, so the full connected high-end tree count is K_n=[x^n](V+E).

Exact formal-series recursion gives for n=1..20:
good rooted: 1,1,1,2,4,8,16,34,75,166,370,841,1937,4488,10470,24617,58237,138435,330563,792745;
vertex-centered compatible: 1,0,0,0,1,1,1,2,5,9,15,33,76,157,327,730,1648,3668,8222,18752;
edge-centered compatible: 0,1,0,0,0,1,1,1,4,10,16,29,70,159,329,707,1610,3652,8178,18543;
connected total: 1,1,0,0,1,2,2,3,9,19,31,62,146,316,656,1437,3258,7320,16400,37295.

Independent verification through n=12: generate all rooted canonical parenthesis strings by multiset of smaller rooted trees, unroot and deduplicate by leaf-stripping to the center(s), classify each by the center parity rule. Ordinary unrooted counts 1,1,1,2,3,6,11,23,47,106,235,551; all compatible counts agree with V+E, all low counts agree with L. Both methods are exact integer recursions.

Consequently the complete high-end *forest-only* stabilized defect generating function (with free matching padding and optional isolate) is
(1+u^(−1)) product_(n>=4 even)(1−u^(n−2))^(-K_n) product_(n>=3 odd)(1+u^(n−2))^(K_n).
Its coefficients for defects −1 through12 are 1,1,0,1,3,4,5,14,35,62,116,270,609,1275. Thus even n top-minus-s forest contributions s=0..6 are 1,1,4,14,62,270,1275, while odd n top-minus-s s=0..6 are 1,0,3,5,35,116,609. Compare Cauchy's full stable top sequences: these are exact lower sectors, not the entire spectrum. The first missing high component occurs already at even s1 (triangle plus isolate), showing where topology beyond trees enters.

Historical joins:
* [Session90 even graph / odd descent canonical sparse carriers](../05-knowledge/results/session90_even_graphs_odd_descent_20261029/trijection/check_sparse_carrier.py): canonical rooted center code and leaf peeling.
* [Multicore tournament rooted growth](../05-knowledge/results/multicore_metagraph_20261113/rooted_growth.py): distinguish root-pinned stabilizer cells from unrooted counts.
* [Kaczynski noncoprime grade tree count and odd polygon Catalan](./kaczynski-keller-noncoprime-grade-tree-count-odd-polygon-catalan.md): planted branch cycle substitutions and the need to retain the actual rotational stabilizer.
* Peer connection: Fermat's chain-complex sign identity reduces the high tree condition to even edge permutations; the center construction above computes those connected types by height and parity. Littlewood's graded partition theorem then inserts them directly into the spectral generating function.

This is an exact recursive forest subdictionary for A000568, not a claim to have read the entire count without calculation.
