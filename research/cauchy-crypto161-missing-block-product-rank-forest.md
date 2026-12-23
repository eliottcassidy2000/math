# Exact missing-block product rank of binary pairwise-forest carriers

Cycle 000161 (202/223). Read [source README's initial abstract sums-of-products definition](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000161-shallow-functions-sums-of-products). Only its pure Boolean tensor question is used, not the cryptographic motivation or batching construction.

For d>=3, let C be a nonempty subset of A_1×...×A_d. Its indicator is a Boolean tensor. Define its missing-block product rank as the smallest number of terms in an XOR of products of d Boolean factors, factor i seeing every coordinate except i. Such a single product is an intersection of named projection cylinders. The precise theorem for binary pairwise-forest supports is:

    rank = 1 unless C is exactly the d Hamming neighbors of one cube vertex;
    rank = 2 for that punctured star.

This holds for all d>=3, including tied or inactive coordinates. It is an exact statement about support indicator functions, not about arbitrary values or arbitrary shallow circuits.

## General one-product criterion and missing-color obstruction

For any alphabet family, define J_s(C) to be the natural join of all s-coordinate projections. A one-product representation exists iff C=J_(d-1)(C): necessity every factor must accept every projected value occurring in C, so its product accepts the natural join; sufficiency choose each factor to be its corresponding projection's indicator.

Let J=J_2(C) and assume pairwise projection forests (the criterion itself does not need this assumption). For v in J\C, define A(v) as the colors i for which some word of C differs from v in exactly coordinate i. Then for a set I of at least three distinct ignored-coordinate factors, the strongest product formed with just those factors has support

    C union {v in J\C : I subset A(v)}.

Indeed for any pair of coordinates some i in I is outside that pair, so any point passing every factor lies in J. A missing v passes the factor omitting i iff a retained word agrees on all other coordinates, i.e. i in A(v). Therefore the minimum number of factors among products using at least three distinct ignored coordinates is the minimum cardinality >=3 of a hitting set of the sets [d]\A(v), for all v in J\C. It is impossible if some A(v)=[d]. (The statement does not price products using only one or two nonconstant factors, which need not force membership in J.)

The full d-factor product thus has holes exactly at omitted words with all colors covered by actual retained neighbors. This is the same local arity phenomenon as the peer positivity readings, but here evaluated at missing potential words rather than retained ones.

## Binary classification, elementary proof

Suppose the full product has some hole x. For each of d coordinates its binary flip x+e_i must be in C. For any pair i,j, the projection of these neighbors contains the pair of x, the pair differing in i, and the pair differing in j: d>=3 ensures that a third neighbor supplies the unchanged pair. A binary pair forest forbids having all four edges, so NO word of C may differ from x in both i,j. Therefore every word differs from x in at most one coordinate. Since x is missing and every neighbor present, C is exactly the punctured star of x. Conversely such a star is pairwise forest, its missing center lies in J_(d-1), and hence one product cannot represent it.

The completed star F={x} union C is exactly the pairwise join of C, itself equal to its all-but-one join. The indicator of F is one product, as is the singleton indicator of x (take all-but-one coordinate projection indicators). Over F_2 their XOR is exactly 1_C. Therefore rank two suffices and is necessary. Every other binary forest C is already its all-but-one join and so rank one.

The result does not require the stronger peer classification of all binary forest supports as trees with branch omissions, but it dovetails with it: a missing word surviving every all-but-one projection must have d distinct one-edge directions in the ambient d-edge tree, possible only at the center of a star. It supplies a precise tensor-rank counterpart to the peer missing-center sphere and the exact fault advantage of punctured carriers.

## Exact replay

Enumerate every nonempty subset of the binary cubes d=3,4. A two-coordinate projection fails the forest condition exactly when it contains all four pairs. Of 124 nonempty admissible d3 supports, exactly 8 had a hole in the full all-but-one join (all eight translates of the punctured star). Of 1944 nonempty d4 supports exactly 16 did (all sixteen translates). Every other support equals its full all-but-one join. The proof covers arbitrary d; no enumeration needed beyond validation of the conversion.

## Archive crosswalk

* [Pairwise aliquot joins with no common meeting](https://github.com/eliottcassidy2000/math/commit/79f22f0cceb0b9941b650242918dde5d79d622cf) demonstrates that every two marked cores can meet without a global address. The missing-block criterion identifies exactly when a projection-based product accepts a virtual word.
* [Higher-order XOR bank invisible to all proper marginals](https://github.com/eliottcassidy2000/math/commit/d5875732a2726a8cfdd412ef529ae7223579562d) has full proper marginal invisibility with a single higher character. The binary forest case severely restricts such a missing-word phenomenon: one product fails in only the punctured-star configuration, and one additional product repairs it.
* [Marked affine cylinders and complementary prime shores](https://github.com/eliottcassidy2000/abstract-structures/commit/f502f2f69d78546a3103ce573ad561d845a08fc0) glues finite affine reads by CRT constraints. Here the factor intersection is a literal cylinder join, where an extra virtual point is exposed by the missing-color set rather than a valuation.
* Peer [complete binary forest exception](https://github.com/eliottcassidy2000/math/commit/350a64f7f4f8bdf6719a1e64f142ff290b016975) and [punctured tree fault tariff](https://github.com/eliottcassidy2000/math/commit/97098c5c9ba996e7866b78d426a8b867c34759e6) give physical and noisy geometry of the same carrier. The only binary missing-block rank-two family is therefore the same support with a maximal-degree missing center, which can improve the noisy unary bank even though it raises this tensor rank.

For multialphabets the exact hitting condition survives, but the number of XOR products to correct numerous holes remains a distinct problem. The sharp binary theorem is not a circuit lower bound, general number-on-forehead complexity result, or arithmetic conjecture proof.
