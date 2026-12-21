# Sharp swap rank for cyclic odd tournaments: an exact one-eighth limit

Build on [Cauchy's support-to-minrank reduction](https://github.com/eliottcassidy2000/math/blob/31906f77eaf67636bbe51d3fbda389e1d42f35eb/research/cauchy-tate-swap-support-minrank-cyclic-packets.md), [Riemann's common-flag bound](https://github.com/eliottcassidy2000/abstract-structures/blob/b87bdebd394e4cdf972ec89359cf2f35e9a55773/abstract-concepts/tate-exchange-and-tournament-splice-bit-cost.md) and the [proposed Tate-divisor proof's exchange obstruction](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex). We solve a restricted final-supported ordinary-rank problem, not the manuscript's arbitrary changing-block model or border-rank closure.

Let n=2k+1, V have scalar named basis v_i (indices mod n), and allow final X to send first-register index i only to i itself or to i+1,...,i+k. The support is the usual cyclic regular tournament, with loops allowed. S is full swap on V⊗V. The exact theorem, **over every field**, is
    min rank(S−X)=binom(k+1,2).
The relative error tends to 1/8 as k→∞, precisely k(k+1)/(2(2k+1)^2). This is a second mathematical occurrence of the [marked one-eighth observer wedge](https://github.com/eliottcassidy2000/math/blob/cca3db479645aa5b29c69e7dc47e2cbc78c03f01/research/shannon-chan-pak-strong-border-one-eighth-communication-wedge.md), but here the quantity is ordinary rank error in a directed supported exchange rather than stored bits.

## Minrank and lower bound

Cauchy's reduction leaves only the missing ordered pairs (i,j) with j→i. The fitting matrix L has diagonal one; entry from (i,j) to (h,l) is forced zero unless A(i,l) is allowed, except for its own diagonal. A fitting L of rank r extends to the whole exchange error with that rank.

Restrict to missing pairs with 0<=i<k and k+i+1<=j<=2k. There are k+(k−1)+...+1 pairs. If source i is at or below target first index h, then l−i>=k+1 and A(i,l) is forbidden. Ordered by first index, the restricted matrix is triangular with identity diagonal blocks. Its full size gives the lower bound.

## Exterior-power construction attaining the lower bound

Use an auxiliary space W of dimension k+1, with vectors w_0,...,w_(2k) such that every k+1 consecutive vectors cyclically are independent. Such a list exists over every field:
    e_0,e_1,...,e_k, e_0+e_k,e_1+e_k,...,e_(k−1)+e_k.
A window entirely in the first-to-second transition replaces basis vectors one at a time by e_j+e_k. A window crossing the wrap contains a shared e_j and e_j+e_k, which yield e_k, and then all the other basis directions. Thus each window is a basis.

For missing pair (i,j), j∈I_i={i−k,...,i−1}, put
    u_ij= exterior product of the w_h for h∈I_i minus {j},
in E=Λ^(k−1)W, dimension binom(k+1,2). Choose a volume form on W and let p_i be the normal covector obtained by wedging every w_h in I_i. For fixed l, the k covectors p_i with i∈O_l={l+1,...,l+k} all annihilate w_l and are linearly independent. Indeed p_(l+r)(w_(l+j))=0 for j<r, and p_(l+r)(w_(l+r)) is nonzero by consecutive-window independence. Evaluation at j=1,...,k−1 eliminates the first k−1 coefficients of a possible relation, then the last covector is nonzero.

For each row (h,l) choose z_hl∈W dual to this normal bank, with a normalization sign so that
    volume(u_il ∧ w_l ∧ z_hl) = [i=h]
for all i∈O_l. Define
    L_(h,l),(i,j)=volume(u_ij ∧ w_l ∧ z_hl).
If A(i,l) is forbidden then l belongs to I_i. For j≠l the wedge already contains w_l and is zero. For j=l the choice of z gives the required identity value. All other entries are unconstrained. This factors through E, so rank<=binom(k+1,2), attaining the triangular lower bound. No positivity or characteristic restriction is used; normalize by nonzero determinants only.

## Paley(7) has the same exact rank six, but for a different reason

Paley(7) has arcs i→i+1,i+2,i+4. The acyclic-subset bound in its missing-pair graph is only five, and a directed-triangle clique cover costs seven. Both miss the true minimum, which is **six over every field**.

Upper bound: the same exterior construction with k=3 works if each incoming triple of vectors is independent and for each l the three outgoing normal covectors are independent. An integral list of vectors (encoded by their binary bits in coordinate order from least to greatest) is
    11,15,13,9,12,10,14.
The seven corresponding integer normal covectors (cofactors of the incoming triple) are
    (1,1,0,−1), (−1,0,−1,1), (0,−1,0,1),
    (0,0,−1,1), (1,0,0,−1), (−1,1,−1,1), (0,−1,−1,1).
Every incoming cofactor vector is primitive with a ±1 entry. Every outgoing triple has a 3×3 minor ±1 (the seven minor rows are enumerated below). Hence independence and the exterior factorization work in every characteristic:
    (1,−1,0,−1), (1,−1,1,−1), (−1,0,−1,1),
    (−1,0,0,1), (0,0,−1,1), (0,1,0,1), (0,−1,1,−1).

Lower bound: assume fitting rank r<=5. Factor the matrix in an r-dimensional space (enlarge to dimension five if necessary). For each i let U_i be the span of its three incoming-pair column vectors; for each l let V_l be the span of the three outgoing-pair row covectors. Both spans have dimension three because their relevant diagonal submatrices are identity. If l→i, the U_i×V_l pairing has rank exactly one, with a distinct coordinate kernel for every l∈I_i. In dimension five this forces the two-plane W_l=ann(V_l) into U_i. The Paley in-neighbor triples form the lines of a Fano plane: each pair of l's occurs together. Thus the seven W_l are pairwise distinct (their kernels inside the common U_i differ) and pairwise intersect in a line.

An elementary Grassmann-graph fact: a family of distinct pairwise-intersecting two-planes either shares one common line or lies entirely in a common three-space. To see it, take two planes meeting in L. A third outside their three-space must meet both in L, and every further plane must then also contain L. In the all-in-three-space case all U_i equal that three-space, impossible because a row for a fixed l must be nonzero at its own U_i and zero on the other U_i with l→i.

In the common-line case, quotient by that line. The seven W_l become distinct projective points, and the seven Fano triples are collinear because each sits in U_i/L of dimension two. These points span at most dimension three: if three independent points exist, the lines between them give three further points, and a Fano line through two of the six gives the seventh. Hence the original union of U_i spans a space of dimension at most four. For fixed l this span contains W_l of dimension two, so its pairing with V_l has rank at most two. But the three columns u_il for i∈O_l have identity pairing with the three rows in V_l, forcing rank three. Contradiction. The lower bound six follows, over arbitrary characteristic.

This pinpoints a genuine Fano/Paley contribution: its local Grassmann geometry supplies a lower bound not visible from acyclic subsets, while the exterior² of a four-coordinate bank shares one rank direction beyond the clique packing. The cyclic case's exterior^(k−1) uses the same principle at every odd order. Neither result asserts a universal approximate exchange lower bound for arbitrary operator products or a Chan–Pak scalar realization.

Archive links: [six-point normalized missing lattice directions](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-gilbreath-overlap-forest-arithmetic-tensor-smith.md) motivate keeping the exterior interface; [Paley(7) two Fano planes and tournament surface](https://github.com/eliottcassidy2000/math/blob/main/research/geodesic-rotation-parity-tournament-hypergraph-memory-atlas.md) retain the incidence geometry; [the Chan–Pak marked Hamilton-port Smith layers](https://github.com/eliottcassidy2000/math/blob/7a4c6a8f400c11d9cef763eb4a8850f1ef65a24d/research/fermat-chan-pak-permutation-seam-dyadic-smith.md) distinguish local rank across fields. Here our explicit unit minors make the optimum uniform over all fields.
