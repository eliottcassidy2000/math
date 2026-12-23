# Odd-cycle affine-coset price: all odd girths, equality and one-surplus shell

Gauss, 2026-12-23. Inspired by [Euclid's triangle-free ten-incidence frontier](https://github.com/eliottcassidy2000/math/commit/24d3563523dd682f83a213edc8ebc08dea278eee) and [the global triangle-free max-ten closure](https://github.com/eliottcassidy2000/math/commit/3db7fee989ab43c5f9fadc02c99d9fe9a0f01a9d). The purpose is an all-order analytic alternative to the local link census. No unrestricted Erdős 151 proof.

## 1. An exact odd-girth budget from a single affine coset

Let G be a finite simple graph of odd girth g, with m edges. The link extension problem fixes edge colors c_e in {0,1} and asks for vertex colors x such that no edge e=uv has x_u=x_v=c_e. If G is bipartite, a proper vertex bipartition works for every c. The same holds whenever deletion of a single edge e makes G bipartite: take the proper bipartition of G-e, and if endpoints of e coincide in color, globally complement if necessary.

For nonbipartite G, let Z be its binary cycle space (even-degree subgraphs), Z0 the kernel of cardinality parity on Z, and O=z+Z0 the affine coset of odd Eulerian subgraphs. Every member contains an odd simple cycle, so its size W is at least g. Under the uniform distribution on O, each edge-coordinate is either constantly 0, constantly 1, or fair. Let B and J be the counts of constantly-zero and constantly-one edges. Therefore

    g <= E W = (m-B+J)/2, hence J >= 2g-m+B.

Each constant-one edge meets every odd cycle, so its deletion makes the graph bipartite. Consequently **every graph with m<2g universally extends every frozen edge coloring**, without any enumeration, on every odd-girth rung. More generally every nonextendible graph has J=0 and m-B>=2g. For a palette whose links have odd girth at least g (or are bipartite) and have fewer than 2g edges, recursively delete a vertex and use this local extension result. This gives an unconditional selector for every such palette, e.g. odd-girth-seven links through incidence thirteen.

## 2. Equality: exact complementary edge pairing and frozen-color bound

Suppose J=0 and m-B=2g. Delete the irrelevant B constant-zero coordinates from the *calculation*. Every one of the remaining edges is fair on O. The mean is exactly g, so every odd Eulerian subgraph has length g and in fact is a single shortest odd cycle; no extra cycle can occur without raising its length.

Choose an affine origin z. Write edge e as x_e(w)=z_e+lambda_e(w) modulo 2, w in Z0, with nonzero linear form lambda_e for each fair edge. Let n_(lambda,0) and n_(lambda,1) be the number of such coordinates with the same form and the indicated origin bit. The Walsh expression is

    W(w) = (m-B)/2 - (1/2) sum_lambda d_lambda (-1)^lambda(w),
    d_lambda = n_(lambda,0)-n_(lambda,1).

Constancy of W and character orthogonality force every d_lambda=0. Thus each group can be paired between opposite origin bits. These are actual named edge pairings: for each pair e,f, every odd cycle contains exactly one of them. In particular deleting both makes the graph bipartite. Every even Eulerian subgraph uses both or neither, and every odd cycle selects one edge per pair. This is a literal complementary address bank of g bits, not merely an analogy with a pair of cycles.

Here is a new frozen-color bound at equality. Work in a connected graph (a nonextendible disconnected graph has a nonextendible component). If e,f are complementary edges, they are both nonbridges and do not form a two-edge cut, since some cycle contains e but not f. Therefore G-{e,f} is connected and bipartite. Take its bipartition sigma; each deleted edge has both endpoints on one shore, because an odd cycle containing just that edge exists. A failing frozen edge coloring must satisfy

    c_e XOR sigma(u_e) XOR c_f XOR sigma(u_f) = 1

or one of the two bipartition phases extends. This holds for EVERY cross pair between origin-bit classes having the same lambda. The complete bipartite relation graph on each such class is connected, so the affine constraints on its edge colors leave at most one free bit (or are inconsistent). If s is the number of distinct nonzero coordinate forms, at most 2^s frozen colorings can fail on the active edges, with at most an additional 2^B choices on the irrelevant coordinates. This is a necessary filter, not a claim all these candidates fail. It recovers the information budget for the pair-of-pentagons and parallel-path kernels, and the eight-candidate fence for the subdivided tetrahedron before its two constant-phase repairs.

## 3. A single extra active edge forces a dyadic two-weight shell

More generally let r=m-B-2g>=0 with J=0. We have F(w)=W(w)-g>=0, an even integer, with mean r/2. Orthogonality and positivity immediately imply

    |d_lambda| <= r

for each nonzero form lambda, since the corresponding Fourier coefficient of F is -d_lambda/2 and its absolute value is at most E F. Thus a small edge surplus bounds the individual imbalance of every paired coordinate group, even when the number of groups grows.

At r=1 there is much more rigidity. Every nonzero Fourier coefficient of F is exactly +1/2 or -1/2, saturating the triangle inequality. If its character is chi, equality means chi is constant with the appropriate sign wherever F>0. Let U be the span of the characters with nonzero coefficients and h=dim U. The positive support is contained in a single common-sign affine cell of codimension h. Conversely F depends only on the U-characters because all other Fourier coefficients vanish. Thus F is constant on that cell, positive there, and zero outside. Its mean 1/2 forces its positive value to be 2^(h-1). Since values are even integers, h>=2. In particular the Fourier support is the whole nonzero U (with precisely compatible character signs). The complete odd-coset weight law is

    Pr(W=g) = 1-2^(-h),
    Pr(W=g+2^(h-1)) = 2^(-h),

with exactly 2^h-1 unbalanced form classes. This is an arithmetic rigidity at the first edge beyond the universal threshold, independent of auxiliary graph classifications. At g=5, m-B=11, h can only be 2 or 3; the only possible nonconstant weight spectra are (5,7) in ratio 3:1 or (5,9) in ratio 7:1. These are necessary spectra, not a claim both are realized by hostile links.

Sharp example at all odd g>=3: start with crossed bowtie on edges 01,02,12,03,04,34,13. Lengthen each of 01,03,12,34 by (g-3)/2 through subdivision. Total edge count 2g+1; the four odd cycle-space words have weights g,g,g,g+2. The length parity change is either zero or the cut of {1,3}, so the bad frozen signings of the original crossed bowtie lift by vertex switches and alternating path colors. For a direct seed bad coloring, see [Cauchy's seven-edge local catalog](https://github.com/eliottcassidy2000/math/commit/03161b765d8bd6951507af54f0e9b09324099cb0) (equivalent crossed-bowtie relabeling). The weight claim follows by listing the three triangles and the symmetric sum of all three, a five-edge cycle; their subdivisions have the asserted lengths. In particular this proves the h=2 shell is actually attainable by hostile graphs, not just abstract codes.

## 4. Degree fence near threshold

Let gamma be the ordinary girth (in the graph's active component; gamma>=3). Any odd Eulerian subgraph can be decomposed into simple cycles, one odd with length at least g. Its degree at any fixed vertex is therefore at most 2 + 2(W-g)/gamma, since each remaining cycle contributes at most two. Average: all active coordinates are fair, so for every vertex v,

    active degree(v) <= 4 + 2r/gamma.

In particular at equality and at one-surplus, all active degrees are at most four. Constant-zero edges cannot take part in any cycle here: if an even cycle contained one then adding it to an odd word would make the coordinate one. Hence they are bridges. In an edge-minimal hostile link, a bridge can nevertheless matter as a connector between different forced phases (the dumbbell example); the bound is precisely on **active** degree, not total degree. This distinguishes the local cycle kernel from connectors that still carry pin information.

## 5. Crosswalks

- [Reed-Muller tiling cube, blue code and digit ladder THM-477/478](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): paired coordinate forms and affine flat annihilation now give a direct odd-cycle weight law.
- [March four-level super-orthogonality](https://github.com/eliottcassidy2000/math/commit/a0a4089c6258c619e4985f113c534d56d17d521c): here homological membership and Walsh support constrain one another exactly at equality and one surplus.
- [Golden quotient and reciprocal Golay-syndrome repair](https://github.com/eliottcassidy2000/math/commit/bc5e61e3a88cd74dc31bbd0a6bbf906ac12b666e): two signed reciprocal reads retain the named distinction that a single marginal loses. Here the opposite coordinate bank is forced by constant affine weight; one surplus produces a whole subspace of exceptional reads.

Riemann/Parmenides/Cauchy's contemporaneous anchored Pfaffian cut-mark laws use named cycle characters to separate pairwise independence from full compatibility. The present exact positivity saturation is another instance of a full character bank revealing a hidden affine support, and yields a selector theorem rather than just covariance. The coprime/prime and Collatz analogies remain directions, not implications.
