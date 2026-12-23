# Sharp pairwise-forest families: independent block occupancy

Let q_i>=2 be active named alphabet sizes, a_i=q_i-1, N=1+sum a_i and H_i=N-a_i. Consider uniformly random tuple families of size N whose two-coordinate bipartite projections are all forests. For each i let b_{i,k} count nontrivial maximal one-coordinate cliques of color i having k+1 words, k>=1, and b_i=sum_k b_{i,k}.

**Theorem.** The entire array of block profiles has exactly the law of independent occupancy experiments, one per color: throw a_i distinguishable balls independently into H_i equiprobable boxes; b_{i,k} counts boxes holding k balls. In particular sum k b_{i,k}=a_i, and the number of families with that profile is

    N^(d-2) product_i [q_i a_i! (H_i)_{b_i} /
                       (H_i product_k b_{i,k}! (k!)^b_{i,k})].

Here (H)_b is the falling factorial. Summing gives N^(d-2) product_i q_i H_i^(a_i-1). Thus P(b_i=b)=(H_i)_b S(a_i,b)/H_i^a_i, with S a Stirling number of the second kind, independently across all colors. E[b_i]=H_i(1-(1-1/H_i)^a_i). The physical locations and intersections of these cliques are not claimed independent.

## Canonical colored block tree

The size bound is from [the pair-projection theorem](https://github.com/eliottcassidy2000/math/commit/a9ad324dcaeb6db4d90694053152fd57d51cef46). For each fiber of the projection forgetting i, choose a spanning tree; its edges have color i. Project chosen i-edges onto the i-symbol alphabet. A simple cycle (including a parallel pair) would induce a closed walk in each ij bipartite forest. Each i-symbol occurs once on the cycle; parity of the edges at that symbol forces the two incident j-labels equal. Hence all edges in the cycle have identical other coordinate labels, placing the whole cycle inside one fiber tree, impossible. The projected i-edges are therefore injective and form a forest. A global cycle of chosen word edges would project to a nonempty closed walk without repeated edge in one of these forests, also impossible.

The projection forgetting i has at most N-a_i words by the lower-dimensional bound, so at least a_i chosen i-edges; their forest has at most a_i. Equality follows, all color projections are trees, and the full chosen graph is a tree. A path between words differing only in i cannot contain any other color, by the closed-walk rule. Completing monochromatic connected pieces to cliques produces the canonical colored block tree, with at most one block of a given color at a vertex. Conversely a colored block tree of this form yields the tuples by naming components after deleting each color, in product q_i! ways. Contract colors other than i,j in chosen spanning trees of the blocks: the reduced tree has a_i+a_j+1 vertices with distinct pair symbols, so the pair projection is connected and has q_i+q_j-1 edges, a tree.

## Proof by profile-marked labeled species

Let z count vertex labels, x_i count excess vertices of color-i blocks, and y_{i,k} mark blocks of size k+1. Set P_i(v)=1+sum_{k>=1} y_{i,k} v^k/k!. Rooting a labeled block tree, let R be its exponential generating function and T_i the rooted tree with color i unavailable at the root. There is at most one block of each available color, whose other k vertices are an unordered set of rooted subtrees. Therefore

    R=z product_i P_i(x_i T_i),    T_i=R/P_i(x_i T_i).

Writing V_i=x_i T_i, the local inverse is V_i(s)=s/P_i(V_i(s)), evaluated at s=x_i R. Scalar Lagrange inversion in z gives

    [z^N x^a]R = (1/N) product_i [s^a_i]P_i(V_i(s))^N.

A second scalar Lagrange inversion, using H=N-a>0, gives

    [s^a]P(V(s))^N = (N/H)[v^a]P(v)^H,

also correct at a=0. Coefficient of the block marks in P_i(v)^H_i is (H_i)_{b_i}/product_k b_{i,k}!(k!)^b_{i,k}. Unroot by N, multiply product q_i! to name the alphabets (the EGF factorial cancels the arbitrary word labeling factorial). This proves the count. Relative to the unmarked total it is the occupancy probability, independently across i.

## Exact check

Enumerate all N-subsets of the alphabet product, reject inactive alphabets and cyclic projections by disjoint sets, collect sorted excesses of all nontrivial deletion fibers. Exact joint checks:

| q | subsets | sharp families | profiles | disagreements |
|---|---:|---:|---:|---:|
| 3,3,2 | 18564 | 1728 | 4 | 0 |
| 4,2,2 | 8008 | 864 | 3 | 0 |
| 3,3,3 | 888030 | 23625 | 8 | 0 |

For (3,3,3) all-three unsplit has 189 families, each single split 756, each double split 3024, all split 12096. For (4,2,2) the first-color excess profiles 3,1+2,1+1+1 have 96,576,192 families.

## Archive links

- [Equal-profile register and tape steps](https://github.com/eliottcassidy2000/math/blob/0de1615015decdc5f46f7997b9b376a1173bc35e/05-knowledge/results/session168_computational_structures_20261103/turing/NOTE.md): equal physical-fiber profiles do not determine their attachment or named controller.
- [Triangular quotient median seam](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/05-knowledge/results/hadwiger_triangular_quotient_median_seam_formula_20261210.md): separate rail charges have an exact factorized law here; their placement still couples.
- [Seven-versus-fifteen named Fano gluing](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/05-knowledge/results/relation_gluing_7_15_20261028/check.py): naming component symbols incurs q_i!, whereas a general incidence cycle need not be recoverable from pair projections.

Finite structural law only, no general hierarchy separation or unrestricted Erdős conjecture. The rooted multipartite spanning-tree approach independently supplies a local read-budget distribution; the result here concerns global profiles, rather than the maximum incident-color count at a single word.