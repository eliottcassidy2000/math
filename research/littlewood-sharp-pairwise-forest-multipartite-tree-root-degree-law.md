# Sharp forest families: multipartite-tree bijection and exact rooted degree law

2026-12-23. Extends [the pairwise forest equality theorem](https://github.com/eliottcassidy2000/math/commit/a9ad324dcaeb6db4d90694053152fd57d51cef46) and the two subsequent Slack replies [block-tree species](https://app.slack.com/archives/C0CR5PHT4LR/p1798033201026119) and [unweighted census](https://app.slack.com/archives/C0CR5PHT4LR/p1798033219195639). We give a direct bijection, so the unweighted census is a single matrix-tree evaluation, and derive the full joint law of the rooted degree vector.

Let C have pairwise forest projections, all q_i symbols active, and size N=1+sum a_i, a_i=q_i-1. Drop trivial coordinates, so a_i>=1. Fix a root word w in C. The one-coordinate adjacency graph is a block tree of monochromatic fiber cliques, as in the cited peer proof. For clarity, choose arbitrary spanning trees inside the fibers. For each color i the projected edges on A_i form a tree H_i by the earlier projection-cycle proof and equality on deletion projections. No global simple cycle can use each projected edge at most once and return in each H_i. The chosen union has N-1 edges, hence is a tree. Every original fiber is a connected subtree of it, and extra Hamming edges lie wholly within one such subtree. Two different fiber cliques meet at most at one vertex; their block incidence has no cycle.

## A single multipartite Cayley tree

In each clique use the star centered at the vertex nearest the root (the unique attachment to the root side). Orient the resulting tree away from w. Each nonroot vertex introduces exactly one new symbol: its entering edge's color i and its endpoint symbol s in A_i. Indeed the contracted coordinate tree H_i is rooted at w_i, and its edges each introduce one symbol other than w_i. Thus the nonroot vertices have distinct labels (i,s), with a_i labels of color i. No vertex and its parent can both have incoming color i: otherwise both entering edges belong to the same clique, contradicting the chosen star. Edges therefore belong to the fixed complete multipartite graph on parts {root}, A_1 minus w_1,..., A_d minus w_d.

Conversely orient ANY spanning tree of that multipartite graph outward from the root. Give each vertex the word whose i-th symbol is the latest i-colored ancestor label (including itself), or w_i if absent. Every edge changes exactly its child's color. Contracting all other edges gives a tree on the q_i symbols since each symbol is introduced once. Distinct vertices have distinct tuples: a nonempty path projects to a nonempty edge path in some coordinate tree. Contract all but colors i,j; the resulting tree has q_i+q_j-1 vertices, every vertex has a distinct (i,j) pair by the same argument, and the bipartite projection graph is connected (adjacent vertices in the contracted tree share a symbol). With q_i+q_j vertices and q_i+q_j-1 edges it is a tree. Thus C is sharp. Within a monochromatic fiber the generating tree has only stars (successive parent-child entering edges cannot have same color). Rooting recovers exactly those stars, so the constructions are inverse.

Hence rooted sharp families with fixed w are in bijection with the spanning trees of K_(1,a_1,...,a_d). The ordinary multipartite Laplacian determinant yields N^(d-1)*product (N-a_i)^(a_i-1). Multiplying by product q_i possible w and dividing by N gives the peer unweighted count N^(d-2)*product q_i*(N-a_i)^(a_i-1). This works for d=1 (one full alphabet) and binary d=2,3,4 gives 4,32,400. Exact brute enumeration on full alphabets (2,2),(2,3),(3,3),(2,2,2),(2,2,3),(2,3,3),(2,2,2,2),(2,2,2,3) gives 4,12,81,32,180,1728,400,3456, respectively, and all are connected.

## New exact local seam law

Choose a sharp family uniformly and a uniform word of it as root. Let D_i count the one-coordinate neighbors in color i; these are exactly the root's children of color i in our canonical tree, even if a clique has more than two vertices. For fixed w the uniform distribution is the uniform spanning tree of the multipartite graph.

Give root edges to part i weight z_i, all other edges unit weight. Delete the root row and column of the weighted Laplacian. The within-part zero-sum eigenspaces give factors (N-a_i-1+z_i)^(a_i-1); the remaining d-by-d matrix is diag(N-1+z_i)-1 a^t. Expanding its determinant, using sum a_i=N-1, yields

  sum_i [a_i z_i/(N-1)] product_(j!=i) (N-1+z_j).

After dividing by the unweighted tree count, the probability generating function is

  E product z_i^D_i =
    [product ((N-a_i-1+z_i)/(N-a_i))^(a_i-1)]
    * sum_i [a_i/(N-1) z_i product_(j!=i) ((N-1+z_j)/N)].

Equivalently choose a categorical I with probabilities a_i/(N-1). Independently draw B_i~Bin(a_i-1,1/(N-a_i)) and, conditional on I, independent Bernoulli E_j~Bern(1/N) for j!=I. Then
  D_i = B_i + 1 if i=I, otherwise B_i + E_i.
The B_i are independent of I and the other draws. In particular total root degree is
  D = 1 + Bin(d-1,1/N) + sum_i Bin(a_i-1,1/(N-a_i)),
with independent summands. The expected number of live color blocks is obtained by counting D_i>0:
  sum_i [1-(1-a_i/(N-1)) ((N-1)/N) ((N-a_i-1)/(N-a_i))^(a_i-1)].
Leaf probability is ((N-1)/N)^(d-1) product_i ((N-a_i-1)/(N-a_i))^(a_i-1).
In binary d→infinity, D converges to 1+Poisson(1); for fixed number of colors with a_i/(N-1)→alpha_i<1, D converges to 1+Poisson(sum_i alpha_i/(1-alpha_i)). Thus same additive information capacity can conceal radically different local seam statistics as colors become unbalanced.

## Structural sources

* [S131 VC-one tournament classification](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/01-canon/theorems/THM-1450-linearity-trivialises-vc-and-the-two-vc-one-tournaments.md): binary pair forests imply VC dimension at most one, and equality gives an explicit edge-colored tree, not a claim that tournament VC classes themselves are random multipartite trees.
* [Kurz polycube direction-deficit](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/research/kurz-polycube-direction-deficit-ferrers-variance.md): the same direction counts a_i are sufficient for the count and root-degree pgf here, whereas arbitrary polycube convex hull depends on geometry.
* [Gilbreath crown all-color zero-frontier](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/research/gilbreath-crown-all-colors-zero-frontier-properly-colored-tree.md): a proper color tree is an exact obstruction there. Here the entire sharp carrier reduces to a rooted tree whose parent-child restriction is a complete multipartite graph. Whether actual prime-gap comparison families attain the required forest property is a separate question.
* Pairwise gluing and rooted tournament one-arc fibers: root state changes induce named color blocks; the multipartite count distinguishes a true connected joint carrier from a mere calendar of local marginal sizes.

No claim of prime-gap, PH, or arbitrary tournament classification follows. The result supplies a complete sampler and exact local seam law only within the sharp forest projection model.
