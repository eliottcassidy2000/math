# Every odd-total binary anchor can implement an even-cut error-correcting code

The [clean mixed-trace decoder](https://github.com/eliottcassidy2000/math/commit/097f33f2cc93af48b238c894e5e1cdcecee10aef) uses 2n−2 closed reads at even order over F₂. The [one-wrong-cell theorem](https://github.com/eliottcassidy2000/math/commit/e021352828d7cad09cd562c8f73c37b6156c2bc4) gives a sharp even-cut code for direct entries at n=10k. Here the same entire graph code is available with **closed mixed traces at every specified odd-total anchor**, even though the anchor can have many nonzero margins. For arbitrary anchors the optimal worst-anchor graph reduction is exact, not merely an upper bound.

## Program an odd-weight margin with a binary involution

Given the intact ordinary traces, subtract a reference target. All possible differences are D=u e^T+e v^T, with sum u+sum v=0, modulo flipping both potential vectors by e. At a fixed anchor A the mixed trace difference is cPu+v^TQr, where c=e^T A and r=Ae. Both c and r have odd Hamming weight, since A has odd total. Permuting a margin therefore realizes any vector of its particular odd weight.

Given n=2t and an odd weight k=2h+1≤n−1, choose a t-by-t zero-diagonal matrix L with h ones in every row and column (take the next h cyclic positions). Then

    M_k = I_n + L⊗J₂       over F₂

has all row and column weights k. Its nonidentity part squares to zero because J₂²=0, so M_k is invertible and its own inverse. It preserves the all-ones vector and the sum of coordinates. Independently apply this construction to the two margin weights. Their rows can each be written as a suitable permuted margin. Set u'=M_|c| u and v'=M_|r| v. These transformed potentials run bijectively through the very same even-total gauge space. Mixed read choices implementing row i of the first transform and row j of the second therefore return exactly u'_i+v'_j, plus a known reference offset. Different pairs use different registration pairs.

Thus any bipartite graph or multigraph of direct-entry probes can be emulated by closed mixed traces, with its entire distance profile. Conversely the legal anchor A=E₁₁ has weight-one margins, so with this anchor there are no mixed reads except direct potential pairs. This proves the claimed worst-anchor reduction, including when repetitions are allowed.

## Exact budgets that transfer

For a graph on the 2n row and column labels, the difference pattern between two plausible targets is the cut of a proper nonempty **even** set. Consequently s wrong bits and e known erasures are correctable iff every such cut has size at least 2s+e+1. The requirement is on fixed probes after the ordinary trace bank is known intact.

* **One erasure:** the exact worst-anchor budget is 2n for every even n≥2. The alternating 2n-cycle works. To see necessity on the single-entry anchor, a graph with no zero even cut must be connected or consist of precisely two odd components. In the latter case a bridge would split one odd component into an even piece and an odd piece, giving an even cut of size one. Hence each nonsingleton component is bridgeless. A bridgeless odd-order bipartite component of size >1 needs at least |V|+1 edges: equality at |V| would force it to be an odd cycle. At most one component can be a singleton, so at least 2n edges are needed. In the connected case fewer than 2n edges means a tree. Every edge must split it into two odd sets. At any vertex the branches off that vertex then all have odd size and sum to 2n−1, forcing that vertex to have odd degree. Summing degrees on one shore is now even (n even) but must equal the odd number of edges, impossible.
* **One wrong bit, n=10k:** the cited sharp direct-cell result is 24k+1; the involution transfers it intact to every odd-total anchor, including distinct mixed reads. The single-entry anchor gives the same worst-case lower bound.
* **Order two, arbitrary noise with repeats:** the even cut distance is the smaller total multiplicity of the two perfect matchings on the four available cells. Thus distance D needs exactly 2D reads; if distinct reads are required then D>2 is impossible.

The margin involution was checked for every odd weight at each even n≤16 (36 cases). A direct replay of the order-10 subdivided-prism graph checks all 262,143 proper even cuts up to complement and verifies minimum distance three with 25 edges. None of this protects errors in the original ordinary trace bank or claims that a mod-2 mixed trace can be obtained by reduction before the necessary integer decoding in a Pfaffian implementation.
