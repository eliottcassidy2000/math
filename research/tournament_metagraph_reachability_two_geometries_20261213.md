# Reachability levels and exact marked-line counts
Use the marked Hamilton path and complement all nonconsecutive arcs, as in the [four-card atlas](../05-knowledge/results/four_vertex_pentagon_quartet_atlas_20261206/README.md). Reflection reverses coordinates and takes the converse. A blue line is fixed in the marked chart, and raw black lines occur in reflected pairs.

The reachability topology consists of suffix unions of the ordered strongly connected components. Thus the transitive endpoint is a chain topology, not discrete (n>1), and the strong endpoint is indiscrete. All open cuts of a marked path are crossed by its end chord. Exactly one end of every complement line has that chord backward, hence a spanning cycle. So the actual blue/black lines cannot connect two nonstrong levels. This independent observation was also made by Galois in the [seminar thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797124785919779).

## Exact color counts
Let a₀=b₀=1. For n≥1 put a_n=2^m, b_n=2^((m+t)/2), with m=(n−1)(n−2)/2 free arcs and t=floor((n−1)/2) fixed free arcs under reflection. Denote the corresponding generating series by A,B. Let F,G count respectively strong presentations and reflection-fixed strong presentations, with zero constant terms. Their exact recurrences are
    F(z)=1−1/A(z)
    G(z)=B(z)(1−F(z²))−1.
The first is the decomposition into consecutive strong blocks of the marked spine; each block is independently strong in its own marked path. For a reflection-fixed presentation the block word must be palindromic; independently choose one strong block for each reflected pair and optionally a reflection-fixed central block. This proves the second.

For a nonstrong composition (s₁,…,sₖ), its marked complement lines are in bijection with its presentations, so the count is ∏f_{sᵢ}. If the composition is palindromic its blue count is the product of f over its left half, times g for the middle block if present; otherwise it has no blue lines. Both endpoints of a complement line cannot be exchanged by reflection because the end chord is fixed by reflection and flipped by complementation. (This is before quotient loops.) Put (a,b,f,g)=(a_n,b_n,f_n,g_n). The four line buckets are (b−g,g−b/2,a−f−b+g,f−a/2−g+b/2) for n≥3. Direct bitmask enumeration through n=7 gives:
    n    blue mixed / blue strong–strong / raw black mixed / raw black strong–strong
    3     1 / 0 / 0 / 0
    4     1 / 1 / 2 / 0
    5     2 / 6 / 12 / 12
    6     5 / 27 / 116 / 364
    7     17 / 239 / 1978 / 14150
To replay, iterate the free masks; a cut survives iff no reversed bit straddles it. Reflection sends (i,j) to (n+1−j,n+1−i); count each complement pair by its smaller mask.

## An exact local coarsening metric and a marked Hamiltonian increment
Add a separate single-arc operation. For an interval of at least two consecutive strong blocks with total size at least 3 reverse u→v, where u is in the first and v in the last. There is an old two-step route u→w→v which survives: choose w between the extreme blocks, or an internal out-neighbor of u or in-neighbor of v when two adjacent blocks are involved and one is nonsingleton. All old reachability remains. The new v→u merges exactly the selected interval, leaving all external cuts unchanged. Two singletons cannot be merged into a strong block.

Any feasible coarser topology is reachable in exactly one flip per newly merged block, from every representative. The upper bound applies the operation in each disjoint prescribed interval. The lower bound applies even to detours: the final induced tournament on each new strong block must be strong and therefore some arc internal to that block joining old components must change. These requirements are on disjoint arc sets.

All old directed cycles survive each merge, and a triangle is added. By the odd-cycle packing formula, H strictly increases. The exact increment is twice the sum of H(T−V(Q)) over ordinary simple directed u-to-v paths Q in the old tournament having an odd number of vertices at least three, with H(empty)=1. Every new odd cycle is such a path plus v→u, so a packing can contain at most one new cycle. Everything disjoint from that cycle is still counted on the old board. This is the marked-interface statistic that the topology omits.

Merging a transitive interval of s≥3 vertices in this way gives H=1+2^(s−2), by choosing an odd subset of the s−2 interior sites. Disjoint merged intervals multiply. Starting with three and absorbing one site at a time attains a longest strict topology chain with n−2 steps; it does not imply universal coverage of Hamiltonian counts.
