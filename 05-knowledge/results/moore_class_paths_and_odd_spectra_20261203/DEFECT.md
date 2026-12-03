# A class polynomial that distinguishes the two counting questions

Fix $d\in\{3,7,57\}$ and $n=d^2+1$. Given an $(n+1)$-vertex tournament $T$ and an ordered Hamilton path $p$, let $B_p$ be its decoded symmetric, zero-diagonal $n\times n$ adjacency matrix. For $i<j$, put $(B_p)_{ij}=1$ precisely when $p_{j+1}\to p_i$. Define the squared error in the Moore matrix equation and its generating polynomial by
$$
 E_d(B)=\|B^2+B-(d-1)I-J\|_F^2,\qquad
 Z_{T,d}(z)=\sum_{p\text{ Hamilton in }T} z^{E_d(B_p)}.
$$
These are nonnegative integer exponents and relabelling $T$ leaves the polynomial unchanged. $Z_{T,d}(1)$ counts all Hamilton paths. Its constant coefficient counts exactly the paths decoding a degree-$d$ diameter-two Moore graph, of any isomorphism type. The diagonal equations require degree $d$; the off-diagonal equations require zero common neighbors across an edge and one across a nonedge. Thus **Moore(57) nonexistence is equivalent to the vanishing of this constant coefficient for every 3,251-vertex tournament**. This is an actual equivalent class formulation. Chan–Pak asks which values at one occur over all tournament orders. Recovering the constant coefficient of a particular polynomial from its value at one would require a further theorem.

## Three small graph counts give the complete exponent

For any simple graph $B$ on $n=d^2+1$ sites, let $m$ be its edge count, $C_3$ its undirected triangle count and $C_4$ its undirected four-cycle count (chords allowed). Then
$$
             E_d(B)=12C_3+8C_4+2d(nd-2m).
$$
In particular, after checking the target edge count $m=nd/2$, counting triangles and squares suffices even if the degrees have not been checked.

Indeed let $c_{ij}$ be the common-neighbor count and $r_{ij}=c_{ij}+B_{ij}$ off the diagonal. The sum of $r_{ij}$ over ordered pairs $i\ne j$ is the sum of squared degrees. The sum of $r_{ij}(r_{ij}-1)$ counts $8C_4+12C_3$, choosing ordered opposite sites of a square and ordering its two common neighbors, or taking a directed edge of a triangle with the factor two. Expand $(r_{ij}-1)^2=r_{ij}(r_{ij}-1)-r_{ij}+1$ and add the diagonal terms $(\deg(i)-d)^2$. This gives the identity.

At a Moore board one physical tile edit deleting an edge has error $4d$. Adding a nonedge has error $4(d+1)$: its endpoints have one common neighbor and $d-1$ length-three paths, creating one triangle and $d-1$ squares. For the latter count, each private neighbor of the first endpoint sees the second through a distinct private neighbor by diameter two and square-freeness. This is a local calculation on boards. A different marking of the same tournament can change many tiles at once.

**FINITE-EXACT.** For the Petersen-compatible tournament whose ordinary height is 43,283, 887 marked paths have the required 15 decoded edges. Only seven satisfy the Moore equation. The start of its defect polynomial is $7+18z^{16}+22z^{20}+24z^{24}+63z^{28}$. The [enumeration](defect_check.py) computes every exponent directly from the matrix and independently checks the short-cycle identity on all 43,283 markings.

## The odd invariant set

Rédéi's theorem makes $Z_{T,d}(1)$ odd. More explicitly, for a self-converse tournament choose an involutory anti-automorphism $a$. One exists: tournament automorphism groups have odd order (an involution cannot preserve the arc between two swapped sites), and the group including the anti-automorphisms has twice this order. The map $p\mapsto a(p^{\rm rev})$ is an involution of the full path set. It preserves $E_d$ because decoding sends this operation to reversal of the graph site order. A fixed path must decode a graph admitting a fixed-point-free involution on its even number of sites.

No such involution exists for a Moore graph at these degrees. A swapped nonadjacent pair would fix its unique common neighbor. If every swapped pair were an edge, any edge off that matching together with its image would close a square. Hence each Moore fibre in a self-converse tournament has even size. The full odd invariant set still has a fixed path; its board has positive defect. In particular the two Hoffman–Singleton nodes with compatible counts 7 and 21 cannot be self-converse. Their converses give two more distinct nodes with the same respective filtered counts. In the full Petersen census 16,914 nodes have odd compatible size, pairing into 8,457 converse pairs. [Earlier reflection test](../moore_diagonal_tiling_atlas_20261203/README.md) · [Exact 7 and 21 constructions](PATHS.md)
