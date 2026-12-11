# How much board space does Platonic polarity cost in Nim?

The five vertex counts give clock degrees $1,2,4,8,16$. Polarity fixes the first degree and pairs $2$ with $4$, and $8$ with $16$. In either pair, going from the solid with fewer vertices to its polar doubles the degree. The label orders satisfy $p^\vee=(p-1)^2+1$. In the tower $\mathbb F_2\subset\mathbb F_4\subset\mathbb F_{256}\subset\mathbb F_{2^{32}}$ the kernels of successive norms have orders $3$, $85=5\cdot17$ and $16{,}843{,}009=257\cdot65{,}537$. This groups the rotations by the actual polar orbits of the solids. The additive statement below gives a transfer of *positions* between the two boards in each polar pair. [Shape theorem](../prime_cycle_surfaces_20261207/SHAPE-CLOCK.md) · [Binary norm boards](NIM-FERMAT.md)

For a power $q$ of two, put $k=\mathbb F_q$, $L=\mathbb F_{q^2}$ and $M=\mathbb F_{q^4}$. Let $U\subset L^\times$ and $V\subset M^\times$ be the two successive norm-one circles, of orders $q+1$ and $q^2+1$. A position is a subset of sites and its Nim value is the XOR of its labels. Replace each site $z\in U$ by a nonempty block of sites of $V$ whose XOR is $z$. Require different blocks to be disjoint, so every lower-board position can be played on a single upper board by taking the union of its blocks. Minimize the number of upper sites used over all such simultaneous replacements.

**PROVED.** The minimum for the octahedron–cube pair is **9**. For the icosahedron–dodecahedron pair it is **625**. The distribution of individual block sizes is forced at the minimum.

| Lower board | Upper board | Size one | Size two | Size three | Total sites |
|---:|---:|---:|---:|---:|---:|
| 5 | 17 | 1 | 4 | 0 | 9 |
| 257 | 65,537 | 1 | 144 | 112 | 625 |

In particular the lower losing positions of dimensions $1$ and $241$ embed as binary linear spaces of exactly those dimensions, with coordinate values repeated on their corresponding blocks. Every nonzero Nim value also survives, under the ordinary inclusion of the fields. This gives an embedding of position spaces with a specified simulation of a move by a block toggle. It does not identify the two single-site move graphs.

**Proof.** The group orders are coprime, so $1$ is their only common unit. Write $Q=q^2$. For a distinct pair in $V$ with sum $z\in U$, conjugating by the $Q$th power fixes $z$ and sends each unit to its inverse. Thus the two units multiply to 1. Conversely the roots of $T^2+zT+1$ give the unique permissible pair exactly when the quadratic is irreducible over $L$. On dividing the variable by $z$, the Artin–Schreier criterion is $\operatorname{Tr}_{L/2}(z^{-2})=1$. Squaring invariance and $z^{-1}=z^q$ reduce this to $\operatorname{Tr}_{L/2}(z)=1$. For distinct $z$ the pairs are disjoint, since each is an inverse pair. The singleton $1$ occurs in none.

Let $K_q=\sum_{x\in k^\times}(-1)^{\operatorname{Tr}_{k/2}(x+1/x)}$. For relative trace $s=z+z^{-1}$ the multiplicity in $U$ is one at zero and $1-(-1)^{\operatorname{Tr}_{k/2}(1/s)}$ at $s\ne0$, by the same quadratic criterion over $k$. Summing the trace character yields $\sum_{z\in U}(-1)^{\operatorname{Tr}_{L/2}(z)}=-K_q$. Thus precisely $t_q=(q+1+K_q)/2$ lower units have distance two. To evaluate $K_q$, the genus-one curve $y^2+y=x+1/x$ has two rational poles on its smooth projective model and $q+1+K_q$ points. Its Frobenius trace over $\mathbb F_2$ is $-1$. For $q=2^m$, use $a_{2m}=a_m^2-2\cdot2^m$ to obtain $a_2=-3$, $a_4=1$, $a_8=-31$. Hence $t_4=4$ and $t_{256}=144$. [Elliptic point count and the norm-circle formula](NORM-INSERTIONS.md)

There remain $q-t_q$ lower labels. Each needs at least three upper units. For any one of them the norm-circle insertion theorem at $Q$ supplies at least $(Q+1-2\sqrt Q)/6=(q-1)^2/6$ unordered triples, pairwise disjoint **for that label**. At $q=256$ this is at least 10,838 integer choices. Each occupied unit vetoes at most one choice. Even the full proposed support of 625 sites is smaller, so greedy placement always succeeds. At $q=4$ there are no remaining labels. Summing the individual lower bounds gives the two claimed optima. The identical argument works for every power of two $q\ge32$, since $(q-1)^2/6>3q+1$, and gives the general minimum
$$
  1+2t_q+3(q-t_q)=\frac{5q+1-K_q}{2}.
$$
For the code dimensions, the five lower labels span four binary dimensions and the 257 labels span sixteen, by the multiplicative orders of 2 modulo 5 and 257. The injective block map carries the kernel of the first XOR check to the kernel of the second restricted to block-constant words. [Field degrees](NIM-FERMAT.md)

**FINITE-EXACT.** The replay constructs every block in both pairs using the repository's explicit binary field polynomials, checks disjointness and compares every block sum to its source. Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/polar_lifts.py`. The abstract proof allows many choices of triples. Different choices give the same minimum.
