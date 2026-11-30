# An anchored binary family with a terminating return to 23

**PROVED.** Every integer $h\ge23$ is the number of directed Hamiltonian paths of a loopless oriented graph containing the *same* six-vertex 23-path tournament $S$. For $h>23$ the construction adds one terminal and $\operatorname{bitlength}(h-24)$ other vertices, with $\operatorname{bitlength}(0)=0$. One designated deletion reads a binary digit. Repeating it returns to $S$ in strictly decreasing heights. The reciprocal directed zeta evaluated at 1 also determines $h$ throughout this family. There is an explicit missing comparison for which either orientation creates additional paths.

For a binary square adjacency matrix $A$, the two off-diagonal entries on a pair may be $00,01,10,11$. They give respectively a missing pair, either orientation, or both arcs. Diagonal ones give loops. A tournament has diagonal zero and exactly one arc on each pair. A Hamiltonian path is an ordered list of distinct vertices visiting all sites, so a diagonal entry never changes its count. Loops do change the directed-walk zeta. The earlier compact realizations already cover arbitrary counts in oriented and semicomplete digraphs. Here the additional conditions are the prescribed induced tournament, the decoder by deletion, and the obstruction to completion. [Binary-matrix conventions and earlier constructors](../digraph_matrix_boundary_20261110/README.md)

## The distinguished comparison

Use the tournament $S$ on $0,\ldots,5$ with all arcs increasing except $4\to0$ and $5\to0$. Write $u=0$, $v=1$. Among its 23 Hamiltonian orders, 13 use $u\to v$, 10 start at $v$, one ends at $u$, and one starts at $v$ and ends at $u$. The last is $1,2,3,4,5,0$.

For $h>23$ put $d=h-24$ and $k=\operatorname{bitlength}(d)$. Adjoin an increasing transitive chain $c_1,\ldots,c_k$ and a terminal $w$. Put $c_i\to w$ precisely for the set bits $i-1$ of $d$. Let $K$ denote this chain and terminal. Insert $u\to x$ for every $x\in K$ and $w\to v$. All unspecified cross pairs are absent. The top bit ensures that $K$ has one spanning path ending at $w$, also when $K$ is just $w$. The augmented graph is strongly connected.

Count the nonempty consecutive stretches in $K$ along a spanning path. With one stretch, the possibilities are as follows.

| Position of the stretch | Number |
|---|---:|
| Internal between $u$ and $v$ | 13 |
| First, followed by $v$ | 10 |
| Last, preceded by $u$ | 1 |

Two stretches must be first and last because there is only one possible old entry vertex $u$ and one exit $w\to v$. The intervening old word must run from $v$ to $u$, in exactly one way. Assign each chain site to the first or the last stretch, with $w$ in the first. Both stretches have to be increasing paths. Temporarily allow the last stretch to be empty. If the first contains just $w$, there is one choice. If its last chain site before $w$ is $c_i$, its earlier sites can be any subset of $c_1,\ldots,c_{i-1}$, giving $2^{i-1}$ choices when bit $i-1$ is set. The total is $1+d$. Exactly one assignment has empty last stretch. There are consequently $d$ paths with two stretches and $24+d=h$ paths altogether.

Deleting $c_1$ shifts the remaining address down by one binary place. Precisely,
$$
 h\longmapsto24+\left\lfloor\frac{h-24}{2}\right\rfloor\quad(h>24),
 \qquad 24\longmapsto23
$$
where the last move deletes $w$. Every step has an explicit graph witness. The return may pass through an even height, which is available in this matrix class.

## Exact directed zeta and a completion obstruction

Every simple directed cycle in the new graph contains $u$. Thus in the determinant expansion no two cycles occur in a disjoint packing. For the original seed the reciprocal directed zeta is
$$
 D_S(z)=\det(I-zA_S)=1-z\big((1+z)^3-1\big)\big((1+z)^2-1\big).
$$
Indeed a cycle leaving 0 uses a nonempty subset of $1,2,3$ followed by a nonempty subset of $4,5$, in increasing order. Each extra cycle uses $u\to K$, a path ending at $w$, the exit $w\to v$, and then an increasing old path back to $u$. The path generating polynomial from $v$ to $u$, stopping at its first return to $u$, is $z^2(1+z)^2(2+z)$. The polynomial of paths in $K$ ending at $w$, including the trivial one, is
$$
 b_d(z)=1+z\sum_{i:\ c_i\to w}(1+z)^{i-1}.
$$
Therefore $D_h(z)=D_S(z)-z^2 b_d(z)z^2(1+z)^2(2+z)$. At $z=1$ one obtains
$$
 \boxed{\det(I-A_h)=256-12h}.
$$
The equality includes $S$ itself. This evaluation concerns the reciprocal zeta polynomial, so it does not require convergence of the Euler product at 1. The general tournament height requires a vertex-marked cycle inventory, and equal scalar zetas can give different heights. [Ihara, Mizuno–Sato and the marked tournament formula](../prime_cycles_gauss_chanpak_20261129/README.md)

For each $j\in\{2,3,4,5\}$ consider the missing pair $\{w,j\}$. Choosing $w\to j$ admits the full word formed by traversing $K$ then any old Hamiltonian path starting at $j$. Such a path exists for each $j$. Choosing $j\to w$ admits the word starting with $j,w$, followed by the increasing list of $1,\ldots,5$ omitting $j$, then $0$, then the whole chain omitting $w$. The last old positive vertex before 0 is 4 or 5. Both constructions use only the single newly oriented pair. The four witness words for a given completion are distinct and were absent from the original graph. **Every tournament completion adds at least four paths.** Thus the binary return theorem alone supplies no same-height tournament completion, even for an odd input.

## A second pair of ports gives a return through odd heights only

Keep the same six-vertex seed and auxiliary chain. Now enter $K$ from $u=4$ and leave $w$ for $v=2$. The same one- and two-stretch count applies. For the internal stretch one must count old permutations with the ordered pair $4,2$ consecutive and every *other* step valid in $S$. There are 12 such permutations; traversing the stretch supplies that otherwise missing direction. Six old paths start at 2, seven end at 4, and two run from 2 to 4. Thus for the bit pattern of any $d\ge0$ this graph has
$$
                   H=12+6+7+2d=25+2d .
$$
**Every odd integer $h>23$ therefore has an oriented-graph realization containing $S$ with an odd, strictly descending deletion-only return to $S$.** Start with $d=(h-25)/2$. Deleting $c_1$ sends $25+2d$ to $25+2\lfloor d/2\rfloor$ for $d>0$. At $d=0$ delete $w$ and arrive at 23. For 161 the heights are $161,93,59,41,33,29,27,25,23$.

The determinant also has a simple readout for these ports. Eliminate the acyclic $K$ block in $I-zA$ by its Schur complement. Its determinant is one, and its only contribution to the seed block is $-z^2b_d(z)e_4 e_2^t$. At $z=1$, the $(4,2)$ cofactor of $I-A_S$ is 2 by direct expansion. The rank-one determinant formula gives $\det(I-A)=-20-2(d+1)=3-h$. The seed itself satisfies this identity.

Every tournament completion introduces at least two paths, already forced by orienting the missing pairs $\{w,1\},\{w,3\}$. For $w\to j$, traverse $K$ then an old spanning order starting at $j$. For $j\to w$, use $j,w$, then a path from 2 to 4 on the five old vertices other than $j$, then $c_1,\ldots,c_k$. For $j=1,3$ the indicated five-vertex words are respectively $(2,5,0,3,4)$ and $(2,5,0,1,4)$. The chosen orientations force distinct new orders. Preserving oddness through the binary descent is therefore compatible with persistent failure of exact tournament completion. [General signed-polygon test for odd binary matrices](../odd_binary_matrix_defect_polygon_20261130/README.md)

## A five-vertex block for multiplication by seven

On $0,\ldots,4$ orient every arc increasingly except $4\to0$, and leave $\{2,4\}$ absent. The block $B$ has seven spanning orders. Each orientation of the absent pair creates two new orders and gives a tournament of height nine. The two sets of new orders are disjoint. This is the small missing-pair phenomenon in the earlier construction. [Prior oriented example at seven](../digraph_matrix_boundary_20261110/construction/PROOF.md)

Put a tournament $T$ before $B$, with each vertex of $T$ beating each vertex of $B$. Every spanning order is the concatenation of one spanning order in each part. Consequently this single hole multiplies every height, every surviving order, and every gain or loss of a marked internal flip by seven. For the actual $105\to109$ pair the polynomial recording the two possible marked arcs $s,t$ and the two possible fillings $x,y$ of the hole is
$$
              (79+26s+30t)(7+2x+2y).
$$
Here arc variables specify availability, and each is used at most once in a spanning path. At $x=y=0$ this gives $735\to763$ while preserving the smaller pair. At either tournament filling it gives $945\to981$ if the cross arcs still all point forward.

**PROVED.** Even arbitrary reorientation of all cross arcs cannot repair this filling while preserving the two induced blocks. For disjoint induced subtournaments $A,B$ in a tournament on their union, the combined odd-cycle packings solely within the blocks have total weight $H(A)H(B)$. All other terms in the Grinberg–Stanley formula are nonnegative. Hence $H(T)\ge H(A)H(B)$ for *every* choice of cross arcs. Either filling already imposes a lower bound of $9H(A)$. More generally, for an induced common extension of a flip on $A_-,A_+$ from $p$ to $p+\delta$, let $s=H(B)$ in the unchanged complement and $M_\pm$ be the weights of packings with at least one mixed odd cycle. The required sevenfold endpoints are equivalent to the two tests
$$
          M_-=(7-s)p,\qquad M_+-M_-=(7-s)\delta .
$$
Since $s$ is positive and odd and no tournament has height seven, necessarily $s\in\{1,3,5\}$ (using $H(\varnothing)=1$). For $\delta=4$ the mixed contributions must gain exactly 24, 16 or 8 respectively, in addition to having the right starting weight. The [all-order induced-lift exclusion](LIFT.md) rules out all three for this particular small pair.

A genuine order-seven symmetry faces a further independent constraint. The sharp bound for a strong tournament with an order-seven automorphism gives either the seven-vertex circulants of heights 175 and 189, or height at least 2,163. An automorphism fixes each component in dominance order and acts nontrivially in some component. Thus a board of height 161, 735 or 763 cannot carry an automorphism of order seven, since no component height dividing one of these three values meets the bound. Pairing $p$ and $7p$ does not require a seven-element automorphism group. [THM-5099, sharp seven-symmetry gap](../../../01-canon/theorems/THM-5099-value-refined-scc-recurrence-and-sharp-seven-symmetry-gap.md)

Run [matrices.py](matrices.py) with standard Python 3. It checks actual paths, rooted incidences, exact determinants and the forced new paths independently, including the heights 23, 105, 109, 161, 735 and 763.
