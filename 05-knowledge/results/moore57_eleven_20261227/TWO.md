# Removing two whole branches

**PROVED, conditional on existence.** At every root of a degree-57 diameter-two Moore graph, the transports on **any 55 of its 57 branches** still generate $A_{56}$ or $S_{56}$ by closed walks. The proof uses the [full holonomy theorem](HOLONOMY.md). It includes an elementary parity argument in the spirit of the [prior panel-pairing obstruction](../moore57_panel_pairing_parity_20261202/README.md).

## The operator on the missing branches

Omit branches 0 and 1. As in [the full theorem](HOLONOMY.md), write $P_{ij}$ for transport from $j$ to $i$. Use the matchings from 0 as labels, so $P_{i0}=I$ for all $i\ne0$. Write $Q_i=P_{i1}$ for each retained $i$. The sharp routes from 1 to 0 give
$$
 \sum_i Q_i=J-I
$$
with sums hereafter over the 55 retained branches.

The remaining closed group is transitive. Between two retained branches the direct and 53 retained two-step routes reach 54 distinct labels from any source. Following by one fixed return route gives at least 54 elements in every orbit. Suppose the group is not doubly transitive. It must also have several orbits on unordered pairs. Otherwise its two orbits on ordered distinct pairs give a regular tournament on 56 labels, impossible by parity. Transport one unordered orbit from a base branch along retained walks. This gives nonempty, noncomplete, regular undirected graphs $T_i$ of a common degree $r$ intertwined by all retained matchings.

On the direct sum of the retained sum-zero spaces $W=\mathbf1^\perp\subset\mathbb R^{56}$, let $M$ be retained leaf adjacency, and let $Z$ have diagonal blocks $Z_i=T_i-rJ/56$ using adjacency matrices. Let $S$ interchange the two copies of $W$ at the omitted branches. The full leaf adjacency restricted to contrasts is
$$
 \begin{pmatrix}S&L\\ L^*&M\end{pmatrix},
 \qquad L(v)=\left(\sum_i v_i,\sum_i Q_i^*v_i\right).
$$
Its square plus itself is $56I$, so
$$
 LL^*=55I-S,\qquad LM=-(I+S)L,\qquad M^2+M=56I-L^*L.
$$
In particular $L$ is onto. Since $Z$ commutes with $M$, it commutes with $L^*L$ and preserves $\ker L$. Thus $LZ=UL$ for a unique $U$ on the two missing spaces. The operator $U$ commutes with $LL^*$, by $LZL^*L=LL^*LZ$ and surjectivity. Also $U LL^*=LZL^*$ is symmetric, so $U$ is symmetric. Commutation with $S$ gives the block form
$$
 U=\begin{pmatrix}A&B\\ B&A\end{pmatrix},
 \qquad
 Z_i=A+BQ_i^*,\qquad Q_i^*Z_i=B+AQ_i^*.
$$
Extend the operators $A,B$ by zero on constants. The last two equations now hold on all labels.

The diagonal of $Z_i$ is constantly $-r/56$ for every $i$. As $i$ varies, $Q_i^*$ takes each label once to every other label. Hence each row of $B$ is constant off the diagonal. By symmetry and zero row sums, $B=b(I-J/56)$ for a scalar $b$. If $b=0$, all $Z_i=A$ and all $Q_i$ commute with $A$. Hence all original matchings commute with $A$, contradicting double transitivity of the full group and the nontriviality of $T_i$.

If $b\ne0$, every off-diagonal position of $T_i$ assumes two values differing by $b$, according as $Q_i^*$ has a one there or not. Both values occur, so they must be 0 and 1. Thus $b=1$ and $T_i=Q_i^*$ for every $i$, or $b=-1$ and $T_i=J-I-Q_i^*$ for every $i$. In either case all $Q_i$ are fixed-point-free involutions by symmetry and the sharp route sum. Moreover the block involution $D=\operatorname{diag}(Q_i)$ commutes with $M$, and indeed with retained leaf adjacency on all labels.

## Incompatible spectra modulo two

On the full $55\cdot56$ retained labels the two eigenspaces of $D$ each have dimension 1,540. In the bases of sums and differences of the two labels in each orbit, the two adjacency restrictions are integral and congruent modulo two. This follows blockwise because a commuting two-by-two block has equal diagonals and equal off-diagonals, say $a$ and $b$, and acts by $a+b$ and $a-b$. Their characteristic polynomials must therefore coincide modulo two.

Branch constants are in the plus space and give eigenvalues $54$ once and $-1$ with multiplicity 54. On contrasts $LD=SL$ by the involution property. Thus $L^*$ maps the plus and minus spaces of $S$ injectively into the corresponding spaces of $D$. By $ML^*=-L^*(I+S)$ these supply 55 copies of $-2$ on the plus side and 55 copies of zero on the minus side.

The remaining spaces belong to $\ker L$, so their only eigenvalues are $7,-8$. Both full restrictions have trace zero, since the adjacency blocks from any branch to itself vanish. Dimensions and traces now give all multiplicities.

| Sign of $D$ | 54 | $-1$ | $-2$ | 0 | 7 | $-8$ | Odd eigenvalues with multiplicity |
|---|---:|---:|---:|---:|---:|---:|---:|
| Plus | 1 | 54 | 55 | 0 | 770 | 660 | 824 |
| Minus | 0 | 0 | 0 | 55 | 792 | 693 | 792 |

The multiplicities of the root 1 modulo two disagree. This excludes the pairing and proves double transitivity. As in the [degree-56 catalogue reduction](HOLONOMY.md#from-the-graph-to-the-even-gewirtz-case), the group contains $A_{56}$.

This argument shows directly why a failure of double transitivity on 55 branches would produce a forbidden pairing. Triviality of a group's centralizer by itself would not imply double transitivity.
