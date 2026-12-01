# The Mazur fifteen as five binary columns, and a lossless nested Moore list codec

**PROVED and FINITE-EXACT**, December 1, 2026. The arithmetic labels organize particular graph charts. No torsion group is assumed to cause a graph incidence and no degree-57 graph is constructed.

## 1. A base-five clock acting on four binary bits

The [Mazur list](https://doi.org/10.1007/BF02684339) has three natural arithmetic sectors: five odd cyclic types; six even cyclic types; four types $D_m=C_2\times C_m$ for $m=2,4,6,8$. The inherited [E7 and genus-two dictionary](../mazur_two_sectors_e7_genus2_20261130/README.md) models these with the fifteen pairs of six names. Its star has five labels; the other ten are the Petersen graph when joined by disjointness. The inherited [three pentads](../moore_mazur_contacts_20261129/TORSION.md) instead use two specific arithmetic stars intersecting at the trivial group and a pentagon. These are distinct markings, not three interchangeable copies of the same partition.

Name the six sites $\infty,0,1,2,3,4$. On the five finite names we can keep the cyclic clock but arrange the fifteen labels as **three pentads by rows and five disjoint triples by columns**:
$$
M_i=\{\{\infty,i\},\{i-2,i+2\},\{i-1,i+1\}\},\qquad i\in\mathbb Z/5 .
$$
The three lanes are the star, the edges of the pentagon, and the edges of its pentagram. The five columns are a one-factorization: each finite pair has its unique midpoint, and each star edge occurs once. For this clock it is the unique invariant one-factorization. The matching containing $\{\infty,0\}$ must pair the other four names; of its three possibilities the two noncentered matchings have both finite edges in the same lane, so their translates repeat edges and cannot be a factorization.

This grid is also a literal binary construction. In $\mathbb F_{16}$ let $\zeta$ have order five, send $\{\infty,i\}$ to $\zeta^i$, and send $\{i,j\}$ to $\zeta^i+\zeta^j$. The sum of the five powers is zero and any four are independent: $\zeta$ has degree four over $\mathbb F_2$. Thus this identifies the fifteen duads with the fifteen nonzero binary vectors in four dimensions; the relation of even subsets modulo complements is respected. The symplectic form is
$$
B(x,y)=\operatorname{Tr}_{\mathbb F_4/\mathbb F_2}(xy^4+x^4y).
$$
On distinct star elements it gives $\operatorname{Tr}_{16/2}(\zeta^{j-i})=1$, agreeing with intersection at the name $\infty$, and it is zero on equal arguments. Bilinearity gives parity of intersection on all duads. Put $\eta=\zeta+\zeta^{-1}$. Then $\eta^2=\zeta^2+\zeta^{-2}$ and $\eta+\eta^2=1$, so $M_i$ is exactly the nonzero part of the $\mathbb F_4$ line $\zeta^i\mathbb F_4$. The three lanes are its three nonzero scalars, and shift by $\zeta$ is a genuine order-five symplectic clock. Arbitrary scalar cycling of the lanes preserves the line partition but need not preserve the trace pairing; equal-sized lanes do not imply interchangeable edges.

Here is one named labelling. Use the two triples $\{\infty,1,4\}$ and $\{0,2,3\}$ for the prior E6 cut. On the two finite lanes, a crossing duad gets an even cyclic label, and a noncrossing one gets a noncyclic label.

| lane / finite phase | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| star | $C_5$ | $C_3$ | $1$ | $C_9$ | $C_7$ |
| $\pm2$ | $D_4$ | $C_2$ | $C_4$ | $C_6$ | $C_8$ |
| $\pm1$ | $D_6$ | $D_2$ | $C_{10}$ | $C_{12}$ | $D_8$ |

This deliberately preserves the **5+6+4** membership and puts the PPVW distinguished triple $(C_2,C_3,D_2)$ in a single isotropic column. It also puts the two $21,7$ threshold labels $(1,C_4)$ in one column, not on a shared edge, and does not assert either threshold is a proved rank cap. [Correct PPVW columns and the two nines](../torsion_thresholds_square_sum_20261129/README.md). There is a genuine tradeoff with the finer reordering that assigns all three odd 3-power types to crossing star edges. Here the crossing-star phases are $0,2,3$; at each, the two nonstar duads are either both crossing or both noncrossing. So that finer reordering cannot also place the differentiated triple in a column. The rank partitions and arithmetic group partitions can be useful independent readings, but should not be silently merged.

## 2. Exact contact lists if fifteen Hoffman–Singleton copies sit inside the graph

General setup: let $d\ge2$, write $m=d^2+1$, $K=d^2+d+1$, $k=2d+1$, and $r=d(d-1)$. Suppose a degree-$K$ diameter-two Moore graph contains $k$ disjoint induced degree-$d$ Moore graphs, with **no edges between copies**. This is the saturated nesting discussed in the [Moore shell atlas](../nested_moore_shells_edge_grid_20261126/README.md). It holds for the five pentagons on one shore of Hoffman–Singleton ($d=2$). The fifteen Hoffman–Singleton copies at $d=7$ are a hypothesis, not a consequence of the degree being 57.

There are $m^2$ middle sites. A middle site attaches at most once to each copy, since two vertices within one copy are already at distance at most two inside it. Each copy supplies $m(K-d)=m^2$ contacts, so every middle site attaches exactly once. Any two symbols from different copies have a unique common middle neighbor. Thus the $k$ coordinates of the middle sites form an orthogonal array: each pair of coordinates sees each ordered symbol pair exactly once. The middle degree is $r=K-k$.

In the degree-57 case, choose two columns as address coordinates: the middle sites are ordered pairs in $\{0,\ldots,49\}^2$. The entire array is then **13 lists of length 2,500**; the first two columns are implicit. The fifteen torsion labels can be assigned to the fifteen columns via the binary-five grid above. Inside each 50-symbol alphabet the two shores can supply a bit, and an address-slot pair of base-five digits supplies the remaining 25 states.

**At most three columns can keep that bit autonomous.** If the bit in another column depends only on the two address bits (and not their quinary digits), orthogonality with each address column requires a balanced Boolean function on every row and column of a $2\times2$ table. The only possibilities are XOR and its complement. Two further columns with that property cannot be orthogonal to each other. Thus **at least twelve of the fifteen columns must let their output bit depend on the quinary address data as well**, whatever the first two address columns and balanced bits. This is sharp as a restriction on arrays alone at three columns, as witnessed by the group table of $C_2\times C_{25}$, not a sharpness claim for a fifteen-column Moore array. A straightforward product of one binary and one quinary multiplication table therefore cannot be the full address compiler.

## 3. The middle adjacency needs at most 784 contact lists, not 2,500

Let $D_j$ be the incidence matrix of the $j$th coordinate (middle sites by its $m$ symbols); $H_j$ the fixed adjacency of the copy; and $X$ the unknown middle adjacency. Write $J$ for an all-ones matrix of the indicated dimensions. Orthogonality of coordinates makes
$$
P=\frac1m\sum_{j=1}^k D_jD_j^{\mathsf T}-\frac{k-1}{m^2}J
$$
the orthogonal projector on the known space of coordinate functions. Its rank is $1+k(m-1)$. The cross equations are $XD_j+D_j(H_j+I)=J$, since there are no copy-to-copy edges. Therefore the entire operator $Y=XP$ is already known from the lists:
$$
Y=\left(\frac{k}{m}-\frac{(k-1)r}{m^2}\right)J
 -\frac1m\sum_{j=1}^k D_j(H_j+I)D_j^{\mathsf T}.
$$
In particular $X$ preserves the known space. On its orthogonal complement the middle Moore equation reduces to $X^2+X=(K-1)I$, with roots $d,-d-1$. This complement has dimension $r^2$. On the known space the constant has eigenvalue $r$ and each centered coordinate block has trace $d-(m-1)=-r$. Hence the remaining trace is $(k-1)r=2dr$, and the multiplicity of $-d-1$ is
$$
r_-=\frac{d\,r(r-2)}{2d+1}.
$$
This also yields a direct integrality filter for saturated nesting: modulo $2d+1$, $32d\,r(r-2)\equiv15$. Therefore $2d+1$ must divide 15, leaving only $d=2,7$ in the nontrivial range. This is a trace obstruction for the stated nested grammar, not a replacement for the general Moore classification.

The residual projector is
$$
E_-=\frac{d(I-P)-X+Y}{2d+1}.
$$
Store the complete ordered $r$-contact lists of $r_-$ middle vertices in a set $S$ whose columns in $E_-$ are independent, together with the site indices of $S$. The data determines $(E_-)_{:,S}$. The matrix is a real orthogonal projector, so its principal block on $S$ is positive definite and
$$
E_-=(E_-)_{:,S}\big((E_-)_{S,S}\big)^{-1}(E_-)_{S,:}.
$$
Then $X=Y+d(I-P)-(2d+1)E_-$. A valid decoder must reject non-Boolean contacts and check the degree and full Moore equation; existence of input lists has not been proved.

| Nest | Middle residual dimension | $r_-$ | Explicit sidecar |
|---|---:|---:|---|
| Five pentagons in Hoffman–Singleton | 4 | 0 | no middle contact lists needed |
| Fifteen Hoffman–Singleton copies in degree 57 | 1,764 | 784 | 784 lists of length 42, plus their site indices |

The first row is verified on the actual Hoffman–Singleton graph: take the five pentagons on one shore; for middle coordinates $(j,y)$ the other shore sends the five symbols $y-ij$ to copies $i$. The displayed operator recovers exactly the five pentagrams. [Hafner's affine construction](https://doi.org/10.37236/1830). The second row is a lossless conditional codec: the 13 coordinate lists and those 784 middle lists determine every edge, for **32,928 stored middle contacts** rather than all $2,500\cdot42$ directed middle contacts. The chosen pivot indices are part of the description and need not carry any graph symmetry.

## 4. A different, shorter codec if a 13-rotation exists

This alternative does **not** require fifteen induced copies. It does require a semiregular order-13 automorphism. From [Ishida §7.3](https://arxiv.org/html/2606.29183v2#S7.SS3), exactly 30 of the 250 orbits are internally cyclic, five per unoriented step. The [earlier exact phase test](../moore_125_wilson_paired_cells_20261201/README.md) accepts the actual physical lift, not merely all row budgets. Number the 250 orbits by one binary digit and three base-five digits; this is an address choice, not a claim that the graph has a compatible split.

A lossless representation up to relabelling the within-orbit origins uses three integer lists:

1. **30 orbit IDs**, in six runs of five, for the six cyclic steps.
2. A sorted list of the occupied unordered orbit-pair IDs, with **two weight bits** per pair (weights 1 to 4).
3. The directed offsets on those pairs in the sorted order, with one offset normalized to zero and omitted on each pair of the lexicographically chosen spanning tree.

Here is the exact count for the last two lists. Let $n_i$ be the number of occupied off-diagonal pairs of weight $i$. Then
$$
\sum_i i n_i=7095,\qquad n_2+3n_3+6n_4=720.
$$
The first identity is degree minus the 60 internal orbit degrees, halved. The second sums nonzero unordered differences on the interfaces: 220 independent orbits have budget six apiece and 30 cyclic ones have four apiece, with every interface counted twice. Thus the support has size $6375+n_3+3n_4$. At a single independent orbit the contribution to $n_3+3n_4$ before halving is at most three; at a cyclic orbit at most one. So the support has between **6,375 and 6,720** entries. The quotient support is connected, and independent reindexing by a translation on each orbit can set one designated offset to zero on each tree edge, successively from the root. The tree is recovered from the support list. The resulting flattened phase list has exactly **6,846 residues mod 13**. No simultaneous cyclic action on the binary or quinary digits is used.

The two codecs isolate distinct open cases. The first retains the 15 named coordinate lists and a low-rank completion; the second retains a sparse phase list. Neither shape or list length substitutes for the actual overlap test. Run **node replay.js** for the finite-field grid, the Boolean bottleneck control, and the literal zero-sidecar reconstruction of Hoffman–Singleton.
