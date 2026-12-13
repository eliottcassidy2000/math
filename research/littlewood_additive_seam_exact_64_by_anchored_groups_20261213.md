# The unrestricted 64-row additive seam needs exactly 224 repairs

**Theorem.** Every assignment of linear covectors to the 64 binary addresses has at least **224** failed comparisons under the additive edge address $x+y$. The three-bit pullback attains 224. The key is a new gap on 32 rows: there are **no configurations with 50, 52 or 54 errors**. Any 64-row board at the minimum must therefore have an optimal 32-row affine hyperplane. In larger dimensions averaging gives the unrestricted density lower bound $224/\binom{64}{2}=1/9$; it need not be sharp there.

Use the [32-row minimum and optimal-mask classification](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md) and [the optimal-half cross-cost theorem](https://github.com/eliottcassidy2000/math/blob/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718/research/additive_seam_rigid_hyperplane_cross_cost.md). Neither assumes that the original row maps are quadratic.

## A near-optimal half has good clique number eight

In the 32-row half, lift every address $x$ to $z_x=(x,h_x)$ in the ten-dimensional hyperbolic quadratic space with $Q(x,h)=h(x)$ and polar form $P$. A comparison is good exactly when $Q(z_x+z_y)=1$. Assume its bad count $B$ is at most 54.

The 32-row proof rules out good cliques of size 11 and shows a 10-clique costs at least 58 bad edges. If there is a good nine-clique, let $k$ count the 23 outsiders with exactly one bad neighbor in it. The crossing cost is at least $46-k$, and the 23 outsiders require at least 19 bad edges by Turán. Thus $k\ge11$. The hyperbolic-plane complement of the good nine-clique gives two types of single-bad-neighbor rows, each type containing at most nine. Opposed types are bad to one another unless their bad anchors are the same; the formula is the polar pairing of the two singular directions of the complement. If $k\ge12$, with types of sizes $a\ge b$ the cost of opposed bad pairs is at least $b(a-1)\ge8(k-9)$. The inequality follows by moving units towards the larger type up to its maximum nine, which cannot increase $b(a-1)$. Adding the crossing cost gives at least $46-k+8(k-9)\ge58$. If $k=11$, equality in the bound $35+19=54$ would force the outside good graph to attain its Turán maximum. The bad graph outside is then a disjoint union of five triples and four pairs and has degree at most two. But a vertex in the smaller type has at least five bad neighbors in the larger type (of size at least six), impossible. Thus no nine-clique occurs. Turán with seven parts would require at least 58 bad edges, so a good eight-clique exists.

## Attach the single-bad rows to a fixed eight-clique

Fix representatives $c_0,\ldots,c_7$ of a good eight-clique. Every outside row has a bad representative; there cannot be zero. Attach each single-bad row to its unique bad representative, keeping that representative in the group. Let $t$ be the number of exceptional rows with two or more bad representatives. The 24 outside rows have at least 24 internal errors by Turán, and crossing uses at least $24+t$. Hence $t\le6$.

Within each group every comparison is bad, since a good comparison between two single-bad rows anchored to the same representative would make a good nine-clique together with the other seven representatives. A displacement from its representative is singular and perpendicular to all clique differences. Six differences from $c_0$ span a nondegenerate plus-type six-space $V_0$: their polar Gram has all off-diagonal entries one, and the quadratic Gauss sum on this basis is $+8$. Its orthogonal complement $W$ is a hyperbolic four-space. The displacements of a group span a totally singular space in $W$, so the group has at most four rows.

The group sizes sum to $32-t$. Thus their deficits from four sum to $t$, within-group bad edges number at least $48-3t$, and the number $F$ of full groups is at least $8-t$. Each full group is its representative plus a singular two-plane $D_i\subset W$. If two full planes differ, their polar pairing is nonzero (each is self-annihilating in $W$); a cross bad comparison is precisely a pairing of value one on their displacements. So each pair of differing full planes costs at least four cross-errors.

A calculation used twice below is this. If the $W$-components of a row and of the clique representatives all lie in a common totally singular line (or give zero contribution to their quadratic differences), then the row has **one or five** bad representatives. Indeed it is enough to compute in $V_0$, after translating $c_0$ to zero. The first six differences give the basis, and the seventh projects to their sum, as its six polar pairings are all one. If a tested point's six polar bits have weight $j$, its basis coefficients have weight $j$ at even $j$ and $6-j$ at odd $j$ (the polar Gram is its own inverse). Evaluating $Q$ gives bad counts $1,5,5,5,5,1,1$ for $j=0,\ldots,6$.

## The full planes coincide

If full planes differ, comparisons between full groups alone spend at least $4(F-1)$ bad edges. Each exceptional row spends at least **three** bad edges to the grouped rows. It already has at least two bad representatives. If it has a nonzero polar functional on some full plane (relative to the corresponding representative), exactly two of that group's rows are bad, including at least one non-representative. Otherwise its component in $W$, after translating by $c_0$, belongs to every full plane, since they are self-annihilating and all clique differences are perpendicular to them. The $W$-components of the clique differences also lie in every full plane. Two distinct full planes have at most a singular line in common. Hence the six-space calculation applies; the exceptional row has five bad representatives, not one.

Thus differing full planes imply
\[
 B\ge (48-3t)+4(F-1)+3t=48+4(F-1).
\]
If $F\ge3$, this gives at least 56. The only remaining possibility is $F=2,\ t=6$. In that case all six nonfull groups have size three and their two nonzero displacements each span a singular two-plane. Such a plane cannot be perpendicular to both distinct full planes, so at least one of its two displacement vectors gives two further bad edges to a full group. Those edges are disjoint from the counted categories for the six groups. This yields at least $48+4+12=64$, again impossible. All full groups share one plane $D$.

## No exceptional rows remain

Write $w$ for the number of grouped vertices with displacements outside $D$. Each such vertex has two bad comparisons to each full group, for at least $2Fw$ cross-group errors. The aligned portion of the groups is a subset of the eight $D$-cosets $c_i+D$, with $t+w$ missing sites counted across them.

For an exceptional row $z$, its functional $P(z+c_i,\cdot)|_D$ is independent of $i$. If nonzero, each complete $D$-coset would cost exactly two bad comparisons, implying at least $16-t-w$ errors to the aligned portion. If zero, $z$ and the clique representatives after translation lie in $D^\perp$. On quotienting by $D$, the six-space calculation shows it has five bad representatives (not one), so the complete cosets would cost twenty and there are at least $20-t-w$ aligned errors. Summing disjoint edge categories gives
\[
 B\ge48+13t-t^2+(2F-t)w.
\]
If $1\le t\le5$, then $2F-t\ge16-3t\ge1$ and the bound is already at least 60. If $t=6,F\ge3$, the coefficient is nonnegative and the bound at least 90. If $t=6,F=2$, all six non-full groups have size three and $w\le12$, so the bound is at least $90-24=66$. Every positive $t$ is impossible. With $t=0$ all eight groups are full and have the same $D$, so there are exactly 48 errors. This proves the claimed local gap.

## Return to 64

Parity makes each affine half's error count even. If a 64-row board has an optimal 32-row half, the cross-cost theorem gives at least $48+128+48=224$. Otherwise every 32-row affine half has at least 56 errors by the local gap. There are 126 halves and each edge lies in 31, so $31B\ge126\cdot56$, giving $B>224$. The known three-bit pullback supplies exactly 224. This settles the asked finite unrestricted bracket, not the additive seam in every dimension and not any prime-side inequality.
