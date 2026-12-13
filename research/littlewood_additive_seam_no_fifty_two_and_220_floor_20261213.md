# No 52-error half: the unrestricted 64-row bracket is 220–224

> **Superseded bracket.** The [follow-up anchored-groups proof](https://github.com/eliottcassidy2000/math/blob/3898b6f47885986a2c1e98fbb0c2fdb3612c9b90/research/littlewood_additive_seam_exact_64_by_anchored_groups_20261213.md) also excludes 54 on a half and determines the unrestricted 64-row minimum exactly: 224.

The [32-row optimum](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md) has 48 errors and the [first gap](https://github.com/eliottcassidy2000/math/blob/fc952d1120682428412f46c473c267088f8b1091/research/littlewood_additive_seam_first_even_gap_fifty_20261213.md) excludes 50. The next possible count, **52, is also impossible**, even without assuming that the good graph is eight-partite. The proof anchors a single good eight-clique and prices the rows that do not fit its single-bad-neighbor partition.

## An eight-clique and its almost-full groups

As usual lift row $x$ to $z_x=(x,h_x)$ in the hyperbolic quadratic space of dimension ten with $Q(x,h_x)=h_x(x)$ and polar form $P$. Good means $Q(z_x+z_y)=1$.

Suppose the 32-row error count $B$ is at most 52. The [previous clique calculation](https://github.com/eliottcassidy2000/math/blob/e86efc075bf0baf25fd99fe6b3d8b3d8bef7c111/05-knowledge/results/additive-seam-unrestricted-sharp-error-thirty-two-rows.md) rules out a good clique of size at least ten. If there is a good nine-clique, its 23 outside vertices need at least 19 bad edges among themselves by Turán. There must then be at least 13 outside vertices with just one bad neighbor in the nine-clique, since the crossing count is at least 46 minus that number. The singular-direction argument from the 32-row proof splits them into two types of at most nine each. Counts totaling at least 13 give product at least 36, and at most nine opposed pairs use the same anchor. The other opposed pairs are all bad. They already cost at least 27 outside errors on top of at least $46-18=28$ crossing errors, impossible. On the other hand there is a good eight-clique, since a $K_8$-free graph on 32 vertices has at least 58 missing edges by Turán.

Fix such a clique with representatives $c_0,\dots,c_7$. Write $t$ for the number of outside rows with at least two bad comparisons to this clique. There is no outside row with zero bad comparisons. The other outside rows belong to the group of their unique bad clique vertex. Include the representative itself in each group. Since two single-bad rows anchored at the same vertex cannot be good to each other (that would make a nine-clique), each group is a bad clique.

The first six nonzero clique differences from $c_0$ span a nondegenerate plus-type six-space: their polar Gram has zero diagonal and all other entries one, and the quadratic Gauss sum is $+8$. Each group displacement is singular and perpendicular to the full clique difference span, by the single-bad-neighbor argument. The residual four-space is hyperbolic; within each group, displacements are mutually perpendicular, so the group has at most four vertices. The 24 outside vertices have at least 24 bad edges among themselves by Turán (clique cap eight), and at least $24+t$ bad comparisons to the clique. Thus $t\le4$. Group sizes sum to $32-t$, so their total deficit from size four is $t$, and at least $f=8-t$ groups are full. Their within-group bad edges number at least $48-3t$.

## All full planes agree, and every exceptional row costs too much

Each full group is its representative plus all four vectors of a maximal totally singular plane in the residual four-space. Between two full groups with distinct planes there are at least four bad comparisons: the cross comparison is determined by the polar pairing of the two displacements, and a nonzero pairing on two binary two-spaces has at least four ones. If there are $F$ full groups and their planes were not all equal, at least $F-1$ pairs of groups would contribute this cost. Including at least $2t$ rogue-to-representative failures gives
\[
 B\ge 48-3t+4(F-1)+2t\ge76-5t\ge56,
\]
contradiction. All full groups therefore use a single plane $D$.

Write $w$ for the number of grouped vertices whose displacement is outside $D$. Each such vertex has exactly two bad comparisons to each full group, since a nonzero polar functional on $D$ takes value one twice, and $D$ is self-annihilating in the residual four-space. That counts at least $2Fw$ bad edges between groups. The remaining grouped vertices are aligned in the eight affine $D$-planes, with $t+w$ missing sites in all.

Now take an exceptional row $z$. The functional $P(z+c_i,\cdot)$ on $D$ is the same for all $i$, because all clique differences are orthogonal to $D$. If this functional is nonzero, $z$ is bad to two of the four sites in every complete $D$-plane, hence at least $16-t-w$ aligned sites. If it is zero, work in the six-dimensional quotient $D^\perp/D$, after translating $c_0$ to zero. In that quotient the eight representatives remain a good eight-clique. Every point has either one or five bad comparisons to the eight representatives, including a bad self-comparison if it equals one. To see the count, pair the point with the first six nonzero clique differences. If these six polar bits have weight $j$, its coefficients in the basis have weight $j$ for even $j$, and $6-j$ for odd $j$, since the inverse Gram is the same matrix. The seventh difference projects to the sum of the first six. Evaluating the resulting quadratic on the point and its sums with the eight representatives gives the bad counts $1,5,5,5,5,1,1$ for $j=0,\dots,6$. An exceptional row has at least two bad representatives, so it has five and is bad to at least $20-t-w$ aligned sites. In particular either case costs at least $16-t-w$.

Counting the disjoint categories of edges,
\[
 B\ge 48-3t+2Fw+t(16-t-w)
   =48+13t-t^2+(2F-t)w .
\]
For $1\le t\le4$ this exceeds 52, since $F\ge8-t$. Hence $t=0$, and the eight full common-plane groups give exactly 48. This excludes 52.

## The 64-row consequence and the endpoint signature

All affine five-flat error counts are even, so every nonoptimal half now costs at least **54**. At 64 rows, an [optimal half forces 224](https://github.com/eliottcassidy2000/math/blob/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718/research/additive_seam_rigid_hyperplane_cross_cost.md). Otherwise the 126 half counts give $31B\ge126\cdot54$, that is $B\ge220$. The known pullback gives 224, so only 220, 222 and 224 remain. Averaging six-flats gives $220/2016=55/504$ as a uniform error-density floor in higher dimensions.

There is an exact signature if $B=220$. In the [divisible-code construction](https://github.com/eliottcassidy2000/math/blob/fc952d1120682428412f46c473c267088f8b1091/research/littlewood_additive_seam_first_even_gap_fifty_20261213.md), use floor 54 rather than 52: the number of excess columns is $(31\cdot220-126\cdot54)/2=8$. A length-eight 16-divisible code with no zero columns is impossible, so the directional parity functional $s$ is nonzero. Adding eight copies of its column yields length 16; its nonzero codewords must all be the all-one word. All eight original columns are therefore copies of that same normal. Thus every hyperplane not parallel to $s^\perp$ has exactly 54 errors. The two halves of that one exceptional direction have 124 between them. Moreover Walsh inversion gives four failed pairs in each nonzero direction in $s^\perp$ and three in every direction outside it. This characterizes a necessary pattern, not its realizability.
