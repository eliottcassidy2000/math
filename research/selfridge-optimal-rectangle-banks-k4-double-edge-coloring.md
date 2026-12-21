# All optimal Selfridge rectangle banks are two edge colorings of K4
2026-12-21. Extends [Gauss's sharp fault/rectangle budgets](https://github.com/eliottcassidy2000/math/blob/22529b861cb85af45e4d0289865697a55bb033da/research/gauss-selfridge-alias-pool-rectangles-sharp-fault-budget.md) and [Euler's 1040 clean-bank census](https://github.com/eliottcassidy2000/math/blob/6639b76f66adc2d1a2667f1660db0465fc096698/research/euler-selfridge-rectangle-optimal-clean-bank-census.md). Exact finite classification of the named 29-alias board, not a Sierpinski minimality proof.

Let L={0,2,5,8}, R={1,3,4,7}, *=6. The 29 dark sets in the two-tail bank are unions of row-local signatures. On rows 0,2 the two signatures are L∪{*} and R; on row 1 they are L and R∪{*}; row3 has only R∪{*}. All these individual signatures occur as aliases (some repeated). This follows directly from the earlier dark-set replay, and can be checked without solving any query optimization.

For D=2e+s+1 in 1..4, every optimal fixed disjoint bank has 2D rectangles, each 2×2, each row appearing exactly D times. This is the one-row lower bound from Gauss. Conversely, any such bank with every rectangle hitting all the one-row signatures of its incident rows is already valid: every alias is a union of these signatures, and any one nonempty row gives D positive reports. Thus there are NO further multiro w alias conditions. The exact permitted column pairs are:
```
01,12: L × R
02,03,23: (L∪{*}) × R
13: L × (R∪{*})
```

## Two proper edge colorings with a single shared extra color

Encode each rectangle as an edge on the four named row vertices, with its two column labels on two independent color rails. The row multigraph G is D-regular, so its opposite multiplicities are
```
m01=m23=a, m02=m13=b, m03=m12=c, a+b+c=D.
```
Each rail is a proper edge coloring: at any row no color may recur. The ordinary four colors on each rail are disjoint. The special color * may occur on at most one left-rail edge (allowed only on 02,03,23, which are a triangle); at most one right-rail edge (only 13). If used on both rails, those two edges must be disjoint, so exactly row pairs 02 and 13.

Let E_q(G) be the number of proper q-colorings of distinctly labeled parallel edges of G. Let E_i=E_4(G-e_i) for one deleted edge of opposite-pair type i=a,b,c with nonzero multiplicity (zero otherwise). The color symmetry makes it independent of which edge in that pair was deleted. Write E=E_4(G). Then the number of unordered physical banks at that exact row profile is
```
N(a,b,c)= [E² + E(a E_a +2 b E_b + c E_c) + b² E_b²]/(a! b! c!)².
```
The four terms distinguish no *, left only, right only, and both. Division removes the arbitrary distinct labels assigned to parallel rectangles; the action is free because disjointness forbids duplicate physical rectangles.

For a general multigraph with opposite counts (x_i,y_i) i=1,2,3, a color class is a matching of size at most two, and only opposite pairs can share a color. Consequently colors allocated to different opposite-pair types are disjoint. For each overlap j_i from 0 to min(x_i,y_i), put U=Σ(x_i+y_i-j_i). Then
```
E_q(G)= Σ_(j_i, U<=q) q!/(q-U)! × Π_i x_i! y_i!/[j_i! (x_i-j_i)! (y_i-j_i)!].
```
The summation simply assigns shared colors, exclusive colors, and labels; it is a three-factor matching polynomial, not a search among phase masks.

## Exact counts at every feasible error distance
Summing N over a+b+c=D gives
```
D   rectangles   raw phases    optimal banks
1       2            8               1040
2       4           16              79632
3       6           24             387648
4       8           32              83520
```
For D=4, every ordinary coloring uses all four colors at every vertex; each color is one of the three perfect matchings. Hence E=4!a!b!c!. Deleting one edge leaves a uniquely repairable missing color (both uncovered endpoints must be missing the same color, since each class is a matching), so E_i=E for nonzero type. Consequently
```
N(a,b,c)=576*(5+b+b²), a+b+c=4.
```
The five possible b values have per-profile counts 2880,4032,6336,9792,14400 and multiplicities 5,4,3,2,1. This explains why the mixed even/odd shore has privileged freedom: it alone can simultaneously consume the special column on both rails. At lower distances the full color polynomial retains the unsaturated color slots.

## Arbitrary two equal color banks
For |L|=|R|=q and identical allowed row-edge palettes, D=q gives
```
N_q(a,b,c)=(q!)²(q+1+b+b²)
Total=(q!)² (q+1)(q+2)(q²+9q+6)/12.
```
Here the count is a theorem of the abstract colored K4 rectangle model, not a claim that all such boards arise from a prime-cover alias family. For D=1 the three row splits 01/23,02/13,03/12 have counts q³(q+1),q²(q+1)²,q³(q+1), total q²(q+1)(3q+1). More finely on 01/23 or03/12 the counts by zero, one, two shared column labels are q³(q-1),q²(2q-1),q². On 02/13 they are q²(q²-1),q²(2q+1),q². At q=4 these reproduce all of Euler's 192/112/16,240/144/16,192/112/16 values.

Related archive mechanisms: the [Moore six-pentad perfect-matching chart](https://github.com/eliottcassidy2000/math/blob/fff0c62271a8615b906eccbffd6b219712d6bcb7/research/moore-branch-holonomy-exceptional-six-name-dynkin-chart.md) assigns matching classes to geometric transport; here the underlying graph is a K4 multigraph and color classes are its three opposing pairs. [Balanced slab matching refresh](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-matching-refresh-and-lucas-parity.md) keeps named matched pairs, not their parity aggregate. [Catalan minimum-loss subsets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md) similarly exploits a full subset profile rather than a raw count. Here the strong alias row-union structure discharges the whole coverage test, leaving one precise shared-resource condition.
