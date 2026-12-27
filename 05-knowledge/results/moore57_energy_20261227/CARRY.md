# When the binary carry is another tournament

**PROVED with finite local tables.** The carry $R$ has two different behaviors.

* If the maximum packing is unique, has size $d\ge3$, and there are fewer than $d+8$ packings of size $d-1$, **no tournament of any order** realizes $R(Z)$. This excludes every product of three or more disjoint triangle components.
* On the [two children of the same Fermat-height parent](../moore57_projection_20261227/RESISTANCE.md), the carry is physical. At $H=2^k+1$, $k\ge7$, the original parent has the right scalar and the wrong polynomial. The minimum number of arc reversals on the child vertex set to implement $R$ is **two** on the lower child and **three** on the upper child, except that the upper cost is two at $k=7$.

## The information lost at 2

Let $Z=1+\sum c_jz^j$ count unordered packings of vertex-disjoint directed odd cycles of length at least three, up to rotation of each cycle. By [THM-4940, packing counts in every base](../../../01-canon/theorems/THM-4940-odd-cycle-packing-counts-in-every-base.md), $H=Z(2)$ counts Hamiltonian paths. Ordinal sums multiply $Z$. Adding a triangle component therefore realizes $M(Z)=(1+z)Z$ and triples $H$.

Write $c_1=2q+\epsilon$ with $\epsilon=0,1$. Then
$$
 R(Z)=1+(q+c_2)z+c_3z^2+\cdots,\qquad R(Z)(2)=(H+1)/2-\epsilon.
$$
For $W=1+az+bz^2+\cdots$, all formal nonnegative integer preimages are
$$
 Z=1+(2q+\epsilon)z+(a-q)z^2+bz^3+\cdots,\qquad 0\le q\le a .
$$
The parity bit selects $2W(2)-1$ or $2W(2)+1$. The split $q$ is a separate choice. Even the order of operations retains this information:
$$
 R(MZ)-M(RZ)=(2q+2\epsilon-1)z-qz^2 .
$$
At 2 the discrepancy is $4\epsilon-2$. At 4 it also depends on $q$. The formal arrow $1+3z\mapsto(1+z)(1+3z)$ sends 7 to 21 at 2, but [both endpoints are excluded](../exclusion_7_21_20261103/PROOF.md).

For any proposed output $W$ with linear coefficient $a$, there is a finite decision test. Remove all singleton strong components, which affect no cycle. Each remaining vertex lies on a directed triangle, by taking a shortest cycle through it. At most $3a$ vertices remain. Enumerate tournaments up to that order and compare packings (use the one-vertex tournament for $W=1$). This also decides each of the $2(a+1)$ formal inverse choices separately. The next results avoid that growing enumeration in two cases.

## Exact classification of the monic quadratics

Write $W=1+(2+s)z+z^2$. **It is physical exactly when**
$$
 s\in\{0,4,7,9,10,11,12,14,17,18,45\}
 \ \cup\
 \{9\cdot2^r,\ 18\cdot2^r-1,\ 27\cdot2^r-3:r\ge0\}.
$$

More generally suppose $c_d=1$ at degree $d$. The unique maximum packing consists of triangles, since a longer cycle can be replaced by a triangle on a subset of its vertices. Call them blocks. The other vertices form a transitive order. Each block sees any one outsider in that order uniformly, since a mixed contact creates a triangle replacing the block. Each block has a cut in the order, since a triangle using two outsiders would also replace it.

For $d=2$ only the $m$ singletons between the two cuts matter. Write $A\to\text{singletons}\to B$. At $m=0$ the 512 possible cross orientations give exactly the ten finite values above other than 45. At $m=1$ the only successful cross patterns are a star of zero to three backward arcs sharing an endpoint, or all nine backward arcs. The latter gives 45 and fails already at $m=2$. These are [exact tables](check_carry.out). The exclusions persist by restricting to a single intermediate vertex or two. Conversely, for a star every additional cycle uses a backward arc and hence the common endpoint. It meets both blocks, so the original pair stays unique.

With $b=0,1,2,3$ backward arcs the star starts with $s=0,4,7,9$ respectively. With any nonempty chosen subset of intermediate vertices a crossing cycle uses one backward arc, the chosen vertices in order and a path of one to three vertices in each end block. The fixed endpoint determines each such path uniquely at each length. The nine length pairs give five choices for an odd subset size and four for an even one. Thus each backward arc adds $9\cdot2^{m-1}-4$ when $m\ge1$, proving the list.

## Why the top two layers block the carry

For $d\ge3$ put
$$
 s=c_{d-1}-d,\qquad L=c_{d-2}-\binom d2-s(d-2).
$$
An extra cycle means any cycle other than one of the chosen block triangles. For a nonempty packing of $e$ extra cycles, let $r$ count the blocks met. Its contribution including all untouched block choices is $z^e(1+z)^{d-r}$. Uniqueness gives $r\ge e+1$, so $s$ counts exactly the extra packings with $r=e+1$.

**Small excess.** If $s\le8$, then $s\in\{0,4,7,8\}$. Each nonuniform block pair contributes at least four by the quadratic table. Up to eight, one pair can contribute only four (one reversed edge) or seven (two reversals sharing an endpoint), measured from its majority direction. Hence there are at most two reversed edges in total.

Contract the blocks and take majority directions. The resulting tournament is transitive. Indeed a directed triangle of blocks would give three disjoint mixed triangles replacing the blocks. Match three positions by random independent bijections into the blocks. Each exceptional edge interferes with probability $1/3$, so an avoiding choice exists. A majority triangle on two blocks and a singleton would already give at least $7\cdot5$ extra cycles meeting exactly two blocks, by the preceding path count. Other triangles were excluded by uniqueness. No singleton can lie strictly between the ends of a reversed edge in this order, because even one such vertex adds five to an existing excess of at least four.

With only one nonuniform pair every extra cycle uses the common endpoint. With two nonuniform pairs the two single reversals already contribute eight. If their pairs share a block they must use the same vertex there. Otherwise take a crossing triangle per reversal using only its endpoint in the shared block and two vertices in its private block. The disjoint pair adds another unit to $s$. This proves the stated small-excess list.

**Next coefficient.** At $s=4,7$ let $b=1,2$ respectively and let $t$ count intervening blocks. Then $L=42bt$. In fact all extra packings are single cycles. To touch exactly one additional block, choose a nonempty path in it (three choices per length), and paths with the two prescribed endpoints in the old blocks. The number with odd total length is
$$
 (9\cdot9-(-1)^2(-3))/2=42
$$
per reversal and intervening block. More generally the number of extra cycles is
$$
 c_1-d=s+b\left[(9\cdot10^t-(-2)^t)/2-4\right].
$$
Here each intermediate block permits the empty path or nine nonempty paths, with even-minus-odd sum $-2$. The subtraction removes the four formal length pairs without intermediate visits before restoring the actual pair count $s$.

At $s=8$ one has
$$
 L\bmod42\ \in\ \{18,37,16,22,6\}.
$$
To see this, retain just the three or four endpoint blocks of the two reversals. Each of the eight extra packings of excess one is a single cycle on a pair. Thus $L$ counts extra packings of excess two. Two disjoint extra cycles require both reversals on four distinct blocks, so they contribute here only inside the retained set. A single cycle meeting three blocks and using an outside block can use just one reversal. Each eligible outside block adds 42 as above. On three retained blocks the possible reversal pairs in order are $(01,12),(01,02),(02,12)$ with the shared endpoint fixed. On four they are $(01,23),(02,13),(03,12)$. Rotations of the triangles make the particular endpoints immaterial. The [six direct counts](check_carry.out) give $L=18,37,37,16,190,174$.

**Apply $R$.** Suppose $s<8$. At $d\ge4$ the new degree is $d-1$ and the new excess is $s+1$. This rules out 0 and 4 immediately. For $s=7$ the target has excess eight. At $d\ge5$ the new $L$ is $L+s+2\equiv9\bmod42$, impossible. At $d=4$ add $\lfloor c_1/2\rfloor$ to that expression. The cases $t=0,1,2$ give residues $14,14,38$, all impossible. Finally at $d=3$ the possible quadratic target excesses are $2$ from $s=0$, $8,29$ from $s=4$, and $13,55$ from $s=7$. None is on the exact quadratic list.

In particular $R((1+z)^k)$ is physical precisely for $k=0,1,2$. At two the target $1+2z$ is the strong four-vertex tournament. At three and four the scalar targets are 13 and 41, both attained, even though the requested polynomials fail. This separates the carry from the existence of the numerical parent.

## Physical carry on the Fermat family

Use the [common parent and contacts](../moore57_projection_20261227/RESISTANCE.md) with $m=k-4\ge3$, $t=2^{m-1}$. Its five exterior vertices keep labels $0,\ldots,4$. Label the added head 5 and the transitive chain $6,\ldots,m+5$. Choose the head to lose to the whole chain and beat exterior mask 27 or 1 respectively. The lower child's other insertions are isomorphic. In order, the parent and the two children have
$$
 Z_0=1+14tz+tz^2,\quad Z_-=1+28tz+2tz^2,\quad
 Z_+=1+(28t+1)z+2tz^2 .
$$
These identities need only widths 1 and 2. The chain has one external inneighbor, so each packing uses it in at most one run. Subsets of odd and nonempty even size have multiplicities $t,t-1$. Every coefficient is affine in $t$.

Both children carry to $1+16tz$. Its height is $2^k+1$, yet it cannot fit in the parent's $k+1$ vertices. Only one nontrivial strong component is possible. With a vertex on every cycle, deleting it leaves an ordered chain of width $w\le k$. Summing the [one-apex inversion bound](../../../research/chan-pak-one-apex-all-modulus-buffered-bit-compiler.md) over every pair gives at most $2^w-1$ paths. Without such a vertex the [all-order intercyclic classification](../session336_overlap_inverse_and_intercyclic_20261114/INTERCYCLIC_CLASSIFICATION.md) gives at orders $n\ge6$ only $1+3\cdot2^{n-3}$ or $9\cdot2^{n-4}-3$. The first cannot match and the second would force $n=6,k=5$ by the valuation of $2^k+4$. Smaller orders have at most $5!$ paths. Thus the minimum order is exactly the child's $k+2$ once we give the following constructions.

| Input | Arc pairs to reverse for $R$ | Minimum cost |
|---|---|---:|
| Lower | $(0,2),(1,3)$ | 2 |
| Upper, $k=7$ | $(0,1),(1,4)$ | 2 |
| Upper, $k\ge8$ | $(0,1),(1,2),(1,3)$ | 3 |

**Optimality over all contacts.** The [checker](check_carry.py) enumerates all cheaper exterior-only edits and the three recipes. The same two-width interpolation applies after any exterior edits. For cheaper mixed edits at most two arcs change. With no exterior edit one untouched chain vertex and the exterior still contain two disjoint triangles. Only contacts with the exterior matter in choosing this vertex, so $m\ge3$ suffices.

It remains to test the upper board with one exterior edit and one other edit. If the changed exterior together with one chain site still has disjoint triangles, discard the case. The four surviving exterior edits each leave a triangle wholly outside the chain. An adjacent internal reversal merely reorders the chain, while a longer internal reversal creates a disjoint triangle. Thus the remaining edit is one contact at a distinguished chain site with $a,b$ sites before and after.

Classify each of $a,b$ as 0, 1 or at least 2. Two disjoint cycles exist exactly when there are two disjoint triangles. Each triangle uses at most one vertex from either uniform transitive run, so it suffices to test the smallest lengths in each class. If the test finds no disjoint pair, any cycle uses each run at most once. Two separated visits would give two disjoint cycles by closing each intervening excursion with its own run vertex. Consequently the cycle count is affine in each $2^a,2^b$ separately. Subtract the target $16t$ and write the difference in the basis
$$
 1,\ X-1,\ Y-1,\ (X-1)(Y-1),
$$
where $X=2^{a-2}$ for a variable length and 1 otherwise, and likewise for $Y$. The [finite coefficient list](check_carry.out) has a nonzero constant in every case and all other coefficients of its weak sign. No zero is possible.

Run **python3 -B check_carry.py**. All searches are on the stated small boards. The reduction in length and the packing argument are what give the all-order conclusions. These results leave general Chan–Pak realization open.
