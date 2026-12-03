# Prescribing a cubic start while keeping the actual tournament switch

Write $H(T)$ for the ordinary number of directed Hamiltonian paths, $c(T)$ for the number of cyclic triples, and $W_M(T)=\sum_{v\in M}f(d^+(v))$, where $f(d)=\binom{d+2}{3}$. Write $W$ when all sites are marked. An ordinal sum $A\to B$ directs every cross arc from $A$ to $B$.

## The same four flips at every marked start from 6319

**PROVED with finite-exact integer certificates.** For every integer $t\ge6319$, a tournament with a fixed mark set admits four arc reversals taking $W_M=t$ to $t+1$ with exactly 79 cyclic triangles at both endpoints. The same four core arcs always move. Both ordinary Hamiltonian counts equal those of the original 14-site pair. For every $t\ge5{,}561{,}674$ there is likewise one starting tournament and mark set permitting **all 256** gains from 0 to 255 on the original 63-site board, retaining its 5,472 triangles and each corresponding ordinary count.

The ingredients are the four-mark unit cube with degrees $(4,6,6,6)\to(5,5,5,7)$ and the 63-site bank with $W=496{,}395$ at state zero. Their moves preserve the marked sums of degrees and of squared degrees. [Four-mark cube](../grh_triangle_invisible_score_compiler_20261203/README.md) · [63-site bank](../grh_shared_reservoir_products_20261203/README.md)

Append a transitive suffix of length $m$ to the core. Every core degree rises by $m$. Since $f(d+m)-f(d)$ is quadratic in $d$, the difference between any two core readings survives. Every spanning path traverses the core first and then follows the unique suffix order. No cyclic triple crosses the join. Choosing the suffix marks programs the new start as
$$
 A(m)+u,\qquad A(m)=\sum_{v\in M} f(d_v+m),\qquad
 u\in U_m=\Big\{\sum_{d\in J}f(d):J\subseteq\{0,\ldots,m-1\}\Big\}.
$$
The mark choice stays fixed for every gain from that starting board. Endpoint factors measured on induced inputs also survive. A whole-board end count at an old vertex can change on appending a sink.

Put $L(m)=\binom{m+2}{4}$, the sum of all suffix weights. At $m=15$, the exact subset recurrence $U_{m+1}=U_m\cup(f(m)+U_m)$ covers $[559,1821]$ and omits 558. For every $m\ge15$ it covers $[559,L(m)-559]$. Indeed $L(m)-1117\ge f(m)$ starting at 15, so the two copies overlap or touch. The inequality persists because $L(m+1)-L(m)=f(m)\ge f(m+1)-f(m)$.

The protected intervals for adjacent suffix lengths touch when $L(m)-1117\ge A(m+1)-A(m)$. The difference of the two sides is a degree-four polynomial. At $m=15$ its forward differences of orders zero through four are $(294,590,132,17,1)$ for the four marks. For the 63-site core at $m=47$ they are $(6735,13384,1113,49,1)$. Nonnegative Newton coefficients prove each inequality on its full tail. The resulting starting thresholds $A(m)+559$ are 7,202 and 5,561,674. Taking the exact union of the finitely many $A(j)+U_j$ reaching below those bounds improves the first threshold to 6,319. The respective predecessors 6,318 and 5,561,673 are missing from these precise suffix constructions. Core size plus suffix length can be $O(t^{1/4})$ by taking the first protected upper endpoint reaching $t$. This exponent is optimal since $W_M=O(|T|^4)$.

The same argument gives a cofinite marked start set for any fixed nonempty marked core and any family of edits preserving its first two marked degree moments. The quartic suffix capacity eventually dominates the quadratic gap $A(m+1)-A(m)$. In particular, any attained $H$ can accompany **every sufficiently large** marked score even if no arc is edited. The suffix permits additional positive tetrahedral summands. A fixed five-row Pollock implication would require another argument.

**The five-row restriction.** Mark exactly one positive suffix site of degree $d$, with $1\le d<m$, on the 14-site construction. Its starts are $f(m+4)+3f(m+6)+f(d)$. In the inherited translated four-index theorem this is exactly the $a=b=1$ case with $t=m+7$ and spare index $s=d+1$. Thus for each fixed modulus and target residue these same four arc flips realize starts in that residue within $O_M(N^{4/9})$ below every sufficiently large $N$. The first cubic inversion has $m\asymp N^{1/3}$ and the second has $d=O_M(N^{2/9})$, so the physical suffix constraint $d<m$ holds eventually. Yet the entire five-row family gives only $O(X^{2/3})$ distinct starts through $X$, by counting pairs $(m,d)$. Local coverage and a sparse global starting set therefore coexist with constant physical arc support and 79 cyclic triples. [Prior local theorem, cubic approximation, and density obstruction](../pollock_prescribed_starting_height_20261201/README.md)

## What ordinary height 63 forces on the all-vertex score

**PROVED.** For an $n$-site tournament put $D=\binom{n+2}{4}-W$. If $n\ge3$ and $U$ counts four-site subsets with no source, then
$$
 D=2c+U,\qquad 2c\le D\le(n-1)c,\qquad H\ge 1+2c.
$$
Indeed $f(d)=\binom d3+2\binom d2+d$. Summing the first binomial counts four-sets with a source, and summing the second counts transitive triples. Every four-set with no source contains a cyclic triple, each of which lies in $n-3$ four-sets. A single triangle before or after a transitive chain attains respectively the upper and lower bounds. The last inequality follows by retaining the empty collection and each singleton triangle in the odd-cycle formula. [THM-002, odd-cycle formula](../../../01-canon/theorems/THM-002-ocf.md)

Adding an upstream singleton leaves $D$ fixed. Adding a downstream singleton adds $c$ to $D$, since each old cyclic triple now lies above a sink in one new four-set with no source. More generally, let $K$ consist of the nonsingleton strong components of $T$ in order. The extra deficit from inserting singleton components in gap $i$ is $t_i c_i$, where $t_i$ counts the inserted vertices there and $c_i$ counts cyclic triples in the prefix of $K$ preceding that gap. A four-set involving a new singleton and contributing to $U$ must consist of that singleton below three vertices forming one cyclic triple. Thus $D(T)=D(K)+\sum_i t_i c_i$, with $\sum_i t_i=n-|K|$. Every such composition occurs and preserves the ordinary height.

For odd prime heights, and for attained $7p$ with $p$ prime, multiplication of $H$ along components allows just one nonsingleton strong component because height 7 is forbidden. At $H=63$, all nontrivial two-factor splits require 7 or 21. Thus for each such attainable height the entire joint spectrum is a finite union of bounded arithmetic progressions
$$
 D(K)+c(K)s,\qquad 0\le s\le n-|K|
$$
over its strong cores. Busch's increasing minimum bounds their orders for each prescribed height. [THM-1370, 7 and 21 omitted](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [THM-4744, strong floors and inventories](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)

**FINITE-EXACT, complete in these three heights.** The 6,404 strong classes of orders 3 through 8 give the following cores. Each displayed deficit comes from one class. The minimum at order 9 is 75 and increases thereafter.

| $H$ | Core order | $c$ | Core deficits |
|---:|---:|---:|---|
| 5 | 4 | 2 | 5 |
| 35 | 7 | 6 | 23, 25 |
| 63 | 8 | 8 | 34, 38 |

Thus **at ordinary height 63 the possible cubic scores at order $n\ge8$ are exactly**
$$
 W=\binom{n+2}{4}-34-4j,\qquad 0\le j\le 2n-15 .
$$
The two step-eight core progressions interlace. Heights 5 and 35 have an identical order and absolute cubic score for the first time at $n=13$, and at every order thereafter. Deficit 23 witnesses this: nine downstream singletons on the height-five core, zero on the first height-35 core, and upstream padding for the rest. For $n\le12$, the height-five maximum deficit is at most 21. The odd deficits at heights 5 and 35 separate both from height 63 at every common order.

**PROVED.** For fixed attainable $h>1$, the number of distinct all-vertex scores $W\le X$ over tournaments with $H=h$ is $\Theta_h(\sqrt X)$. The bound on $D$ confines each order to $O_h(n)$ possible scores near $\binom{n+2}{4}$, so $n=O_h(X^{1/4})$. For a lower bound take a realization of $h$ and sandwich it between chains. Its positive $c$ yields one distinct score for each possible downstream chain length. These intervals for successive orders are eventually disjoint because their widths are $O_h(n)$ and the quartic baselines are separated by $\Theta(n^3)$. For $h=1$ all tournaments are transitive, giving $\Theta(X^{1/4})$. At $h=63$ the explicit formula sharpens the asymptotic to $\sqrt{24X}+O(X^{1/4})$ by summing $2n-14$ readings per order. Thus each prescribed ordinary height is compatible with a density-zero subset of the absolute all-site scores.

## Prescribing the all-vertex start with the fixed 63-site arcs

**PROVED with finite-exact integer coefficients.** Every integer $t\ge352{,}809{,}544{,}783{,}173{,}121{,}974$ occurs as an all-vertex score on a tournament permitting every gain from 0 to 255 on the same 63-site core, at fixed triangle count for that starting board. This sufficient bound comes from the following construction, which lets the ordinary Hamiltonian heights vary.

Place a base-$B$ reservoir bank upstream of the fixed 63-site bank for $B\ge4$. Set both initially to zero. Its absolute all-site score is $F(B)=496395+\sum_{v\in T_B}f(63+d_v)$. The upstream bank then programs every start from $F(B)$ to $F(B)+B^4-1$, because its degree shift by 63 preserves all gains. Once its state is chosen, operating the downstream board realizes any requested gain on the original arcs. For each fixed $B$ the triangle count is constant on the entire two-bank family. The ordinary heights multiply in the ordinal sum.

Here $F(B)$ has degree at most four. In each of four types the mark degrees are affine in $B$ and the group index, over $B-1$ groups. All but the first transit use one affine degree formula in $B$ and their index. Calibrator $j$ beats $(B-1)\#\{w\le j\}$ marks, where the thresholds $w$ form the multiset of the four lists $(0,1+r+t,2+r,3+t)$ from the reservoir construction. Their distinct values come from $0,3,4,B+2,B+3,2B+1$, with fixed order. The remaining calibrator wins equal $2B+2-j$. Sums of cubics over these finitely many affine ranges have degree at most four, so five evaluations determine the polynomial. Its forward differences at $B=4$ are $(9961974,7313241,3332569,875381,101809)$. For $Q(B)=B^4-F(B+1)+F(B)$ the forward differences at $B=16979$ are $(211296841965,4898829402050,1730761646,305723,24)$, all positive. The windows therefore overlap or touch forever, beginning at the displayed $F(16979)$.

## Replay

Run **python3 -B switches_check.py --cores** in this directory with nauty's gentourng on the path. The finite spectrum check uses endpoint subset recurrences directly on every strong representative at orders three through eight. Omitting the optional cores flag runs the two cofinite-start certificates alone. [Checker](switches_check.py)
