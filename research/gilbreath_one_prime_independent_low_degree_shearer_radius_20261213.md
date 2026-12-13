# A sharp one-prime radius when low-degree residues are independent

This extends [Erdős’s uniform physical-degree Shearer disk](https://github.com/eliottcassidy2000/math/blob/8e7b2a37eecb977cdadf64988f282c1d9571ff43/research/gilbreath_one_prime_switch_sharp_shearer_disk_20261213.md) using two message types. It uses the elementary deletion-ratio form of the [Scott–Sokal/Shearer framework](https://arxiv.org/abs/cond-mat/0309352). Here d(v) is the number of physical switches incident with an unmarked residue, including multiplicity and edges to already-hit residues; the unmarked dependency graph is simple.

Partition the unmarked residues into A and B, with A independent, physical degrees at least a in A and b in B, where 2≤a≤b and (a,b)≠(2,2). **Edges within B are allowed.** Put C=(a−1)(b−1). There is a unique pair r,s>0 satisfying
`rs=1/C,   2^a r(1+r)^(b−2)=2^b s(1+s)^(a−2)`.
Write x=r/(1+r), y=s/(1+s), and
`R=2^a x(1−y)^(a−1)=2^b y(1−x)^(b−1)`.
Then the vacancy polynomial Z(z)=E[(1−z)^V] has no zero for |z|≤R, and R is the sharp uniform radius for this graph class. In particular, **degree-two residues are permitted if they form an independent set**: a=2,b=3 gives R≈1.035058527. For (2,4), (3,3), (3,4) the radii are respectively about 1.094128603, 1.185185185, 1.361978562. Thus even the first mixed case has a geometric tail at z=1, although a minimum-degree-two bound alone has no margin.

## Complex lower bound

On s=1/(Cr), the left equality expression strictly increases and the right strictly decreases. At r=s, their log ratio has the sign of (a−b)log(2/(1+r)), so r≥s. At r=1 the left exceeds the right: after canceling 2^b the comparison is 2^(a−2) against s(1+s)^(a−2), with s≤1/2. Interchanging the sides gives s<1 as well. Thus 0<y≤x<1/2 and x+y<1.

For any induced unmarked subgraph use Erdős’s deletion ratios: the root ratio for an original vertex v of weight z·2^(−d(v)) is that weight times inverse factors 1/(1−ratio) for each unmarked neighbor, on smaller subgraphs with at least the edge back to v deleted. Inductively bound depleted A-messages by x and depleted B-messages by y. At A all children are B. If the number of remaining neighbors is at most d−1, the bound is |z|·2^(−d)(1−y)^(−(d−1))≤x: equality calibrates at d=a and the expression decreases with d because y<1/2. At B every child is bounded by x, including B-children, so the same argument gives y. An undepleted root is then bounded by x/(1−y) or y/(1−x), both strictly below 1. The deletion factors are nonzero, so the partition function is nonzero. For (2,3), even the rational trial messages x=2/5, y=7/20 certify R≥126/125>1 by the same argument.

## Sharpness via alternating trees

Use a tree with (a−1) children at an A vertex and (b−1) at a B vertex, alternating types, and add distinct marked leaves until every physical degree is exactly a or b. For positive z=t, its depth messages are the monotone iterates of `(t·2^(−a)/(1−y)^(a−1), t·2^(−b)/(1−x)^(b−1))` starting at (0,0), before a message reaches one.

The maximum t allowing a fixed point in (0,1)² is R. To see it, write the odds variables r,s as above. Along the fixed-point equality the positive variable s is a strictly increasing function of r, and ranges from zero to infinity. The corresponding t(r)=2^a·r/(1+r)·(1+s)^(−(a−1)) has logarithmic derivative
`[1−C*r*s]/[r*(1+r)*(1+(a−1)*s)]`.
This follows by differentiating the equality in the odds variables. Thus t(r) increases up to rs=1/C and decreases afterward, giving the claimed maximum. If t>R and both alternating iterates remained below one forever, their increasing limits would either give a fixed point below one, or one limit would be one and force the other iterate past one. Either contradicts the assumption. At the earliest failing depth, all child ratios are continuous below that value of t, and a root ratio crosses one, giving a real zero at or before t. This proves sharpness.

The log-series remainder at z=1 after order K is at most n·R^(−K)/((K+1)(R−1)), as with the uniform bound. This controls truncation once coefficients are known; it is not by itself a counting algorithm for arbitrary shared multi-prime switch banks. The argument needs the original physical degrees, not just dependency degrees. Tree witnesses use marked boundary leaves and the unbounded-gap residue model, not actual prime gaps or Gilbreath binary entry.


## Bounded strings of degree-two residues: a sharp-order extension

Assume every unmarked residue has physical degree at least 2, and each connected component induced by the physical-degree-two residues has at most L vertices, with L≥1. Edges among the other residues may be arbitrary. Then the uniform radius is at least

`1 + 1/(64(L+1)^2)`.

The dependence on L is sharp in order. For L≥3, a cycle on L unmarked residues all of physical degree two has a positive root at sec²(π/(2L))=1+Θ(L^(−2)).

For the lower bound set ε=1/(8(L+1)), δ=ε², t=1+δ, x=1/2−ε and y=1/2−2ε/3. A depleted low-degree message has at most one child. Following low-degree messages therefore runs through at most L vertices before stopping at a depleted high-degree message (bound x) or at a dead end (bound zero). For z with |z|≤t the worst cumulative bound is f_t^j(x), j≤L, where f_t(u)=t/[4(1−u)]. At t=1 these iterates are 1/2−ε/(1+2jε). On [0,1/2], f_1 has derivative ≤1 and f_t−f_1≤δ/2. Therefore the jth iterate changes by at most jδ/2≤ε/16; the comparison is inductive since the upper bound stays below 1/2. So all those low messages are at most y. A depleted high-degree message has upper bound t/[8(1−y)^2]≤x. For the last inequality, its equivalent right hand side for t is (1−2ε)(1+4ε/3)^2, which exceeds 1+ε² for 0<ε≤1/16. Larger physical degree only improves the bound because y<1/2. This gives the simultaneous induction on smaller deletion subgraphs. An undepleted low-degree root is bounded by t/[4(1−y)^2]<1 and a high-degree root by x/(1−y)<1. This also covers low-degree cycles with at most L vertices, since depletion breaks the explored cycle.

For the upper example, on an L-cycle the partition function at activity −t/4 is the trace of the Lth power of the two-state transfer matrix, namely λ_+^L+λ_−^L with λ_±=(1±√(1−t))/2. At t>1 their arguments are ±arctan√(t−1); the first positive zero is at arctan√(t−1)=π/(2L). Thus replacing the separation condition by bounded strings lets the guaranteed margin shrink quadratically, and no uniform gap from 1 is possible for unbounded low-degree components.
