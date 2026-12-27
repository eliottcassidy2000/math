# Fourteen more entries by adding three translations

**PROVED conditional on a degree-57 diameter-two Moore graph, using finite integer inequalities and Vosper's theorem.** Over $\mathbb F_{71}$ prescribe arbitrary values on three complete branches and **any fourteen leaves of a fourth**. The 182 values extend to a global $-8$ eigenfunction in exactly $71^{1338}$ ways and to a $7$ eigenfunction in exactly $71^{1547}$ ways. In particular any four-branch obstruction has **at least fifteen nonzero entries on every branch**. Its space for either eigenvalue has dimension at most 42. This strengthens the [twelve-leaf result](OVERLAP.md) without assumptions on the six permutations.

## Count all 54 routes at once

Use the dual obstruction and notation $A,B,C,D,M,R,\Delta$ of [the first argument](OVERLAP.md), now with at most fourteen nonzero slots on $D$. At a fixed $A$ slot the 53 exterior routes reach different $D$ slots by absence of quadrilaterals. The direct $D$ partner is different from **every** one of those slots by absence of triangles. Thus at least 40 of the 54 routes end at a zero of $D$. They give disjoint partners in $B,C$ as before. Each zero of $D$ contributes 54 triples across all slots, so
$$
 M(x)\ge40\quad(x\in A),\qquad
 \sum_{x\in A}n_A(x)M(x)\ge54\cdot42=2268=56\cdot40+28. \tag{1}
$$
Permute $A,B,C$ freely. In particular at least one $M(x)$ on each support exceeds 40.

Use $a\ge b\ge c$ for the three support sizes. If $a=1$ we are done by branch sums and the exterior equations. Otherwise all three difference sets are equal, say to $E$. Indeed $R_C(x-y)\ge M(x)+M(y)-56\ge24$ for any $x,y\in A$, and the same argument works for all ordered choices of two supports. Thus **each** $R$ is at least 24 on $E$ and vanishes off it.

For $a\ge36$, Cauchy–Davenport gives $|E|=71$. Use (2)–(4) of the [overlap proof](OVERLAP.md), now with 40 partners and at most fourteen nonzero $D$ slots. The simultaneous conditions
$$
 24\cdot70\le56(c-1),\quad 40a\le P(a,b,c)+(56-b)(56-c),\quad
 (71-c)\max(0,a+b-71)\le168+14\min(56,127-2c)
$$
exclude all 23,086 profiles by the [integer checker](check_fourteen.py).

## Why the difference set must grow

For $2\le a\le35$ we claim $|E|\ge2a+1$. Its size is odd and at least $2a-1$. In the equality case, [Vosper's theorem, as stated by Lev and Shkredov](https://math.haifa.ac.il/seva/Papers/Fp_24to26.pdf#page=2) applies to $A,-A$ since $2a-1\le69$. Then $A$ is an arithmetic progression. Its extreme difference has just one ordered representation. So both endpoint multiplicities are at least 24 by $R_A$. For $a\ge3$ these two entries alone give $\Delta_A\ge48a-112$ by comparing to the remaining entries. But (2) of the overlap proof gives $\Delta_A\le56(a-1)-24(2a-2)=8(a-1)$, a contradiction. If $a=2$, all three lists have two labels, each with multiplicities between 24 and 32. At most one translate of the reflected $C$ support can equal $B$ in a group of prime order. At the other $A$ label, $M\le32$, impossible.

## A constraint away from the observed labels

Define $M$ on the **entire** field by the same formula. For any $x,y,z$,
$$
 M(x+y-z)\ge M(x)+M(y)+M(z)-112. \tag{2}
$$
Indeed $56-M(x)$ is half the $\ell^1$ distance from $B$ to the reflected $C$ list positioned at $x$. Moving this last list by the difference of its positions at $y,z$ costs at most $(56-M(y))+(56-M(z))$ via the intermediate list $B$. This is where the triangle inequality constrains the nonlinear matching problem.

Write $B_i=\{v:n_B(v)\ge i\}$ and similarly for the others. The total mass obeys
$$
 T=\sum_{t\in\mathbb F_{71}}M(t)=\sum_i|B_i||C_i|
 \le (Q_B+Q_C)/2,\qquad Q_B=\sum_i |B_i|^2=56b-\Delta_B .
$$
This counts all pairs in each layer. Given support size $b$, the largest $Q_B$ fills layers of size $b$ first and then one remainder, by convexity. Always $T\le56a$.

By (2), $M\ge8$ on $A+E$, of size at least $\min(71,3a)$. For $a\le23$ this already gives $T>40a+8(2a)=56a$ by (1). The equality of the two coefficients here is the reason **fourteen** works. At fifteen the corresponding bounds become 39 and 5, so this particular comparison stops.

## The two tight profiles

For $24\le a\le35$ put $H=\{x\in A:M(x)>40\}$, $h=|H|$, and $u=\max_A M-40$. Then $1\le u\le16$. We have
$$
 \Delta_A\le56(a-1)-24\cdot2a=8a-56,\qquad
 28a\le u(56h+\Delta_A).
$$
For the second inequality, (1) requires at least $28/u$ slots in $H$. Comparing these multiplicities with the rest shows $a\sum_H n_A-56h\le\Delta_A$.

Start the lower bound for $T$ at $40a+h-1+u+8(71-a)$. For each $1\le s\le3u$ count extra units **outside** $A$ where $M\ge8+s$. Choose three sets, with repetition, among $A,H$ and a maximizing singleton. Their respective excesses over 40 are at least $0,1,u$. If the three excesses sum to at least $s$, (2) and Cauchy–Davenport give a set of size at least the sum of their sizes minus two, capped at 71. For $s=1$ also use $H+E$, of size at least $\min(71,h+2a)$. For $s\le u$ use a singleton plus $E$, of size at least $1+2a$ or 71 if smaller. Take the best bound at each level, subtract $a$ and keep the positive part.

Comparing this lower bound with the largest squared layer sum on any support of at most $a$ labels leaves only the following cases. Run `python3 -B check_fourteen.py` for [the counts](check_fourteen.out).

* **29 labels.** Only $u=2,h=5,T=1570$ remains. Equality in the upper bound requires both other lists to have 29 labels and layer sizes $29,27$. Exchanging the roles of the three supports requires the same for $A$. Thus $\Delta_A=54$, but $2(56\cdot5+54)<28\cdot29$.
* **28 labels.** We need $T\ge1533$. If a support has at most 27 labels its energy is at most 1462, and $(1462+1568)/2=1515$. Thus all three supports have size 28. Any nonuniform list has energy at most $28^2+27^2+1=1514$ by convexity. Two such lists fail when paired. If exactly one is nonuniform, use a uniform list as $A$. Then $hu\ge14$ by (1), so the same integer lower bound gives $T\ge1542$. But the other uniform list paired with the nonuniform one gives $T\le28(28+27)=1540$.

It remains to consider three uniform lists of 28 labels. Then $M$ is even everywhere. In this case $u\le3$ since the lower-bound test with $hu\ge14$ and $T\le1568$ leaves no larger value. In fact the singleton plus $E$ at $u\ge4$ already gives $T\ge40\cdot28+4+8\cdot43+4(57-28)=1584$. Hence $u=2$ and $h\ge7$. On $H+E$ we gain two units, and on $H-H+A$ we gain four in total. The respective sizes are at least 63 and 40. Thus
$$
 T\ge40\cdot28+14+8\cdot43+2(63-28)+2(40-28)=1572>1568.
$$
This finishes the proof. A vector in either obstruction space vanishing on any 42 slots in one branch would be supported on three full branches plus fourteen slots, so it is zero. The extension counts follow from the [two global dimensions](OVERLAP.md). No obstruction has been shown to exist.

## A joint bound using only the exterior rows

**PROVED under the same graph assumption.** For the exterior incidence $N$ in [the four-branch tests](ABELIAN.md), a nonconstant solution of $Nf=0$ over $\mathbb F_{71}$, meaning one that varies within at least one branch, has **no label occurring more than 42 times on any branch**. This strengthens the frequency bound used in [the address search](ADDRESSES.md).

Indeed if a label occurs at least 43 times on the fourth branch, subtract it on that branch and add it to one other branch. The exterior equations are unchanged. With at most thirteen exceptional slots, use only the 53 exterior routes, dropping the direct route entirely. We still have $M(x)\ge53-13=40$ and total weighted mass at least $53\cdot43=2279>2268$. The large-support hole bound only improves, since at most thirteen exceptional slots contribute. Every step for $a\ge2$ goes through unchanged. At $a=1$ the first three branches are constant and the rows force the fourth constant as well.

Let $k_\lambda$ be the dimension of the space of global $\lambda$ eigenfunctions supported on the selected 224 slots. Then
$$
 \dim\ker N=3+k_7+k_{-8},\qquad k_7+k_{-8}\le42,\qquad
 \operatorname{rank}_{71}N\ge179.
$$
To see this, summing the exterior equations gives $53\sum f=0$. The four branch means therefore sum to zero, so their branchwise constant vector is in $\ker N$. Subtract it and extend by zero to obtain $v$ with all branch sums zero. For the global adjacency $G$, both $v$ and $Gv$ are supported on the selected slots by the parent and exterior equations. Since $(G-7I)(G+8I)v=Jv=0$, the vectors $(G+8I)v/15$ and $(7I-G)v/15$ split $v$ into the two supported eigenspaces. Conversely both have the required zero sums and exterior equations. This proves the dimension identity.

Finally restrict the mean-zero space to any 43 slots in one branch and subtract the first recorded value from all the others. This map into 42 coordinates is injective by the new frequency bound. The same 42-dimensional allowance is thus shared between the two interpolation problems.
