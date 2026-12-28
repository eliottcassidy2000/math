# Three hexagons at each nonzero Fano label

**PROVED conditional on completion.** In the exceptional [seven-label case](../moore57_tips_20261228/SHIFTS.md), the cubic graph $D$ on the four free branches has at most **156 hexagons**. Consequently the [exterior walk score](../moore57_tips_20261228/WALKS.md) satisfies
$$
                      \sum_x q_x=2016-6h_6\ \ge1080 .
$$
This improves the [earlier bound of 672](../moore57_tips_20261228/OVERLAP.md). We count the possible opposite vertices of a hexagon, including those in a different branch from the base point.

The four classes are the free branches. The four labels $0,1,2,4$ each occur 56 times, and the neighbor labels at each vertex are either $000$ or $124$. In particular, **class and label are different coordinates**. The cubic graph covers $K_4$ and has girth at least six.

## At a base point

Fix $v$, temporarily naming the classes $0,1,2,3$ with $v$ in class 0. Write $w_{ij}$ for the vertex obtained by following classes $i,j$ from $v$, with $i,j$ distinct in $\{1,2,3\}$. The six vertices are distinct. A hexagon through $v$ joins two of them at a common neighbor opposite $v$, using distinct first indices and distinct last indices. Each pair has at most one such neighbor by girth. The eligible pairs are exactly of two kinds as far as these index tests go.

* Three reverse pairs $w_{ij},w_{ji}$.
* The three pairs within each of the lists $(w_{12},w_{23},w_{31})$ and $(w_{21},w_{32},w_{13})$.

This gives at most nine hexagons through any $v$. For a within-list pair its opposite vertex has to be of class 0. Indeed the two paths together use the three other classes, and a path of length three to a class different from the start must use four distinct classes.

Suppose $v$ has nonzero label $a$. Each of its three neighbors sees $124$, so the two endpoints $w_{ij}$ with the same first index have the other two nonzero labels, once each. Write $\alpha,\beta,\gamma$ for the labels in the first list. Those in the second list are $\bar\beta,\bar\gamma,\bar\alpha$, where the bar exchanges the two available symbols.

Paired endpoints must have different labels because the opposite vertex sees $124$. Thus the reverse pairs are allowed only at equal successive symbols in the cyclic triple $\alpha,\beta,\gamma$. If all symbols agree, only the three reverse pairs are possible. Otherwise exactly one reverse pair is possible. Each list then contributes at most one further pair. Two such pairs would share an endpoint, which has just one neighbor in class 0. That neighbor would see all three endpoint labels in the list, contrary to $124$. This proves **at most three hexagons through every nonzero vertex**.

## Separating the zero components

Let $Z$ be the zero vertices and $P$ their neighbors. Every member of $P$ has all three neighbors in $Z$, hence $|P|=|Z|=56$. Put $z=|P\cap Z|$. The intersection is a union of pure zero components. The sets $Z\setminus P$ and $P\setminus Z$ form the two shores of mixed components. The remaining $112+z$ vertices form pure nonzero components.

In a mixed component every hexagon uses three nonzero vertices. Hence the number of mixed hexagons is at most $56-z$. The pure nonzero components contribute at most $(112+z)/2$ and the pure zero components at most $3z/2$. In all,
$$
                            h_6\le112+z.
$$
Each component has size divisible by four by the perfect matchings. The pure nonzero part has equally many of each nonzero label, by counting the neighbors of that label. Each count is even since the same-label edges are perfect matchings. Thus $z\equiv0\pmod4$ and $112+z\equiv0\pmod6$, giving $z\in\{8,20,32,44,56\}$. The value 8 is impossible because a cubic component of girth six has at least 14 vertices from the two depth-two trees on an edge. For $z\le44$ this proves the result.

## The case of 56 pure zeros

Here the pure zero part is a cover with 14 sheets per class. Its bound of 84 hexagons improves to 72 by the following short specialization of [the tetrahedral distance argument](../moore57_tips_20261228/GAP.md).

Let $d_{ij}$ be the distances between oriented face returns, $t_i$ their transposition counts and $F=\sum_{i<j}d_{ij}$. The gap proof gives deficit $84-h_{\rm zero}=F-\sum_i t_i$ and $F\ge3\sum_i t_i$. Each face carrying a transposition has all three incident distances at least four, and every positive distance is at least two.

If at least two faces have transpositions, at least five distances are at least four and the deficit is at least $2F/3\ge40/3$. If just one does and the other three are not all equal, then $F\ge16$ and $F\ge6\sum t_i$. Hence again the deficit exceeds twelve. If the other three are equal, their common permutation $A$ has no transpositions and the fourth has return $A^{-3}$ in the star gauge of the gap proof. The three positive distances are all $d=|\operatorname{supp}(A^4)|$. This number is $2\bmod4$, since the unaffected cycles have length four. It cannot be two since $A$ has no fixed points or transpositions. Thus $d\ge6$, and $3d-d/2\ge15$.

If there are no transpositions, each face return $A$ likewise satisfies $|\operatorname{supp}(A^4)|\ge6$. This support size is at most the sum of the three distances incident to that face. Indeed place the three returns $A,B,C$ at class 0 as in the gap proof. The remaining face return at class 1 is $U=A^{-1}B^{-1}C^{-1}$. There $A$ is unchanged, so
$$
 d(A,A^{-3})\le d(A,U)+d(U,A^{-3})
      \le d(A,U)+d(A,B)+d(A,C)
$$
by invariance of Hamming distance under left and right multiplication. Any face may play the role of $A$ after relabeling. Summing gives $2F\ge24$, as required.

The pure nonzero contribution is at most 84, proving $h_6\le156$ also in this last case. No simultaneous realization of the equality conditions or of the Fano pattern in a Moore graph is claimed.

## A cubic example attaining 156

**FINITE-EXACT.** The bound is sharp for this local system with 14 vertices of each label in each class, cubic matchings, girth at least six, and the $000/124$ rule. Only these hypotheses are tested. The exterior and its simultaneous projections remain additional requirements.

* On the zero label use two four-sheet components with $A=B=C$ the shift $+1$ modulo four. On the remaining six sheets take $A=B$ the shift $+1$ modulo six. Set $C(s)=s+3$ on even sheets and $C(s)=s+1$ on odd sheets. Then $C^2=A^{-2}$, so the fourth return equals $C$. The six-sheet contribution is $36-4\cdot3=24$ because the four cross distances are three. Together the zero components give 72.
* For the nonzero labels take seven copies of a bipartite graph. On either side use $(x,a)\in\mathbb F_2^2\times\mathbb F_3$, with class $x$ and label $2^a\bmod 7$. Fix any bijection $\phi:\mathbb F_2^2\setminus\{0\}\to\mathbb F_3$. Join each black $(x,a)$ to white $(x+d,a+\phi(d))$ for the three nonzero $d$. Each vertex sees each other class and each nonzero label once. A quadrilateral would have to alternate two shifts $d,e$, since four nonzero binary shifts summing to zero cancel in pairs. Its net label increment $2(\phi(d)-\phi(e))$ cannot vanish. Every triangle in the class graph lifts to a hexagon because the three shifts are distinct and traversing them twice cancels the alternating increments. Thus every vertex belongs to three such hexagons, contributing all 84.

The [checker](check_fanogap.py) constructs the full cubic graph and enumerates all simple cycles of lengths three through six directly. Run `python3 -B check_fanogap.py | diff -u check_fanogap.out -`. A stronger upper bound must use further conditions.
