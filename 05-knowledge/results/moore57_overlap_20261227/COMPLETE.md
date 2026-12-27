# Recovering 71 missing words from unsigned differences

**PROVED.** Take $0\le h\le71$, $q=3250-h$, and any modulus $m\ge7$. Suppose $q$ words of length 3,250 over $\mathbb Z/m$ have the following property for **every** pair. Their coordinate differences include two entries in $\{\pm1\}$ and 112 in $\{\pm2\}$, and every other entry vanishes. There is no prescribed position or sign.

Then they extend to a full family of 3,250 such words, and determine a degree-57 diameter-two Moore graph. Conversely the graph gives such families by deleting any $h$ words. In particular, **the existence of just 3,179 words is equivalent to the graph problem**. No such family is constructed here.

With the order and normalization below fixed, the graph completion is unique. Constant unused coordinates can have a choice of reflection when translated back to the modular alphabet. The theorem claims existence of a completion of the original words. See [the single-erasure argument](EXTEND.md) for literal uniqueness in that case.

The [full unsigned criterion](FRUIT.md) gives the starting normalization. We use the private-column idea of the [half-degree gap argument](../../../research/gauss-moore-half-degree-gap-analytic-dual-star-demand.md) in a different deletion model. Here all entries among the missing vertices are unspecified and the edge deficit need not be small. The case without a private column uses ordinary pairs, an odd cycle and integrality of one column at a time.

## 1. Determine the degrees from the rectangular Gram matrix

The case $h=0$ is the full criterion. For $1\le h\le71$ the middle-residue bits of the words have mutual Hamming distance two. As in [the full proof](FRUIT.md#no-orientation-or-prescribed-positions-required), the pairwise intersecting two-sets after one translation form a star. Permute positions so each of the $q$ words has its own exceptional position among the first $q$ coordinates. Subtract the exceptional value there. Translate each remaining coordinate to lie in $\{-1,1\}$, possible since its middle bit is constant. We obtain an integer matrix $K$ of $q$ columns with one zero at each anchored diagonal position and entries $\pm1$ elsewhere. Put
$$
 a=3135-h,\quad \Lambda=3135^2-3024h,\quad r=K\mathbf1.
$$
The difference counts imply
$$
 K^\top K=225I+3024J,\quad
 \|r\|^2=q\Lambda,\quad
 KK^\top\preceq225I+(3024/\Lambda)rr^\top.
$$
The inequality follows by decomposing along $r$, the rest of the column space and the orthogonal complement. Flip rows to give negative sums. On the first $q$ rows, $r_i^2\ge(q-226)\Lambda/3024>(a-2)^2$. On the other $h$ rows $r_i^2\ge(q-225)\Lambda/3024>(a-1)^2$. The two strict inequalities are elementary integer comparisons on $1\le h\le71$, included in [the checker](check_overlap.py).

By parity write $r=-a\mathbf1-\delta$, with $\delta_i$ nonnegative even on the first $q$ rows and positive odd elsewhere. Then
$$
 2a(\|\delta\|_1-115h)+\|\delta\|^2=4h^2+225h.
$$
Since $\|\delta\|^2\ge2\|\delta\|_1-h$ and $4h(h-1)<8(a+1)$, the excess $\|\delta\|_1-115h$ is even and at most two. Now any column sum $s$ is odd and
$$
 |as+\Lambda|\le115h+2,\qquad \Lambda=3135a+111h
$$
by $K^\top r=\Lambda\mathbf1$. This forces $s\le-3135$ since $2a+111h>115h+2$. Summing the column sums gives $-3135q-(\|\delta\|_1-115h)$. Thus the only alternative to constant sums is one column with sum $-3137$.

That column would contain 56 plus signs. Compare it with any other column. The 112 changes of size two contribute a multiple of four to the difference of sums. Consequently the two unit changes must agree in sign. This means the two entries in the opposite diagonal positions are **opposite** in sign. Therefore in the exceptional column's own row at least $q-1-56$ entries would be positive, contrary to its negative sum. This rules out the exceptional column.

For equal sums the same calculation forces symmetry on the top block. Reading plus signs as neighbor incidences gives matrices $A=A^\top$ of size $q$ with zero diagonal and $B$ of size $h$ by $q$. Both are binary. Each visible vertex has degree 57 in these columns, and
$$
 A^2+A+B^\top B=56I+J. \tag{1}
$$
Indeed the two 57-sets have 112 exclusive entries away from their own positions, plus two more precisely if the vertices are adjacent. Write $b=B^\top\mathbf1$ and $v=57\mathbf1-B\mathbf1$. The first $q$ entries of $\delta$ are $2b$, the last $h$ are $\mathbf1+2v$, so $v\ge0$. The two moment equalities become
$$
 \sum_x b_x+\sum_i v_i=57h,\qquad
 \sum_x b_x(b_x-1)+\sum_i v_i^2=h(h-1). \tag{2}
$$
Equation (1) also ensures that any two distinct rows of $B$ occur together in at most one column, since a repeated pair would give two shared neighbors of two visible vertices.

## 2. The overlapping equations force the image of every known column

A completed graph would have a missing symmetric adjacency block $D$ satisfying
$$
 DB=F:=J-B(I+A),\qquad D^2+D=W:=56I+J-BB^\top .
$$
We cannot assume $D$ exists. But $F$ is already binary. For a missing label $i$, two visible vertices incident to it cannot be adjacent or have a further common neighbor by (1). Thus their closed neighborhoods within the visible graph are disjoint.

Here are the exact compatibility identities without $D$:
$$
 B^\top F=F^\top B,\qquad F^\top\mathbf1=B^\top v,\qquad
 F^\top F=B^\top W B-B^\top F. \tag{3}
$$
To derive them set
$$
 L=\begin{pmatrix}A&B^\top\\ B&0\end{pmatrix},\qquad
 L^2+L-56I-J=\begin{pmatrix}0&-F^\top\\-F&-W\end{pmatrix}.
$$
Apply the second matrix to the all-ones vector, using $L\mathbf1=57\mathbf1-(0,v)^\top$ in block notation. Its visible part gives the middle identity. Commuting $L$ with that matrix gives $JL-LJ$. The upper left and lower left blocks respectively yield symmetry of $B^\top F$ and $FA+WB=v\mathbf1^\top$. Multiplying out $F^\top F=F^\top J-F^\top B(I+A)$ now gives the last identity.

In particular $F$ kills $\ker B$ over the reals by the norm identity. Thus $D_0(Bz)=Fz$ is a well-defined linear map on the span of the columns of $B$, with values in $\mathbb R^h$. Whenever $Bz=e_i$ write $y=D_0e_i$. Then
$$
 B^\top y=F^\top e_i,\qquad \sum_j y_j=v_i,\qquad
 \|y\|^2=v_i-y_i. \tag{4}
$$
The last equality uses $W_{ii}=v_i$.

If $y$ is integral then $\sum_j y_j(y_j-1)+y_i=0$. Every term for $j\ne i$ is nonnegative and the combined term at $i$ is $y_i^2$. Thus **$y$ is binary with $y_i=0$**. One can adjoin the missing vertex $i$ with visible incidences given by row $i$ of $B$ and missing incidences given by $y$. Its degree is 57 by (4), and the new visible pair equations are exactly $B^\top y=F^\top e_i$. The old ones persist. In particular the enlarged columns of $2L+I-J$, with the newly filled entries, satisfy the same unsigned profile.

## 3. Find an integral column even without a singleton

If a column of $B$ is $e_i$, take its corresponding column of $F$ for $y$. Otherwise every $b_x$ is zero or at least two. Subtract the two identities (2):
$$
 \sum_x b_x(b_x-2)+\sum_i v_i(v_i-1)=h(h-58). \tag{5}
$$
Both sums are nonnegative, so this case requires $58\le h\le71$.

On the missing labels form a simple graph $G$ with an edge $ij$ for each column of $B$ equal to $e_i+e_j$. At $i$ the $57-v_i$ incident columns use distinct other labels, since no pair repeats. Each column of size at least three uses at least one additional other label. Consequently
$$
 \deg_G(i)\ \ge\ 2(57-v_i)-(h-1)=115-h-2v_i.
$$
Choose a connected component with average of $v_i(v_i-1)$ at most $h-58\le13$, possible by (5). By convexity its average $v_i$ is at most $(1+\sqrt{53})/2$, so its average degree is at least
$$
 115-71-(1+\sqrt{53})>71/2.
$$
A bipartite component on at most 71 vertices cannot have this average degree, by the product bound for the sizes of its two parts. Thus it contains an odd cycle. It has at least 37 vertices, and some vertex $i$ there has $v_i\le4$.

Alternating addition and subtraction of the edge columns along the odd cycle gives twice a coordinate vector. Along any adjoining edge, $2e_k=2(e_j+e_k)-2e_j$. Therefore $2e_i$ is in the integer column span, and $y=D_0e_i$ is half-integral. The first identity of (4) says $y_j+y_k$ is integral on each edge. A fractional entry on this component would force every entry there to be half-odd-integral. But
$$
 \sum_{j\ne i} y_j^2+(y_i+1/2)^2=v_i+1/4\le 17/4,
$$
whereas the other 36 entries of that component alone would cost at least nine.

There is one more issue. Fractional entries could lie in a different component. To exclude this, take the half-integral expression for $y$ from edges **in the chosen component alone**. For an index $j$ outside it, the corresponding entries of $F$ on these edges need to give an even alternating sum. The following argument supplies that fact.

Let $f$ count **all** fractional entries. Since $y_i$ is integral, $\sum_{j\ne i}y_j^2=v_i-y_i(y_i+1)\le4$ is integral. Thus $f\le16$ and $4\mid f$ by reduction of four times the sum of squares modulo four. Every fractional vertex has all its neighbors fractional, hence has degree at most $f-1$. By the degree bound it has $2v_j\ge45-f$. For $f=4$ the four vertices cost at least $4\cdot21\cdot20$ in (5). For $8\le f\le16$ they cost at least $8\cdot15\cdot14$. Both exceed $71\cdot13$. Therefore $f=0$ and $y$ is integral everywhere.

Now apply step 2 and repeat with one fewer missing label. The visible degree and pair equations are preserved and imply (2) anew by counting, or by applying step 1 to the enlarged word family. The oriented row sums remain negative, so this does not change the visible normalization. At the end (1) is the full Moore equation. Undo all row flips, coordinate translations and coordinate permutations on the appended words. Any normalized completion must give $D e_i=D_0 e_i$ at each step, proving uniqueness in that normalization.

**Where the bound enters.** The strict average-degree estimate above drops below $h/2$ at $h=72$. No counterexample to completion at 72 is implied. The numerical endpoint 71 here comes from the branch size, the second-moment identity and the integer pair count. No identification of the missing coordinates with the [earlier index-71 quotient](../moore57_eleven_20261227/TORUS.md) is assumed.
