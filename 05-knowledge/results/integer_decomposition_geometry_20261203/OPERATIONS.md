# Two mirrors for the decompositions of one integer

**PROVED in this note.** Fix one positive integer $N$. Its summand and factor partners are the boundary actions of two hyperbolic reflections. The integer parent pairs have an exact path-component classification. Iterating the product of the reflections gives a family of new integer targets with controlled factor diagonals. The same integer supplies both operations throughout.

## Which graph is being drawn?

THM-362 proves that the loopless existential shadows on the positive integers have arcs $x\to N$ for $x<N$ under addition and $x\mid N,\ x<N$ under multiplication. THM-2422 retains both parents as an unordered pair. Its weak convention permits equal parents, and its strict convention requires unequal parents. Multiplication additionally has a choice about the unit pair $\{1,N\}$. The valuation chart identifies multiplication with addition of prime-exponent vectors. HYP-3003 places the two pair loci in the operand plane as an antidiagonal and a hyperbola. [THM-362, natural operation graph shadows](../../../01-canon/theorems/THM-362-natural-operation-graph-shadows.md), [THM-2422, swap-fixed operation fibres](../../../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md), [valuation chart](../summand_multiplicand_growth_20261111/VALUATION_CHART.md), [HYP-3003, Farey additive-basis merge](../../hypotheses/HYP-3003-summand-multiplicand-farey-basis-merge.md).

Here the vertices are potential **parents** of the fixed output. Color a pair by its operation. Each sum or product event joins its two parents, and its output label is $N$. One can recover the original two-parent event by appending this label. On real projective coordinates the two parent exchanges are

$$
A_N(x)=N-x,\qquad B_N(x)=N/x.
$$

The arithmetic filters are positive integral parents, strict or weak inequality as specified, and the chosen unit convention. This formulation also retains the integers at which a swap fixes its parent.

## The integer component theorem

Use vertices $1,\ldots,N-1$, strict sums and strict proper products (both factors at least 2). Write $P_j$ for a path on $j$ vertices. For $N\ge5$ put

$$
a=\lfloor(N-1)/2\rfloor,\qquad
m=\bigl(\tau(N)-2-\mathbf1_{N\text{ square}}\bigr)/2,\qquad
h=\mathbf1_{2\mid N}.
$$

The colored components are exactly

| Component | Number | Colors in path order |
| --- | ---: | --- |
| $P_4$ | $m-h$ | sum, product, sum |
| $P_3$ | $h$ | sum, product |
| $P_2$ | $a-2m+h$ | sum |

**Proof.** Every proper factor is at most $N/2$. For each strict proper pair $d<e=N/d$ with $e<N/2$, the component is

$$
N-d\;\longleftrightarrow\; d\;\longleftrightarrow\;e\;\longleftrightarrow\;N-e .
$$

The outer two vertices exceed $N/2$, so they have no proper product edge. Each vertex has at most one partner per color, so these components are disjoint. The only strict factor pair meeting the midpoint is $\{2,N/2\}$ when $N$ is even and $N\ge6$. Its midpoint has no strict sum edge, yielding the unique three-vertex component. Every remaining sum edge stands alone. For $N\ge5$ every vertex has either a strict sum partner or this midpoint product partner, proving the table.

The startup graphs for $N=1,2,3,4$ are respectively empty, $P_1$, $P_2$, and $P_2\sqcup P_1$. At $N=12$ one can read off the mixed components $9,3,4,8$ and $10,2,6$, followed by $1,11$ and $5,7$. To restore weak events, add the sum loop at $N/2$ when integral and the proper product loop at $\sqrt N$ for squares $N\ge4$. They coincide exactly at $N=4$. To restore unit products for $N\ge2$, adjoin the vertex $N$ and the edge $\{1,N\}$. Thus the component theorem keeps the conventions reversible.

## The same two exchanges as hyperbolic reflections

In the upper half-plane let $A_N(z)=N-\bar z$ and $B_N(z)=N/\bar z$. These are reflection in the vertical geodesic $\operatorname{Re}z=N/2$ and reflection in the semicircular geodesic $|z|=\sqrt N$. Both formulas restrict to the parent exchanges on the real boundary. The upper-half-plane reflection formulas are standard. [Anna Felikson, *Geometry*, upper half-plane reflections](https://www.maths.dur.ac.uk/users/anna.felikson/Geometry/Geometry24/notes.pdf#page=117).

Their product $F_N=A_NB_N$ is represented by $\left(\begin{smallmatrix}N&-N\\1&0\end{smallmatrix}\right)$. Its squared trace divided by its determinant is exactly $N$. Consequently the geometric product **recovers the integer target**, including after simultaneous real projective conjugation of both mirrors.

| Target | Mirror position | Product |
| --- | --- | --- |
| $1,2,3$ | Intersect at angle $\arccos(\sqrt N/2)$ | Rotation of order $3,4,6$, respectively |
| $4$ | Share the ideal endpoint 2 | Parabolic |
| $N\ge5$ | Disjoint, without a common ideal endpoint | Translation of length $2\operatorname{arcosh}(\sqrt N/2)$ |

Indeed the matrix normalized to determinant one has trace $\sqrt N$. In the intersecting case the angle formula follows from the Euclidean tangent to the semicircle and conformality. At 4 the normalized matrix has repeated eigenvalue and is nonscalar. Above 4 the eigenvalue ratio is $\rho=(N-2+\sqrt{N(N-4)})/2>1$. Moving the two fixed ideal points to zero and infinity identifies the product with a dilation by $\rho$ or its reciprocal. Its translation length is $\log\rho$ in the metric $ds=|dz|/\operatorname{Im}z$. This equals twice the distance between the mirrors.

For $N\ge4$ the boundary fixed points of $F_N$ give the two real parents (counted with multiplicity) having both sum and product $N$,

$$
x_\pm=\frac{N\pm\sqrt{N(N-4)}}2,\qquad x_-+x_+=x_-x_+=N.
$$

At $N=4$ they coalesce into the common integer loop at 2. For $N\ge5$ the discriminant lies strictly between $(N-3)^2$ and $(N-2)^2$, so both fixed points are irrational. Equivalently any common positive integral event would satisfy $(x-1)(y-1)=1$, forcing $x=y=2$. The component theorem quantifies how little of the infinite dihedral action survives the strict integer restrictions.

## Integral rescaling of the two-mirror action

Fix $N\ge5$ and $t=N-2$. Let $u_0=0,u_1=1$ and $v_0=2,v_1=t$, each with recurrence $w_{j+1}=t w_j-w_{j-1}$. Put $M_j=2+v_j$, so $M_1=N$. For every $k\ge1$ the positive-slope affine map

$$
h_k(x)=u_kx+\frac{M_k-u_kN}{2}
$$

has integer coefficients and satisfies

$$
h_k A_N h_k^{-1}= A_{M_k},\qquad
h_k F_N^k h_k^{-1}= F_{M_k}.
$$

Hence the mirrors at target $M_k$ realize the index-$k$ subgroup $\langle A_N,A_NF_N^k\rangle$ of the original infinite dihedral group. Their separation is $k$ times the original separation.

**Proof.** With $\rho$ as above, the recurrence gives $v_k=\rho^k+\rho^{-k}$ and $u_k=(\rho^k-\rho^{-k})/(\rho-\rho^{-1})$. The identity $v_k=t u_k-2u_{k-1}$ makes the constant term $1-u_k-u_{k-1}$ integral. Moreover

$$
M_k(M_k-4)=(v_k^2-4)=u_k^2 N(N-4).
$$

The affine map therefore takes the ordered fixed points $x_-,x_+$ at $N$ to their counterparts at $M_k$ and takes the midpoint $N/2$ to $M_k/2$, proving the first conjugacy. At the upper root both $F_N^k$ and $F_{M_k}$ have derivative $\rho^{-k}$. Two projective automorphisms with the same ordered fixed points and the same multiplier agree, proving the second conjugacy. Since $A_NF_NA_N=F_N^{-1}$, the translations in the indicated subgroup are precisely the powers of $F_N^k$, giving index $k$.

There is an arithmetic consequence for the **weak multiplicative diagonal**,

$$
M_{2j}=(M_j-2)^2\quad(j\ge1),\qquad
M_{2j+1}=N(u_{j+1}-u_j)^2\quad(j\ge0).
$$

The first identity follows from $v_{2j}=v_j^2-2$. For the second, $u_{j+1}-u_j=(\rho^{j+1}+\rho^{-j})/(\rho+1)$ and $N=(\rho+1)^2/\rho$. Thus every even level has an equal-factor pair, and every odd level has one exactly when $N$ is square. For $N=5$ the first six levels are $5,9,20,49,125,324$, with equal factors $3,7,18$ at the even levels.

**Exactly which integer events survive a scale change?** Fix $k\ge2$, write $M=M_k$, $u=u_k$, $c=1-u_k-u_{k-1}$, and $h(x)=ux+c$. The affine map sends the summand events at $N$ with both parents at least 2 bijectively to the summand events at $M$ whose parents are congruent to $c$ modulo $u$. This holds under either strict or weak comparison. Every proper factor pair $a,b\ge2$ with $ab=N$ satisfies the quantitative obstruction

$$
h(a)h(b)\ \ge\ \frac{h(2)}2 M\ \ge\ 2M .
$$

In particular the equal-factor events created at even levels have a different source from the original factor pairs. To prove the assertions, the recurrence with $t\ge3$ gives $u_{k-1}\ge1$ and $u_k-u_{k-1}\ge2$, whence $h(1)\le0$ and $h(2)\ge3$. Together with $h(N-x)=M-h(x)$ these inequalities give precisely the positive preimages $2,\ldots,N-2$ for interior integer points in the indicated residue class. For the product bound, $(a-2)(b-2)\ge0$ gives $a+b\le 2+N/2$. At fixed $ab=N$, the product $h(a)h(b)=u^2N+uc(a+b)+c^2$ decreases with the sum since $c<0$. Its lower bound is $h(2)h(N/2)=h(2)M/2$, attained exactly when one factor is 2. An integral proper factor pair here requires $N\ge6$, so $t\ge4$ and $h(2)=1+u_k-u_{k-1}\ge t\ge4$. The lower bound $2M$ is attained exactly at $N=6$, $k=2$, $\{a,b\}=\{2,3\}$, since $u_k-u_{k-1}$ strictly increases with $k\ge1$. For instance $N=6$, $k=2$ takes $2+4=6$ to $4+12=16$ while the factors $2,3$ map to $4,8$ of product 32.

**FINITE-EXACT replay.** `python3 05-knowledge/results/integer_decomposition_geometry_20261203/operations_check.py` enumerates the integer components through $N=1024$, checks their colors, and verifies the two conjugacies and square identities with exact matrices, together with the sum transport and factor-product bound, for $5\le N\le128$ and $1\le k\le16$. All unbounded statements above follow from the arguments in the text.
