# Two triangular layers make a square

Let $T_n=n(n+1)(n+2)/6$ for $n\ge0$. A zero row may be omitted. A two-row edit changes two tetrahedral indices and keeps any other rows. Call its signed height gap **persistent** if both active indices can grow without bound at that same gap. The edit radius is measured in **indices**, with either labeling allowed. In particular a spectator growing alongside a transition between two small fixed rows does not make the edit persistent.

The earlier canonical-shell construction follows a fixed largest row downward and forces its partner edit to grow with shell size. The equal-moment constructions control the first two index moments and find at most three consecutive heights at fixed moments. Here both large rows can move, and a unit index gain pays for two index losses. Their index-sum change is $-1$. We retain its sign. [Two-coordinate shell edits](../pollock_chanpak_small_edit_rigidity_20261127/README.md), [fixed-moment height bands](../pollock_morse_moment_bands_20261128/README.md), [the five-slot prescribed-height selector](../pollock_prescribed_starting_height_20261201/README.md).

## Exact arithmetic of the two-row switch

Move $(k-1,y)$ to $(k,y-2)$, with $k\ge2$ and $y\ge3$ for four positive row lengths. One row gains $\binom{k+1}{2}$ cells. The removed layers on the other row have sizes $\binom{y+1}{2}$ and $\binom y2$, totaling $y^2$. Thus the signed gap is

$$
g=\binom{k+1}{2}-y^2,\qquad (2k+1)^2-8y^2=8g+1.
$$

**PROVED.** A signed integer $g$ occurs persistently in this direction precisely when every prime $p\equiv3,5\bmod8$ has even exponent in $|8g+1|$. This includes $g=0$.

Put $x=2k+1$. The norm of $x+2y\sqrt2$ is $8g+1$. At primes with $(2/p)=-1$, divisibility of a norm forces both coefficients to be divisible by $p$, so the valuation is even. Conversely $\mathbb Z[\sqrt2]$ is norm-Euclidean because rounding both coefficients in a quotient makes the absolute error norm at most $1/2$. For a split odd prime choose $a^2\equiv2\bmod p$. Then $p$ divides $(a+\sqrt2)(a-\sqrt2)$ but divides neither factor, so it is reducible in this Euclidean domain. A nontrivial factor of $p$ has absolute norm $p$. The inert primes occurring to even exponent are norms of rational integers up to sign. Multiplication, followed when necessary by the unit $1+\sqrt2$ of norm $-1$, represents $8g+1$ as the signed norm required. The supplementary rule for the quadratic character of 2 gives the indicated residue classes. A norm $1\bmod8$ forces its rational coefficient odd and its $\sqrt2$ coefficient even. Choose the overall sign for a positive real embedding. Powers of $3+2\sqrt2$ then eventually give $x,y>0$ as large as desired, by the explicit step

$$
 (x,y)\longmapsto (3x+8y,\ x+3y).
$$

**Consequence for all edits of radius two.** For an unsigned gap $g>0$, persistence is equivalent to the signed test passing at $g$ or $-g$. Indeed, edits with both changes of the same sign have unbounded gap at large indices. Equal opposite step sizes $r=1$ or 2 give the difference of two equal-leading-coefficient quadratics with the same shift; it is a nonzero constant at only finitely many integer pairs, by factoring the difference of squares. The only other step sizes are 1 and 2.

The first missed unsigned gap is **7**. The signed norms are $57=3\cdot19$ and $-55=-5\cdot11$; each has an inert prime to exponent one. The same certificate excludes every $g\equiv7\bmod225$, since $v_3(8g+1)=v_5(8g-1)=1$. The unsigned gaps from 1 through 6 all pass. For zero gap the seed $(x,y)=(17,6)$ gives $T_7+T_6=T_8+T_4=140$. In the corresponding Ferrers diagrams 36 cells change rows. Along its Pell orbit this number is $y^2$ once $k-1\ge y$ and is unbounded.

**Gap seven has minimum persistent radius three.** The edit $(a,b+3)\to(a+1,b)$ with $(a,b)=(11,5)$ gives $T_{11}+T_8=406$ and $T_{12}+T_5=399$. Its signed gap is $-7$ exactly when $X^2-3Y^2=-50$ with $X=2a+3$, $Y=2b+5$, by the general expansion below. Starting at $(25,15)$, the norm unit $2+\sqrt3$ sends $(X,Y)$ to $(2X+3Y,X+2Y)$ and preserves positive odd coordinates. This gives arbitrarily large positive witnesses.

## A sharp block of 32 five-row targets

The gap-five seed $(k,y)=(6,4)$ gives two rows of total $H=T_5+T_4=55$ and $H+5=T_6+T_2=60$. To each state append up to three freely chosen tetrahedral rows. Write $R_3$ for all sums of at most three such terms, including zero. Then

$$
[0,31]\cap\mathbb Z\ \subset\ R_3\cup(5+R_3),\qquad 32\notin R_3\cup(5+R_3).
$$

An explicit verification uses only the allowed summands $0,1,4,10,20$ through 32. Within $[0,31]$, the three-row misses are $7,13,16,17,19,23,26,27,29$. Subtracting 5 gives $2,8,11,12,14,18,21,22,24$, all in $R_3$. At the next offset both 32 and 27 miss.

Every Pell lift therefore starts a block $[H,H+31]$ of represented targets using at most five positive terms. The next seed $(k,y)=(35,25)$ starts $[10065,10096]$. Both large rows tend to infinity while the three small fillers stay bounded by 20.

**PROVED optimality for a single binary switch and three fillers starting at offset zero.** If the two base heights are $H,H+g$ with $g\ge0$, the first three-row miss is 7, so $g>7$ cannot reach offset 7. For $g=0,1,\ldots,7$, the respective first missing offsets of $R_3\cup(g+R_3)$ are

$$
7,\ 17,\ 19,\ 16,\ 17,\ 32,\ 13,\ 23 .
$$

This proves the sharp length even if the two possible base heights come from an unrestricted switch. The conclusion concerns the initial block of offsets at its lower state. Other switches or other representations can cover the next height.

## Approaching a prescribed height and residue with the same two-row edit

**PROVED.** Fix a persistent unsigned gap $g$ from the radius-two criterion, or take $g=7$ with the radius-three edit above. For any fixed modulus $m\ge1$, residue $r$ and all sufficiently large $N$, there are five-positive-term representations at $H,H+g$ differing only in the two active rows, with

$$
H\equiv r\bmod m,\qquad 0\le N-H=O_{g,m}(N^{8/27}).
$$

Both active indices have size $\Theta_g(N^{1/3})$. This includes odd gaps at the exponent previously obtained with a three-index moment-preserving trade and two spare terms. [Earlier trade and its odd-gap obstruction](../pollock_prescribed_starting_height_20261201/README.md).

Indeed the lower base heights on any one of these Pell rays are eventually increasing, and consecutive heights have bounded ratio because the indices grow asymptotically by a fixed real unit. Take the largest base $H_0\le N/2$ on the ray. Then $H_0\gg_g N$, and both indices have the asserted order. Fix a positive least representative $a_3=1$ for the third filler. Two tetrahedral numbers represent every residue modulo $m$ by the repo's [two-summand local theorem](../pollock_chanpak_small_edit_rigidity_20261127/README.md). Choose positive $a_1,a_2\le6m$ so $H_0+\sum T_{a_i}\equiv r\bmod m$. The sequence $T_j$ is periodic modulo $m$ under $j\mapsto j+6m$. Reserve all three initial filler costs and put $R=N-H_0-\sum T_{a_i}\ge0$.

For each of the three fillers in succession choose the largest $j\equiv a_i\bmod 6m$, $j\ge a_i$, for which $T_j-T_{a_i}\le R$, and subtract this cost from $R$. The next admissible cost lies $O_m((R_{\rm old}+1)^{2/3})$ beyond the chosen one, by the cubic polynomial and its quadratic first increment. After three steps the unused budget is $O_{g,m}(N^{(2/3)^3})$. Adding the same fillers to the upper state preserves the exact gap. The modular correction is exact, while equality $H=N$ is open in general.

## Why a bounded two-row edit cannot keep three nearby heights

**PROVED.** For each fixed index radius $B$ and height width $W$, one cannot find three distinct ordered two-row states in the same radius-$B$ box at arbitrarily large values of both indices, with their three heights in a single interval of length $W$.

Suppose such boxes exist. Pass to a subsequence on which the two nonzero displacement vectors from one of the states are constant. For a displacement $(r,-s)$ the first-order height change is $(r a^2-s b^2)/2+O_B(a+b+1)$ at base $(a,b)$. Both entries must have opposite signs, and the bounded height change forces $a/b\longrightarrow\sqrt{s/r}$. Thus both displacement vectors lie on the same rational line. Parameterize them as $u,zu$ for fixed $z\ne0,1$. The polynomial $P(v)=T_{a+vu_1}+T_{b+vu_2}$ has second derivative $u_1^2(a+vu_1+1)+u_2^2(b+vu_2+1)$, uniformly tending to infinity on the fixed interval containing $0,1,z$. Its second divided difference on those nodes equals half the second derivative somewhere in that interval, although $P(0),P(1),P(z)$ within width $W$ bound the divided difference. This contradiction proves the claim. The Pell switch attains two nearby states with both rows arbitrarily large.

## Density of persistent gaps at any fixed edit radius

**PROVED using Dirichlet's prime-reciprocal theorem.** For every fixed $B$, the set of unsigned gaps admitting a persistent two-row edit of radius at most $B$ has natural density zero.

For fixed step sizes $r,s>0$ let $g=(T_{a+r}-T_a)-(T_{b+s}-T_b)$. Put $U=2a+r+2$ and $V=2b+s+2$. Expansion gives

$$
(rU)^2-rsV^2=r\left(8g+\frac{s^3-4s-r^3+4r}{3}\right).
$$

The constant inside the parentheses is an integer. For square $rs$ the left side factors, so each nonzero right side permits only finitely many positive pairs. For nonsquare $rs$, take the unramified primes $p\nmid 2rs$ with $(rs/p)=-1$. Their reciprocal sum diverges by quadratic reciprocity and Dirichlet's theorem on the reciprocal sum in each reduced residue class. At any such prime a represented right side cannot have valuation one. The linear expression in $g$ has invertible slope modulo $p$, so a fraction $(p-1)/p^2$ of residues modulo $p^2$ is forbidden. The Chinese remainder theorem bounds the upper density by a product of $1-(p-1)/p^2$ over every finite set of those primes. These products tend to zero. Taking the finite union over $r,s\le B$ and both signs proves the assertion. [Dirichlet's original argument, English translation](https://arxiv.org/abs/0808.1408).

**Scope.** The block construction reaches arbitrarily high explicit starting heights. Which heights occur as starts remains an arithmetic restriction, and Pollock's five-tetrahedral conjecture remains open.

**FINITE-EXACT replay.** Run the sibling script `python3 tetra_check.py` in this directory to reproduce the offset sets, first failures, norm controls, orbit checks and the examples.
