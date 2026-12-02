# Carry moments force many parents at the prime-square clock

**PROVED.** Let $p\ge7$ be prime. Suppose $p+1$ unit speeds cover every primitive time modulo $p^2$ at threshold $1/(2p)$ without containing a full parent of $p$ signed lifts. If the speeds occupy $m\ge3$ signed parent classes modulo $p$, then
$$
                         p\le [6m(m+1)]^m .
$$
Consequently a family of such exceptions over unbounded primes would require an unbounded number of parents. More precisely $m\ge(1-o(1))\log p/(2\log\log p)$. The argument gives a test on every common dilation of an individual parent set and an affine conic test when $m=3$. It does not exclude all square-clock rows with many parents.

The inherited [equality theorem](../symmetry_growth_fibers_20261201/LRC.md) identifies $p$-speed covers as the full signed fibers modulo $p$. The [deep-clock proof](DEEP.md) counts pairs at greater depth. Here we retain several simultaneous owner observations on the same speeds, because different-parent pairs at a square clock can be disjoint.

## Last-digit observations and a line of windings

Write $h=(p-1)/2$. After sign choices, the parent windings are distinct integers $1\le a_1<\cdots<a_m\le h$; each child has the form $a_i+p b\bmod p^2$. At a time with numerator $y+pj$, $1\le y<p$, take the unique nearest integer $n_i(y)$ to $a_i y/p$. A child is strictly bad precisely when
$$
        j/y= -b/a_i-n_i(y)/(a_i y)\quad\text{in }\mathbb F_p .
$$
Indeed its product with the numerator must lift to the unique signed integer $a_i y-p n_i(y)$ of size at most $h$. At a covered base $y$ these $p+1$ values must be the entire field with one extra token. Its repeated value equals their sum, since $\sum_{j\in\mathbb F_p}j=0$.

On a real interval where all $n_i=\operatorname{round}(a_i x)$ are fixed, observations $x=y/p$ give functions $\beta+\alpha_i T$ with $\beta=-b/a_i$, $\alpha_i=-n_i/a_i\in\mathbb F_p$, and $T=1/y$. Let $g$ be the number of distinct $\alpha_i$. If the interval contains $g+1$ distinct primitive observations, then either $g=1$, or $g=2$ and the two slope groups have exactly $p$ and 1 tokens. In particular $g\ge3$ is impossible there.

To prove this, denote the multiplicities of the distinct slopes $\alpha$ across the children by $d_\alpha$, and put $s=\sum_\alpha d_\alpha\alpha\bmod p$. The extra token is affine in $T$, with slope $s$. For $1\le r\le g$, the sum of the $r$th powers of the $p+1$ tokens equals the $r$th power of the extra token, since $g\le m\le h<p-1$. Both sides have degree at most $r$ in $T$. The $g+1$ evaluations force the polynomial identity. Comparing leading terms and including the zeroth moment gives
$$
                  \sum_\alpha d_\alpha\alpha^r=s^r,\qquad 0\le r\le g .
$$
The Vandermonde matrix on the at most $g+1$ points $\{\alpha\}\cup\{s\}$ has full column rank. Thus $s$ occurs, $d_s\equiv1\bmod p$ and every other $d_\alpha\equiv0\bmod p$. Positive integer counts with total $p+1$ give the assertion. The interpolation uses distinct base numerators; no assumption of independent clock samples enters.

## Three rounded grids disagree on at least a sixth of the circle

For $0<a<b<c$ integers put $R_a(x)=\operatorname{round}(ax)/a$ and likewise for $b,c$. Treat the outputs on the circle, ignoring the finitely many ties. The fraction on which all three values are different is exactly
$$
 D(a,b,c)=1-\frac{(a,b)}b-\frac{(a,c)}c-\frac{(b,c)}c
                       +2\frac{(a,b,c)}c\ \ge\ \frac16 .
$$
Here parentheses denote gcd. The two grids of mesh $1/a,1/b$ agree exactly on intervals of radius $1/(2b)$ about the common grid of order $(a,b)$. Likewise, three-way agreement has mass $(a,b,c)/c$. Inclusion-exclusion gives the formula.

For a pair of windings let its reduced maximum be the larger divided by their gcd. Let $r\le s$ be the two smallest of the three reduced maxima. The corresponding two edges on three vertices connect all three. Clearing the two rational ratios relative to their common vertex represents all three windings up to a common factor by positive integers at most $rs$. Hence $c/(a,b,c)\le rs$. For $s\ge3$ this gives
$$
      D\ge1-1/r-2/s+2/(rs)=(1-1/r)(1-2/s)\ge1/6 .
$$
If $r=s=2$, each corresponding pair has ratio two, so the triple is proportional to $(1,2,4)$ and $D=1/4$. The constant $1/6$ is attained at $(2,3,6)$.

## The parent constraint

For every common unit dilation of the parent residues, take their positive signed representatives $a_i$ as above. For every triple among them, a cover requires
$$
               p D(a_i,a_j,a_\ell)\le(m+1)\sum_{\nu=1}^m a_\nu .       \tag{1}
$$
Indeed the nearest-integer walls of all windings split the circle into at most $\sum_\nu a_\nu$ chambers. A chamber where the three rounded grid centers differ has at least three distinct slopes over $\mathbb F_p$. To see that their denominators preserve this distinction, note that $|a_i n_j-a_j n_i|\le(a_i+a_j)/2<p$. Equality of the finite-field slopes therefore requires equality of the rounded rational centers. Such a chamber can contain at most $m$ primitive numerators $y/p$ by the line-of-windings result. The chamber excludes zero because the three grids agree near zero. An open interval with at most $m$ points of the $1/p$ grid has length at most $(m+1)/p$. Summing proves (1).

Finally assume $p>[6m(m+1)]^m$ and put $Q=6m(m+1)$. In the $m$-dimensional unit cube consider the $p$ vectors $(t a_i/p\bmod1)_i$ for $t=0,\ldots,p-1$. Two lie in the same one of $Q^m$ equal boxes. Their difference gives one unit multiplier whose signed parent representatives are all $<p/Q$. They remain distinct up to sign. Applying (1) to the scaled speeds yields $p/6\le(m+1)\sum a_i<p/6$. This proves the bound. Taking logarithms gives the asymptotic assertion (if $m\ge\log p$ there is already more than enough growth).

## A conic constraint for three parents

For a fixed triple of parents choose signed representatives $a_1,a_2,a_3$. At numerator $y$ let $v_i(y)=-n_i(y)/(a_i y)$, and put $(X,Y)=(v_2-v_1,v_3-v_1)$. If the parent counts are $d_1,d_2,d_3>0$, all $<p$ and summing to $p+1$, every observed pair $(X,Y)$ lies on a conic with quadratic part
$$
        d_2(1-d_2)X^2-2d_2d_3XY+d_3(1-d_3)Y^2 .                \tag{2}
$$
Its quadratic-part determinant is $d_1d_2d_3\ne0\bmod p$, even if the conic itself factors.

In fact let $S$ and $S_2$ be the sum and sum of squares of all child constants $\beta=-b/a_i$, and $B_i$ their sum in parent $i$. Subtract the common phase $v_1$ from all tokens. Their sum is $S+d_2X+d_3Y$, so its square equals their sum of squares. Subtraction leaves (2) plus the affine polynomial $2(B_2-Sd_2)X+2(B_3-Sd_3)Y+S_2-S^2$. In particular, given the three parents and the three counts, checking whether (2) on their observed pairs belongs to the span of $1,X,Y$ can exclude a whole family without enumerating any child digits. Passing this test asserts only the two lowest moment conditions.

## Three parents are impossible for every prime $p\ge7$

**PROVED, with a finite-exact conic calculation.** A square-clock cover supported on exactly three parents contains a full parent or requires more than $p+1$ speeds. This argument requires four or more parents in a possible exception. The subsequent [heavy-parent theorem](HEAVY.md) excludes exactly four as well.

A parent with $p-1$ children leaves one missing mask that two outsiders cannot cover, by the [missing-child trace theorem](SQUARE.md). Directly, normalize the missing mask to $\{1,\ldots,h\}$. An outsider meeting 1 covers only an initial segment through at most $\lfloor h/2\rfloor$. The second outsider would have to cover two consecutive integers in $(h/2,h]$. Its trace is a segment of multiples of a denominator, so that denominator must be 1, also confining its trace to the initial half. Thus every parent in a three-parent exception has at most $p-2$ children, and at least two parents have multiplicity at least two. Call these parents heavy.

Select a heavy parent to omit temporarily. The other two parent classes can be dilated and signed to give $a,b\le\lfloor\sqrt p\rfloor$. In fact for their relative unit ratio $r$ take the $\lfloor\sqrt p\rfloor+1$ distinct points $rj\bmod p$, $0\le j\le\lfloor\sqrt p\rfloor$. A circular gap has length at most $p/(\lfloor\sqrt p\rfloor+1)<\sqrt p$. The corresponding nonzero index difference and signed gap give the dilation. Let $c$ be the signed winding of the omitted heavy parent under this same dilation.

For $1\le y\le H=\lfloor(p-1)/(2\max(a,b))\rfloor$, the first two windings have zero carry. If $H$ contains both $y_0=\lfloor p/(2c)\rfloor+1$ and $y_0+1$, the last winding has nearest integer 1 at both observations since $p/c>2$. Its relative carry gives two distinct nonzero values of $Y$ on $X=0$. The observation $y=1$ adds $Y=0$. This contradicts (2): the polynomial on the vertical line has a nonzero quadratic coefficient because the omitted parent is heavy. Thus $H\le y_0$. For $p\ge64$, writing $B=\max(a,b)$, this implies
$$
              c\le\frac{p}{2(H-1)}\le\frac{pB}{p-4B}\le B+8 .
$$
This is the additional information supplied by the second moment when the first two windings are small.

The rounded grids of two heavy parents disagree on a proportion at least $1/2$, since their reduced maximum is at least two. On every chamber of disagreement, four primitive observations would violate the line-of-windings result: there are either three different slopes or two slope groups each carrying at least two tokens. Hence $p/2\le4(a+b+c)$ by the same chamber count as in (1). For $p\ge1024$ this is impossible since $8(a+b+c)\le24\sqrt p+64<p$. This leaves a finite test.

**FINITE-EXACT.** The [moment replay](square_moments.py) checks all 168 primes $11\le p<1024$. Below 64 it takes all triples of distinct signed parents; from 64 onward it suffices to take distinct winding triples with the second-smallest at most $\lfloor\sqrt p\rfloor$ and largest at most $\lfloor\sqrt p\rfloor+8$. A common integer gcd may be divided out by a unit dilation. Pruning by (1), then identifying common dilations and permutations, leaves 9,711 tested triples. Each orbit is checked using the points $(X,Y)$ for $1\le y\le h$.

Gaussian elimination on the rows $(1,X,Y,X^2,XY,Y^2)$ leaves just 19 triples that admit any nonzero vanishing conic. As an extra test, apply the affine-line interpolation to *any* distinct observed collinear points: subtracting their common first-parent phase leaves affine functions of the line parameter. Four collinear points on a line of slope outside $0,1,\infty$ give three different winding slopes and are impossible. Three points on a horizontal, diagonal or vertical line force the corresponding lone moving parent to be a singleton. Two required singletons would leave a parent of size $p-1$. These conditions leave one triple. Testing the quadratic part (2), with arbitrary affine part, against every eligible positive integer count vector summing to $p+1$ leaves zero. At the control prime seven these same moment filters allow three count vectors for the unique parent triple; the [existing septimal clock proof](../symmetry_growth_fibers_20261201/EIGHT-SPEEDS.md) excludes actual coverage there.

Run from the repository root with `python3 05-knowledge/results/prime_clocks_plane_tournaments_20261201/square_moments.py`. The count concerns parent signatures and finite-field constraints. There is no assumption that every point set satisfying a lower moment is realizable by child speeds.
