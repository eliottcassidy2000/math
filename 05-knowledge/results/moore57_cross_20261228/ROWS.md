# Forty-seven rows force all 55 missing classes

**PROVED.** Use the [ordered data at one leaf](W.md) with its two exact neighbor lists. Suppose the resulting graph $W$ on 3,080 cells has girth at least five. Fix one first coordinate $a$. Choose **any 47** of its 55 cells $(a,b)$. A degree-57 completion exists if and only if the cubic mod-71 test of [W.md](W.md) holds on the distinct nonedges in just those 47 rows.

Equivalently, one can look for **47 different perfect codes that are transversals of both coordinates**. A perfect code here meets every closed $W$-neighborhood exactly once. The girth condition is an explicit hypothesis for this reduction.

## From a single row to a whole class

Let
$$
 R=56I+J-AA^t-BB^t-W^2-W,\qquad F=(I+W)R-J .
$$
Here $R$ acts on ordered pairs, unlike the 2,968-point exterior matrix. It is symmetric and commutes with $W$ by $WA=WB=J-A-B$. Thus $F$ is symmetric and commutes with both. The ordered data give $RA=RB=J$, diagonal entries one and row sums 56 for $R$. Girth and the two neighbor lists make $R$ binary. Two cells sharing a coordinate cannot be adjacent or have a common neighbor, while two others have at most one direct or two-step route.

The mod-71 test on one row gives $F=0$ on the entire row. The entrywise lower bounds and equal row sums in [the lifting proof](W.md#exact-test-on-the-ordered-data) apply one row at a time. Conversely a zero row gives the congruences.

Let $C_u$ be the support of $R_{u,*}$. This is a transversal of size 56. The equation $F_{u,*}=0$ says precisely that the closed neighborhoods of the members of $C_u$ partition all cells. Their mutual distances are at least three. They also have distinct first and distinct second coordinates. Thus $R_{vw}=1$ for every $v,w\in C_u$. By the size of each row $C_v=C_u$ throughout this set and all its $F$ rows vanish. Conversely any perfect code transversal gives these identical rows by the same count. Distinct recovered classes are disjoint. Representatives in a single first-coordinate group necessarily yield distinct classes. One could equally use the second coordinate.

## The residual spectrum

Take **all** the recovered classes, say $55-s$ of them. Let $S$ be the complementary set of $56s$ cells. If $s=0$ we are done by the cubic test. Otherwise $W[S]$ has degree $s-1$, since every remaining cell sees exactly one point in each recovered class. The matrix $F$ is supported on $S\times S$.

Put $P=(I+W)F$. Then $\operatorname{tr}P=0$. Indeed $P=(I+W)^2R-55J$. The diagonal entries of $R,WR,W^2R$ are $1,0,54$ respectively at each cell because $R$ excludes all distinct pairs connected by one or two steps.

The image of $F$ is orthogonal to both coordinate spaces by $FA=FB=0$, and is $W$-invariant. Choose a real orthonormal $W$-eigenbasis there. Each such eigenvalue $\theta$ belongs to $[-(s-1),s-1]$ because each eigenvector is supported in $S$ and restricts to an eigenvector of $W[S]$. On it the respective eigenvalues of $F,P$ are
$$
 (1+\theta)(56-\theta-\theta^2),\qquad
 (1+\theta)^2(56-\theta-\theta^2).
$$
The first is nonzero since $F$ is symmetric and the vector is in its image. The second is strictly positive if $s\le8$, since then $-7\le\theta\le7$ and a zero factor is excluded. On the kernel of $F$, $P$ vanishes. Hence $s\le8$ and $F\ne0$ contradict the zero trace. This proves the assertion and forces every recovered class uniquely.

More generally any noncompletion has an eigenvector entirely supported on the failed rows with eigenvalue above 7 or below $-8$. In fact [the integral Gram improvement](W_BOUND.md) places one beyond the larger closed interval there, since such a mode necessarily belongs to the image of $F$. In particular a noncompletion must fail on at least nine cells of every first and every second coordinate, for a total of at least 504 rows. No existence at that lower endpoint is asserted.

## The coordinate change

On the simultaneous kernel of $A^t,B^t$, with $U=54W+62I$ modulo 71,
$$
 (U-14I)(U-56I)=-5R,\qquad
 (U-8I)(U-14I)(U-56I)=-270 F.
$$
The quadratic product reads the unknown class relation while the cubic tests whether its proposed classes really are perfect codes. The trace argument uses real symmetric operators after the integer lift.

The argument works in other orders $q$ with the same two coordinate lists, girth condition and $q-1$ proposed classes, replacing 56 by $q$ and 54 by $q-2$. For the exact integer equation the sufficient residual size is $(s-1)s\le q$. The modular shortcut additionally needs a modulus larger than the nonedge target.

## A smaller residue test on exactly those rows

Once girth is checked, one can replace the 47 rows of the cubic test by **2,538 individual congruences**. For each of the 47 representatives $u$, choose any 54 of the 55 other members $v$ in $C_u$ and require
$$
                     (R^2)_{uv}=56\pmod{71}.
$$
Indeed the left side is an intersection cardinality of two 56-sets. It must equal 56 over the integers, so all 55 tested rows including $u$ have the same support. The one remaining member $w$ of $C_u$ sees all these 55 points by symmetry and itself by the diagonal. Its row is forced too. Thus $C_u$ is a full class, since its members have pairwise disjoint closed neighborhoods of size 55 covering all 3,080 cells. This gives the preceding 47-class argument. The test still requires building $R$ and checking the ordered lists and girth.

For clarity, there is also a simple three-cell test **without adding the identity**. On arbitrary ordered candidates, require every principal submatrix of $R$ of order at most three to be positive semidefinite. Its unit diagonal and integral entries force each off-diagonal entry into $\{0,1,-1\}$. An entry of $1$ or $-1$ forces equal or opposite rows by testing each third coordinate. Opposite rows are impossible by the row sums. Thus $R$ partitions the cells into classes of size 56, giving [the same reconstruction](W.md). Conversely any completion passes. The point of the [eleven-cell theorem](W_LOCAL.md) is that it tolerates a **different** matrix $R+I$ and supplies a strictly larger spectral interval.
