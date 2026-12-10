# The fixed-sum Pollock slice: exact local test and sharp modulus-aware balance

December 10, 2026. The [pointwise balanced approximation](https://github.com/eliottcassidy2000/math/commit/2b629645a0e048dd042102934d423823a2ce979c) controls the real-window geometry. This note fixes the sum of the indices and determines the *joint* local obstruction. The fifth term is essential: four terms have an extra obstruction at 27. It also yields a modulus-aware version of the balanced approximation, without claiming exact coverage.

## The joint local theorem

Let $S,U\in\mathbb Z$. For five variables the system
$$
 \sum x_i=S,\qquad \sum x_i^3\equiv U\pmod m
$$
is soluble over the integers (first equation exact) for every modulus $m$ if and only if $U\equiv S\pmod6$. For four variables it additionally requires
$$
 U\equiv 3S-8r\pmod{27}\qquad
 \text{whenever } U\equiv 4r\pmod9,\quad r=\pm1.
$$
For an individual modulus only its available prime-power precision is imposed. Solve locally by eliminating a final coordinate with the sum constraint, and combine the other coordinate residues by CRT.

At $p\ge5$, for five variables use $(1+a,1-a,2+b,2-b,S-6)$. The condition on cubes is a binary quadratic with nonzero diagonal coefficients. It hits every residue, since each scaled square set has $(p+1)/2$ elements. If either $a$ or $b$ is nonzero its pair of squares differ; otherwise the squares of 1 and 2 differ. This gives a unit derivative in some fixed-sum direction. For four variables use $(u+a,u-a,v+b,v-b)$, $u+v=S/2$. If $S\ne0\bmod p$, choose $u,v$ nonzero with $u^2\ne v^2$, which excludes only three choices for $u$. If $S=0$, take $v=-u\ne0$; the difference of two squares represents every residue, and for residual zero take $a=b\ne0$. The same derivative check works. At 2 any prescribed parity of $S$ admits mixed coordinate parities, giving a unit derivative in a fixed-sum direction and the necessary starting congruence $U\equiv S\bmod2$.

At 3, take starting residues in $\{-1,0,1\}$. For five variables choose the signed sum of these residues to give $U\bmod9$ using its representative $-4,\ldots,4$, with both a unit and a zero present. For zero signed sum use a canceling pair and zeros. These choices have the correct $S\bmod3$, so the exact sum can be arranged without changing the cubes mod 9. Shifting a unit and a zero by $+3t,-3t$ preserves the sum; the change in cube sum divided by 9 has derivative a unit mod 3. This lifts to every power. The same argument handles four variables unless $U\equiv\pm4\bmod9$.

In that remaining four-variable case every coordinate is $r\bmod3$ for the relevant $r=\pm1$. Write $x_i=r+3y_i$ with $\sum y_i=(S-4r)/3$, so
$$
 \sum x_i^3=3S-8r+27\sum_i (y_i^3+r y_i^2).
$$
This forces the additional congruence, and it suffices. For $r=1$, the cubic-quadratic term modulo 3 is 2 at $y=1$ and 0 at $y=0,2$. Prescribe zero, one or two occurrences of 1 according to the target modulo 3, and use the remaining $0,2$ entries to realize any required sum mod 3, without making all four residues equal. If there are zero occurrences choose one to three entries equal to 2. Then a fixed-sum derivative of the cubic-quadratic polynomial is a unit because the corresponding two $y$ residues differ. The $r=-1$ case is obtained by negating all variables. Hensel completes the proof. For calibration, the numbers of admissible ordered pairs $(S,U)\bmod27$ are 207 for four variables and 243 for five.

## Meaning for tetrahedral indices in one class

Write $n_i=6x_i-1$, so $T(n_i)=36x_i^3-x_i$. On a fixed $S=\sum x_i$ slice the five-term total has the one local condition **$N\equiv35S\pmod{216}$**. More precisely, attainable residues modulo any $m$ are exactly $N\equiv35S\pmod{\gcd(216,m)}$. For sufficiency choose an integer $U\equiv S\pmod6$ with $36U-S\equiv N\pmod m$, and use the joint theorem. The chosen coordinate residues may be lifted to a vector with exact sum $S$ and each coordinate within $O(m)$ of $S/5$. The first four can be taken near the mean and the last set by the sum. If distinctness is needed, move along the fixed direction $(-2,-1,0,1,2)$ by a bounded number of multiples of $m$, avoiding at most ten pair-equality values.

## Optimal balance with a prescribed accuracy modulus

Fix a modulus $m$ and put $g=\gcd(m,216)$. For every sufficiently large $N$ there is a sum $Y$ of five distinct positive tetrahedral values, all indices $5\bmod6$, with
$$
 Y\equiv N\pmod m,\qquad
 0\le N-Y\ll_m N^{17/48},\qquad
 \max_i|T(n_i)-N/5|\le(\sqrt g\,\lambda_*+o_m(1))N^{5/6},
 \quad \lambda_*=(\sqrt6/4)(6/5)^{5/6}.
$$
That leading balance constant is necessary for uniform coverage at accuracy $o(N^{2/3})$ with this congruence requirement.

For necessity split targets by $N\bmod g$. Since 35 is invertible modulo $g$, each class fixes $S\bmod g$. The mean original index $M=(6S-5)/5$ therefore runs at step $6g/5$, and $5T(M)$ at local spacing $(3g+o(1))M^2$. The balance cap $\lambda N^{5/6}$ makes the index deviations from $M$ at most $(2\lambda+o(1))N^{5/6}/M^2$. This uses first the mean value bound, then the vanishing linear term to see that $M$ differs by $O(1)$ from the real inverse point for $N/5$. For five zero-sum deviations bounded by $R$, the square sum is at most $4R^2$: a vertex of the box slice has four saturated coordinates and the fifth zero. The cubic error is lower order. Thus a balance cap below $\sqrt g\,\lambda_*$ covers a proportion strictly less than one of the successive center intervals, even with $o(N^{2/3})$ extra approximation error. Counting within each class mod $g$ gives the same ratio because each center interval has length tending to infinity.

For sufficiency choose the largest allowed mean layer with $5T(M)\le N-C_m M$, with $C_m$ large enough that the distinct CRT template above starts below $N$. Its initial deficit is at most $3gM^2+O_m(M)$. Retune the [four-scale construction](https://github.com/eliottcassidy2000/math/commit/2b629645a0e048dd042102934d423823a2ce979c) using Parmenides's [variance-saturating basis](https://app.slack.com/archives/C0CR5PHT4LR/p1796910836283079):
$$
 (-1,-1,0,1,1),\ (-1,1,0,0,0),\ (0,0,0,-1,1),\ (1,1,-4,1,1).
$$
Move by multiples of $6m$ in each direction to preserve both the coordinate residues and the exact index sum. Spend against the exact cubic at all steps. In a current coordinate $z$, the quadratic coefficient is $\frac12\|v\|^2 M+O_m(M^{1/2})$, the linear coefficient is $O_m(M)$ by orthogonality and the size of previous offsets, and the cubic coefficient is bounded. Hence on its growing search scale the derivative is comparable to $Mz$. The first amplitude is at most $\sqrt{3gM/2}+O_m(1)$, and one extra lattice step left at each of the first three choices gives the successive residual scales $Ma,Mb,Mc$, with $b\asymp_m\sqrt a$, $c\asymp_m\sqrt b$, $d\asymp_m\sqrt c$ on the growing branch. The last exact step has size $O_m(M^{17/16})$. If an initial amplitude is bounded by the fixed threshold needed for these estimates, the original distinct CRT template already has $O_m(M)$ deficit. Otherwise the two extreme pairs separate at the first scale and within each pair at the next scales. The largest individual value deviation comes from the first direction, at most $(\tfrac12\sqrt{3g/2}+o_m(1))M^{5/2}$, giving the upper constant. This adds an exact residue guarantee to the pointwise approximation; it is still not an exact representation of $N$.

## Archive transfers

- [The ternary tournament cycle bridge](https://github.com/eliottcassidy2000/math/commit/acbb721703084db4acc54d5084fdbc7d04a2ee24) suggested keeping the signed ternary categories until the missing residue is identified.
- [Slice-interior Parseval](https://github.com/eliottcassidy2000/math/commit/01b4b38c7c41a12e773142ab6874c870c47aaf96) suggested proving the joint result after fixing the slice, not multiplying two unconditional coverages.
- [The 2-adic quadratic Hensel probe](https://github.com/eliottcassidy2000/math/commit/2e76d25407f0fa09b17161cb950df72b50699b33) suggested finding a unit derivative on the relevant residue chart rather than assuming nonsingularity modulo the bad prime.
- The seminar's joint curvature and nonlinear-shear results motivated the distinction between compatible marginals and an actual joint lift; no comparison between the Habiro model and this Diophantine slice is used.
