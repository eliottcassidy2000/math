# The denominator census for enlarged torsion on the shared-CRT cubic

The [tangent test](shannon_shared_crt_sunrise_positive_rational_torsion_20261212.md) and [Euclid's signed correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797047994433729) reduce enlarged torsion to three disjoint families. Their reduced denominators give an exact height distinction: there is only **one integer parameter $T>9$ with enlarged torsion, namely $T=10$**, and the families have different growth by denominator.

Write $E_T:(x+y+z)(xy+xz+yz)=Txyz$, $T\in\mathbb Q$, $T>9$. Count parameters by reduced denominator at most $H$, without a numerator bound.

| Extra torsion shape | Parameter from coprime integers $u>v>0$ | Reduced denominator | Number through $H$ |
|---|---|---|---|
| Equal weights, group $\mathbb Z/2\times\mathbb Z/6$ | $5+2(u/v+v/u)$ | $uv/\gcd(2,uv)$ | $\frac{5}{6\zeta(2)}H\log H+O(H)$ |
| Positive progression, group $\mathbb Z/12$ | $(u/v+v/u+1)^2$ | $(uv)^2$ | $\frac{1}{4\zeta(2)}\sqrt H\log H+O(\sqrt H)$ |
| Mixed-sign progression, group $\mathbb Z/12$ | $(u/v+v/u-1)^2$, $u/v+v/u>4$ | $(uv)^2$ | $\frac{1}{4\zeta(2)}\sqrt H\log H+O(\sqrt H)$ |

For example the signed-only progression $(4,1/4,-1)$ lies on $T=169/16$, so its curve has rational cyclic torsion of order 12, but **no positive torsion**. The positive progression discriminant there is $17/16$, nonsquare. This does not say whether it has positive nontorsion points.

## Reduction and exclusion of other shapes

Off the boundary, the same tangent calculation works with signs. A signed-boundary tangent reads $x^2=y^2$; if $x=-y$ the parameter is $1$. At $T>9$, the equal-coordinate type has all coordinates positive up to overall scale: for ratio $a<0$, $5+2(a+a^{-1})\le1$. A tangent through a vertex reads $z^2=xy$; canceling $x+y$ is valid because $x=-y$ again gives $T=1$. The two choices of sign relative to the middle term give the two progression families shown. The line-intersection sum for origin $(0:0:1)$ is $(1:-1:0)$: the line $z=0$ meets the two opposite order-three vertices and that signed point. Thus a progression with $z^2=xy$ has double equal to the nonzero boundary 2-torsion point. An equal-coordinate point has a permutation fixed by negation, giving an additional rational 2-torsion point. [Mazur](https://pmihes.centre-mersenne.org/articles/10.1007/BF02684339/) gives the two groups in the table. Each shape gives six distinct ordered projective points, so the families are pairwise disjoint by the torsion bound of 12. Within each family, the displayed expression increases strictly with $u/v>1$ and hence has no duplicates.

For equal weights the numerator before reduction is $2u^2+5uv+2v^2$, whose gcd with $uv$ is exactly $\gcd(2,uv)$. This follows modulo $uv$ from $\gcd(u^2+v^2,uv)=1$. Each progression numerator is $(u^2\pm uv+v^2)^2$, coprime to $(uv)^2$. Denominator 1 therefore requires $uv=2$ in the equal case and is impossible for either progression. Thus the integer parameter $10$ is the only enlarged case. In particular, for **any integer $T\ge11$**, every positive rational triple, if one exists, already certifies infinitely many positive lifts; there is no need to distinguish torsion shapes in those fibers.

## Counting by denominator

The number of ordered coprime pairs $u,v>0$ with $uv\le X$ is $X\log X/\zeta(2)+O(X)$. Indeed Möbius inversion gives a sum over $d\le\sqrt X$, with inner unrestricted divisor-hyperbola count at $X/d^2$ equal to $(X/d^2)\log(X/d^2)+O(X/d^2)$. For odd $uv$, use odd $d$ and both inner variables odd; the leading term of the inner count is one quarter as large, and the odd Möbius sum is $4/[3\zeta(2)]$. So odd products contribute $X\log X/[3\zeta(2)]+O(X)$ and even products twice that leading term.

For equal weights, use $X=H$ on odd products and $X=2H$ on even products, and divide by two to keep $u>v$. Each progression uses $X=\sqrt H$ and the same factor of one half. The fixed ratio strip $1<u/v\le2+\sqrt3$ removes only $O(X)$ pairs in the mixed-sign branch: both coordinates in the strip are $O(\sqrt X)$. This yields the stated asymptotics.

Exact reduced-fraction replay gives the three counts $(1,0,0)$ at $H=1$, $(318,11,7)$ at $H=100$, and $(55093,179,139)$ at $H=10{,}000$, with no collisions between branches. These counts concern torsion parameters, not Mordell–Weil ranks of the other fibers.
