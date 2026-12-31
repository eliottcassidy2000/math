# Simultaneous repairs on the lists of 46

**PROVED conditional on distinct completions with the same erased data, with a FINITE-EXACT inequality check.** Two distinct degree-57 Moore completions fixing the same labeled tree, four erased branches, their internal matchings and their exterior incidence must replace at least
$$
                    \boxed{D\ge8600}
$$
old edges among the 53 retained branches. If each site loses at most six neighbors, **$D\ge8799$** by an analytic argument. These improve [the previous bounds of 8400 and 8707](../cassidy_six_20261229/SIX.md). Neither existence nor attainment is asserted. Angular information can be imposed separately.

## Which endpoint repairs each loss?

Use the [same notation and five-coordinate test](../cassidy_near_zero_20261229/LATIN.md). On the $n=2968$ exterior sites let $L=C+B$ and $L'=C+R$ be the old and new adjacencies, with common, removed and added edges. Write $C(p),B(p),R(p)$ for neighbor sets, $d_p=|B(p)|=|R(p)|$ and $D=|E(B)|$. The sets $X,Y,U$ of sites with $d=5$, $d\ge6$ and $d=0$ exhaust the exterior. Write $x,y,u$ for their sizes and $k=x+y$. No changed edge joins two sites of $X$. For $p\in Y$ put
$$
 h_p=d_p-6,\quad a_p=|B(p)\cap X|,\quad s_p=|C(p)\cap X|,
 \quad r_p=|L(p)\cap X|=s_p+a_p .
$$
Extend $h$ by zero elsewhere. Put $H=\sum h_p$, $S=\sum_Y s_p$. Then $\sum_Y a_p=5x$ and $2D=6k-x+H$. Write $u_p=|C(p)\cap U|$ for every site and $e_X,e_Y$ for the numbers of edges from the respective classes to $U$.

For an oriented lost edge $vp$, write $o_{vp}=1$ when its unique new two-step replacement starts from $v$ with an added edge, and zero otherwise. We have $o_{vp}+o_{pv}\ge1$, since two common edges would make an old triangle. At $v\in X$ one has $o_{vp}=0$. In fact exactly five members of $R(v)$ share one of the five fixed outside coordinates with $p$ and so are neither adjacent to $p$ nor joined to it by a two-step exterior path. Thus
$$
                  c_{vp}=d_v-5-o_{vp}\ge0
$$
bounds the number of choices left in $R(v)$ that can share a new exterior neighbor with $p$. A member used to repair $vp$ itself is adjacent to $p$ and cannot serve again by triangle exclusion.

**Simultaneous repair inequality.** For every $p$ with $d_p>0$,
$$
 (d_p-5)|C(p)\cap X|+d_p u_p\ \le\ \sum_{v\in B(p)}c_{vp}.          \tag{1}
$$

Fix $z\in C(p)\cap(X\cup U)$ and consider all old paths $v,p,z$ with $v\in B(p)$. They must be repaired in the exterior, since the outside contacts are fixed. Count first the repairs by a direct addition $zv$ or by $z,t,v$ with $zt$ added and $tv$ common. Each uses a different member of $R(z)$. Indeed two old neighbors $v,v'$ of $p$ cannot have another old common neighbor $t$, and if $t=v$ the other old edge $tv'$ gives an old triangle. There are at most $d_z$ such repairs. Each other repair starts from $v$ via some $q\in R(v)$ and continues to $z$, so $q,p$ share $z$ in the new graph. For fixed $v$ each such $q$ can serve at most one $z$ by exclusion of quadrilaterals. Summing proves (1). In particular, each $z\in C(p)\cap U$ requires this latter type for **every** $v\in B(p)$, so $u_p\le c_{vp}$ for each such $v$.

## Five simultaneous bijections

If $p\in X$ and all five $v\in B(p)$ have degree of change six, then $o_{vp}=1$ and every $c_{vp}=0$. Now take **any** $z\in C(p)$. The same proof forces every repair to be direct or to go from $z$ via an added edge and then a common one. For each $v$ there is one direct partner $q_v\in C(p)\cap R(v)$ repairing $vp$, uniquely by girth. Hence the five [bijections of 46 contacts](../cassidy_six_20261229/SIX.md#setup-and-a-forced-matching) extend to maps
$$
          f_v:C(p)\longrightarrow C(v)\cup\{v\},\qquad
          f_v(q_v)=v,\quad f_v(z)\in R(z).
$$
Each map is bijective since repeating a value for different $z$ would yield a new quadrilateral through $p$. For each fixed $z$, the five values are distinct by the old quadrilateral and triangle argument in (1). They exhaust $R(z)$ at $z\in X$ and leave one unused member at $d_z=6$.

In fact when all changes have degree at most six, each $p\in C(z)\cap X$ at a degree-six $z$ forces one distinct $v\in B(z)\cap Y$ with $o_{vz}=0$, hence $o_{zv}=1$. To see this, apply (1)'s proof centered at $z$ with endpoint $p$. At most five of the six paths can use a direct addition or an addition from $p$ followed by a common edge. Each remaining path costs a unit of $c_{vz}$, which is at most one and vanishes unless $v\in Y$ and $o_{vz}=0$. Distinct $p$ cannot spend the same unit. If any untouched contact meets $z$, it costs six units. Thus
$$
                 a_z+s_z+6u_z\le\sum_{v\in B(z)}o_{zv}\le6 .
$$
All these statements also hold with the graphs interchanged.

## Two global inequalities

Sum (1) over all moved centers. On the right each $v$ contributes $d_v(d_v-5)$ before subtracting at least one per removed edge. This gives
$$
 S+6e_Y+5e_X+\sum_Y h_p(s_p+u_p)
     \le6y+7H+\sum_Y h_p^2-D .                                     \tag{2}
$$
The [exterior spectral bound](../cassidy_near_zero_20261229/LATIN.md#first-restrict-the-number-of-touched-vertices) puts the nonconstant spectrum in $[-8,7]$. Thus every $j$-set has boundary at least $45j(n-j)/n$. The cuts of $X,U$ have sizes $S+5x+e_X,e_X+e_Y$. With $h_p\le46$, (2) implies
$$
 45\big(x(n-x)+4uk\big)/n+D-5x\le6y+53H .                           \tag{3}
$$

If $H=0$ then $e_X=0$ by $u_p\le c_{vp}$. Put $w=x+6u$. Using both cuts in (2) gives
$$
 45\big(x(n-x)+6uk\big)/n\le6y-D+5x=D=3n-w/2.
$$
Since $5x\le6y$, we have $D\le6y$ with $y>0$. Both $n-x$ and $k$ are at least $y$, so $w\le6n/45<396$. Therefore $45w(n-w)/n+w/2\le3n$. Its left side is increasing here and fails the bound at $211$, so $w\le210$. This proves $D\ge8799$.

## Localizing the high-degree sites

For $p\in Y$, only $v\in B(p)\cap Y$ can contribute to (1), each at most $1+h_v$. Consequently
$$
 r_p+6u_p-6+h_p(s_p+u_p-1)\le\sum_{v\in B(p)\cap Y}h_v .
$$
For $s_p+u_p\ge1$ drop the $h_p$ term. Otherwise $r_p=a_p$. In either case, for integers $0\le m\le6$, $2\le t\le46$ and $F_t(l)=\min([l-6]_+,t)$,
$$
 \sum_{p\in Y} F_t(r_p+mu_p)
 \le \sum_{v\in Y}
 \left((6+h_v-a_v)\min(h_v,t)+\min([a_v-6]_+,t)\right).              \tag{4}
$$
Here truncation of a sum of nonnegative terms is at most the sum of their truncations. Each $v$ has exactly $6+h_v-a_v$ removed neighbors in $Y$. Truncation limits the benefit of concentrating a large excess $H$ at a few sites.

The summand on the right vanishes at $h=0$. For $1\le h\le46$ and $0\le a\le6+h$ it is at most
$$
                  (t+6)h-(t+5)\max(a/7,a-6),
$$
as checked on these integers in the certificate. Thus the right side of (4) is bounded by $(t+6)H-(t+5)P$ with $P=\sum_{h_v>0}\max(a_v/7,a_v-6)$.

For the opposite bound take $f=L(\mathbf1_X+m\mathbf1_U)$ with mean $M=52(x+mu)/n$. The spectral estimate gives
$$
   \sum_p(f_p-M)^2\le W=64\big(x+m^2u-(x+mu)^2/n\big).
$$
When $M>6+t$, put $A=(M-6)^2/t$ if $2t\le M-6$, and $A=4(M-6-t)$ otherwise. Then $F_t(l)\ge t-(l-M)^2/A$ for all real $l$. In the first case the parabola passes through $(6,0)$ with slope at most one, and in the second it is tangent to $l-6$ between $6$ and $6+t$. In both cases it is nonpositive up to $6$ and bounded by $t$ everywhere. Since $f_p=r_p+mu_p$ on $Y$, (4) forces
$$
                       ty-W/A\le(t+6)H-(t+5)P .                     \tag{5}
$$

## Controlling the boundary and the penalty

Write $g=6y+H-5x$ and let $b_X,b_Y$ count moved sites in the respective classes touching $U$. Use the [untouched boundary lemma](../cassidy_near_zero_20261229/LATIN.md#the-boundary-of-the-untouched-set), whose proof applies for $0\le u<n$, to obtain
$$
 b_X+b_Y\ge b=\left\lceil u\left(105^2/(205+4u)-1\right)\right\rceil.
$$
Every site touching $U$ has only removed neighbors in $Y$ by $u_p\le c_{vp}$. Hence $6b_Y\le g$ and $6(b-x)\le g$. At $p\in X$ touching $U$ all five removed neighbors have $h_v>0$ since $o_{vp}=1$. Therefore
$$
                       P\ge5b_X/7\ge5(6b-g)/42.
$$

When $2x\ge n$, also $P\ge5(x-y)-119-\lfloor H/10\rfloor$. Indeed $a_v\ge6$ implies $s_v=0$ by the [unchanged-contact injection](../cassidy_near_zero_20261229/LATIN.md#how-the-unchanged-contacts-constrain-the-squares). The old count $r_v=a_v\le6+h_v$ then costs at least $400-40h_v$ in the variance about $52x/n\ge26$. This variance sums to at most $64n/4=47488$. Thus at most $119+H/10$ sites have $a_v\ge6$. Sum $a_v\le5+\mathbf1_{a_v\ge6}+[a_v-6]_+$ and use integrality of $\sum [a_v-6]_+\le P$.

Finally let $b_2$ lower bound the number of moved sites with $u_p\ge2$. Use zero for $52u\le n$, and otherwise take
$$
 b_2=\max\left(0,\left\lceil\frac{n(52u-n)^2}{64uk+(52u-n)^2}\right\rceil-u\right).
$$
Indeed $u_p-1$ sums to $52u-n$ and its squares sum to at most $(64uk+(52u-n)^2)/n$ by the spectral bound. Apply Cauchy–Schwarz on its positive entries and remove up to $u$ untouched sites. Each removed neighbor of those moved sites has $h_v\ge1$ by $u_p\le c_{vp}$. Counting incidences gives
$$
                6b_2-\min(x,b_2)\le\sum_{h_v>0}d_v\le7H.
$$

## Exact elimination at 8599

The [checker](check46.py) uses integer operations and rational numbers throughout. Run from this directory and compare with [the output](check46.out).

`python3 -B check46.py | diff -u check46.out -`

* For $1\le k\le2780$, the first 32 multipliers of the [earlier interval test](../cassidy_near_zero_20261229/LATIN.md#first-restrict-the-number-of-touched-vertices) still give strictly positive margins at $D\le8599$. This checks 37,600 interval and degree-pair combinations.
* For $0\le u\le187$ and $0\le x\le\lfloor8599/5\rfloor$, use $y=n-u-x$ and substitute $H_0=2\cdot8599-6k+x$ for $H$. This covers all cases since each removed edge meets at most one site in $X$. Require $H_0,g\ge0$, both boundary inequalities and (3). Substitution of $8599$ for $D$ in (3) is safe since $53H-D$ increases with $D$. All other upper bounds increase and the lower bounds for $P$ only decrease upon raising $H$.
* Of 323,360 pairs, 164,737 reach (5). For each, some $0\le m\le6$ and $2\le t\le46$ with $M>6+t$ strictly violate it, even with $P$ replaced by the maximum of zero and its applicable lower bounds. This excludes every $D\le8599$.
