# Charging the rows that actually witness a discrepancy

**PROVED with FINITE-EXACT integer elimination.** For every legal four-branch chart and every field point with the hypotheses of [the first gap theorem](GAP.md), a nonbinary point satisfies
$$
                        \boxed{\mathcal E\ge171518.}
$$
Thus $\mathcal E<171518$ forces a graph at exactly 154336. The test now covers the whole range of the rank argument through 120 exceptional rows. Equality at the lower bound for nonbinary points is not asserted.

## Choose one row and orient the discrepancies

Keep $G,B,Y,F,Z,h,v_i,t_i,C_c$ from [GAP](GAP.md). Here $Y$ always means the bad square of the lifted adjacency. Suppose
$$
       0<D=(\mathcal E-154336)/71\le240 .
$$
If $Z=0$, Sections 4 and 5 there still apply since $h\le120$ and the last eigenvalue would have absolute value below 140. We need only exclude a nonzero column of $Z$.

Choose a wrapped column $c$ of minimum size $s=|C_c|$, write $C=C_c$, and take $I=\operatorname{supp}Z_{*,c}$ of size $r$, $V=\sum_{j\in I}v_j$. Use (1)–(4) there with $\Delta=240-2h$. The same [first screen](check_energy.py) leaves just **1,391** tuples $(h,s,r,V,q)$, of which 750 have $r=1$ and 641 have $r=2$. In the first screen (4) only has to hold for some $u$. We now choose the row defining that maximum.

Choose $i\in I$ minimizing $v_i$, preferring a member of $C$ on a tie. If $r=2$, denote the other index by $i'$. Among the $57-v_i$ good columns through $i$ at most one contains $i'$ by pair uniqueness. Thus we may choose $q$ columns $d$ through $i$ avoiding the other index, where
$$
 q=57-V\ (r=1),\qquad q=\lceil56-V/2\rceil\ (r=2).
$$
These equal the counts in the first screen. In particular (4) applies to $u=\max_{j\in C}|Y_{ij}|$ for **this** $i$. For each chosen column,
$$
            \sum_{j\in C} Z_{j,d}=Z_{i,c}\ne0
$$
by symmetry of $B^tZ$. Choose a witness $j(d)\in C$ with the same sign as the right side. Thus its sum of $Y$ over $C_d$ has that sign and magnitude at least 70. Write $a$ for the number witnessed by $i$ itself, $b=q-a$. Let $\epsilon$ indicate $i\in C$, and $\epsilon'$ indicate $i'\in C$ (zero if absent). In particular $a=0$ if $\epsilon=0$.

## A few witnesses cannot use the budget of the entire column

Put $l=\max(0,V-52(r-1))$, a lower bound for every $v$ on $I$. Define
$$
       H=h-s-l\epsilon,\qquad N=h-1-a(s-1).
$$
For $b>0$ suppose $p$ distinct rows other than $i$ witness the $b$ remaining sums, with positive multiplicities $n_1,\ldots,n_p$. On adding those sums with their common sign, column $i$ has coefficients of magnitude $n_j$. All other entries have coefficient of magnitude one, in at most $N$ positions, since the $C_d$ with $i$ removed are disjoint and the first $a$ have already used at least $a(s-1)$ slots. Hence the sum of squared norms of those $p$ rows is at least
$$
    L_p=\left\lceil\frac{4900b^2}{N+(b-p+1)^2+p-1}\right\rceil .
$$
This is Cauchy with $\sum n_j^2$ maximized by concentrating all surplus on one row. Those $p$ rows have total $v$ at most $H$ by the column bound for $C$. Therefore they consume at least
$$
 M=\max\left(0,\min_{1\le p\le\min(b,s-\epsilon)}
          \left[\left\lceil\frac{L_p-H}{71}\right\rceil-2p\right]\right)
$$
units of $\Delta$. Use $M=0$ if $b=0$. When $i'$ exists outside $C$ its separate cost is at least $g-2$, with $g=\max(2,\lceil(4900/s-52)/71\rceil)$. We now have
$$
      \|Y_{i,*}\|^2\le R=52+71(2+\Delta-M-\mathbf1_{r=2,\epsilon'=0}(g-2)).
$$

## The row sum has a sign

At least $l+1$ branches contain bad leaves since every wholly good branch sends a good contact to $i$. Each affected branch contains at least two bad leaves. Thus there are at most $e=h-2(l+1)$ leaves beyond that minimum. Any affected branch whose parent column wraps has at least $s$ bad leaves. When $s>2$ such branches together hold at most
$$
                         W_*=e+2\lfloor e/(s-2)\rfloor
$$
bad slots. Outside these branches each sum of the bad row over a branch is zero or one by the parent equation $YB=F+71Z$. At most 52 can contribute one. Hence $|\sum_j Y_{ij}|\le52+\sqrt{RW_*}$.

For the $a$ columns witnessed by $i$, the diagonal entry vanishes and their remaining sets are disjoint. They contribute at least $70a$ to **the same sign** of this row. Twice the mass of either sign is bounded by the absolute row sum plus the absolute-entry sum. We obtain
$$
                       140a\le52+\lfloor\sqrt{RW_*}\rfloor+\lfloor\sqrt{Rh}\rfloor .
$$
The sign choice above is what makes this stronger than a bound using only absolute values.

## Large entries force large missing degrees in their own columns

If $r=2$ and $e<2(s-2)$, then $i,i'$ are in the same branch. Otherwise their two distinct parent columns would both wrap since each meets $I$ once, consuming at least $2(s-2)$ extra leaves. Write $\delta=1$ in that forced case and zero otherwise. Then $Y_{ii'}=0$ whenever $\delta=1$. Delete $i$ from $C$ if present and also $i'$ if present and forced into the same branch. There are
$$
        n=s-\epsilon-\delta\epsilon'\quad\text{slots left, with total }v\le P=H-l\delta\epsilon'.
$$
Their magnitudes $x_j=|Y_{ij}|$ sum to at least 70, so $nu\ge70$ and $n\ge2$. Their squares cost at least
$$
       A=u^2+\left\lceil\frac{(70-u)^2}{n-1}\right\rceil .
$$

For each remaining $j$, its $56-v_j$ other good columns meet $C$ only at $j$. Off $j$ their supports are disjoint. On each, the entries of row $i$ apart from $Y_{ij}$ have absolute sum at least $(x_j-1)_+$, since $Y_{ij}$ lies in $[-35,35]$ and the target sum is 0 or 1 modulo 71. The whole row outside $C$ has absolute sum at most $z=\lfloor\sqrt{(R-A)(h-s)}\rfloor$. Therefore
$$
                (56-v_j)(x_j-1)_+\le z .
$$
Define $f(x)=0$ for $x\le1$ and $f(x)=\max(0,56-\lfloor z/(x-1)\rfloor)$ otherwise. The largest and second largest entries force degrees at least $m_1=f(u)$ and $m_2=f(\lceil(70-u)/(n-1)\rceil)$. Thus $m_1+m_2\le P$. Summing the displayed inequality over all but a largest entry gives
$$
               56(70-u-(n-1))\le(n-1)z+(P-m_1)(u-1).
$$
Finally with $m$ the lower bound for the number of wrapped columns from (3) in GAP, the incidence budget requires
$$
 m s(s-2)+m_1(m_1-1)+m_2(m_2-1)
   +\begin{cases}
        \lceil V(V-r)/r\rceil &\delta=1,\\
        l(l-1)&\delta=0
     \end{cases}
 \ \le\ h(h-58).
$$
In the first case both support rows were excluded from the two largest entries. In the second case we count only $i$, so even if $i'$ supplies one of those two entries no term is charged twice.

## Exhaustion and endpoint

Run `python3 -B check_rows.py`. The [checker](check_rows.py) takes all 1,391 first-screen tuples and tests every $u$ from the first passing value up to its symmetric cost cap, even when (4) fails again. It includes both membership bits where available and $0\le a\le q\epsilon$. The tie rule excludes $\epsilon=0,\epsilon'=1,V=104$ since both degrees must then equal 52. All choices fail. The [output](check_rows.out) records counts by first rejection. Hence no column wraps. The rank and trace argument now excludes $0<D\le240$. Evenness gives $D\ge242$ at a nonbinary point, as claimed.

The argument is uniform in the prescribed matchings. It uses only requirements on their overlaps. When $D=0$ there are no bad rows to which these inequalities can be applied. A separate existence or exclusion argument at the exact score is still needed.
