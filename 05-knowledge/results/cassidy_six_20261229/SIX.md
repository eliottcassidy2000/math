# Accounting for every degree-six repair

**PROVED conditional on distinct completions with the same erased data, with a FINITE-EXACT inequality check.** In the [fixed-incidence comparison](../cassidy_near_zero_20261229/LATIN.md) the number $D$ of old exterior edges replaced satisfies
$$
                                \boxed{D\ge8400}.
$$
If each row loses at most six neighbors then **$D\ge8707$**. The second bound is analytic. Consequently a trade of size 8400 through 8706 would require at least one row losing seven or more neighbors. This holds for arbitrary pairs, without conditions on their angular readings. No construction at either bound is claimed.

The mechanism is that the sixth possible repair is used up completely whenever a degree-six endpoint faces a degree-five endpoint. This gives an exact matching between two sets of 46 unchanged contacts. The main inequality counts how those matchings can overlap.

## Setup and a forced matching

Use the same labeled tree, four erased branches, erased internal edges and exterior incidence as in the [prior distance theorem](../cassidy_same_shells_20261229/TRADES.md). Write the two exterior adjacencies as $L=C+B$, $L'=C+R$ with common, removed and added edges. Write $C(p),B(p),R(p)$ for neighbor sets and $d_p=|B(p)|=|R(p)|$. Retain the [Latin square notation](../cassidy_near_zero_20261229/LATIN.md):

* $X,Y,U$ are the sites with $d=5$, $d\ge6$, $d=0$, respectively. Their sizes are $x,y,u$, and $x+y+u=n=2968$.
* No changed edge has both ends in $X$. At $p\in Y$ put $a_p=|B(p)\cap X|$, $b_p=|R(p)\cap X|$, $\gamma_p=(a_p+b_p)/2$, and $h_p=d_p-6$. Put $H=\sum_Y h_p$. We have $\sum_Y a_p=\sum_Y b_p=5x$ and $2D=6(n-u)-x+H$.
* Write $s_p=|C(p)\cap X|$ for $p\in Y$, $S=\sum_Y s_p$ and $e_X,e_Y$ for the numbers of edges from the indicated sets to $U$. Each untouched edge belongs to $C$.

For $p\in B(v)$ exactly five members of $R(v)$ already share one of the five outside coordinates with $p$. These five can neither be adjacent to $p$ nor have a common exterior neighbor with it. At a vertex $v$ of changed degree six, the sixth member is therefore uniquely determined for each $p$. These exceptional pairs form a perfect matching between the two lists.

Suppose $d_v=6$, $p\in B(v)\cap X$. The exceptional partner $q\in R(v)$ of $p$ must be in $C(p)$ by the replacement path for $vp$ from [the square argument](../cassidy_near_zero_20261229/LATIN.md#a-latin-square-forces-a-defect-at-the-other-end). Then $R$ gives a **perfect matching**
$$
                        C(v)\longleftrightarrow C(p)\setminus\{q\}.
$$
Indeed for every $t\in C(v)$ the old path $p,v,t$ must be repaired through $C(p)\cap R(t)$, by the [unchanged-contact injection](../cassidy_near_zero_20261229/LATIN.md#how-the-unchanged-contacts-constrain-the-squares). The partner cannot equal $q$, since that would give a new triangle with $t,v$. Two $t$ cannot use the same partner, by girth. The two sets have size 46, and a second possible partner for one $t$ would give two new common neighbors of $p,t$.

## Counting uses of the sixth position

Orient the comparison so $B$ denotes removals. For $v\in Y$ count the old paths
$$
               v,p,z,\qquad p\in B(v),\quad z\in C(p)\cap(X\cup U).
$$
The endpoints $z$ are distinct. In the new graph the path must be repaired in one of two ways.

1. A new route starts with an added edge $vq$. In this case $q$ and $p$ have the common exterior neighbor $z$ in the new graph. Thus $q$ is one of the $d_v-5$ options sharing no outside coordinate with $p$. Each such $q$ can serve at most one $z$ for that $p$. If $p\in X$, one option already repairs $vp$ itself by an edge common to $q,p$, precluding such a $z$. The available count then falls to $h_v$.
2. The new route is a direct added edge $vz$, or starts with a common edge $vt$ followed by an added edge $tz$. Both alternatives require $z\in X$. In the latter alternative $t\in Y$ since changed edges never join two sites of $X$. The number of available routes is thus at most $b_v+\sum_{t\in C(v)\cap Y} b_t$.

There is no outside repair because the outside data are fixed. In the first case an additional upper bound per $p$ is $r_p=|L(p)\cap(X\cup U)|$, simply by counting the original endpoints. Thus in either type of $p$ we can deduct $[h_v-r_p]_+$ from its first-case allowance. Define
$$
                       \Lambda_B=\sum_{v\in Y}\sum_{p\in B(v)}
                                      [h_v-r_p]_+ .
$$
Direct summation gives
$$
 \sum_{p\in Y} (d_p-a_p)(s_p+|C(p)\cap U|)+235x-5S
 \le \sum_{v\in Y}\Big(d_v(d_v-5)-a_v+b_v(47-h_v-s_v)\Big)-\Lambda_B .
$$
For the left side, every $p\in X$ has five removed neighbors in $Y$ and $47-|C(p)\cap Y|$ common contacts in $X\cup U$. For the right side a vertex meeting $U$ has $a_v=b_v=0$ by the unchanged-contact injection, so the contribution $b_v|C(v)\cap U|$ vanishes.

Average with the reversed comparison, defining $\Lambda=(\Lambda_B+\Lambda_R)/2$ with $L'$ in the reversed $r_p$. Using $d_v=6+h_v$, this proves
$$
 \boxed{S+5x+\sum_{v\in Y}d_v|C(v)\cap U|
       +\sum_Y h_v(s_v+\gamma_v)+\Lambda
           \le 6y+7H+\sum_Y h_v^2.}                               \tag{1}
$$

## Consequences for the cuts

The [earlier spectral estimate](../cassidy_near_zero_20261229/LATIN.md#first-restrict-the-number-of-touched-vertices) places the nonconstant spectrum of $L,L'$ in $[-8,7]$. In particular every $j$-set has boundary at least $45j(n-j)/n$. The boundaries of $X$ and $U$ have sizes $S+5x+e_X$ and $e_X+e_Y$. Also
$$
                         5e_X\le\sum_Y\gamma_v h_v.
$$
In fact for every removed edge $vp$ with $p\in X$, its $|C(p)\cap U|$ untouched contacts consume distinct options out of the $h_v$ positions above, or equivalently apply (1) of [the previous argument](../cassidy_near_zero_20261229/LATIN.md#a-latin-square-forces-a-defect-at-the-other-end). Sum and average the two colors.

If $H=0$, then $e_X=0$. The two cuts and (1) give
$$
       45\big(x(n-x)+6u(n-u)\big)/n\le6y .
$$
Both $n-x$ and $n-u$ are at least $y>0$. Hence $x+6u\le6n/45<396$, so $2D=6n-(x+6u)$ gives $D\ge8707$.

For the general case put
$$
              V_j=45\big(x(n-x)+j u(n-u)\big)/n.
$$
The two cuts and (1) give, using $d_v\ge6$ on $Y$,
$$
 V_j+\frac{4-j}{5}\sum_Y\gamma_v h_v+\Lambda
       \le6y+7H+\sum_Y h_v^2,\qquad j=2,4.                          \tag{2}
$$

## The high-degree cost

Suppose $D\le8399$. Write $Z=\{v\in Y:h_v\ge35\}$ and $z=|Z|$. Use
$w=\max(24,52(x+u)/n)$. The variance of $r_p$ about its mean $52(x+u)/n$ is at most $64(x+u)y/n\le47488$ when summed over all exterior sites. Each site $p$ occurs in the lists $B(v)$ for $v\in Z$ with multiplicity $m_p$. Then $\sum m_p^2\le52z+z(z-1)$ by the single common neighbor bound. Cauchy–Schwarz, first on each color separately, gives
$$
 \Lambda\ge\sum_{v\in Z}(h_v+6)(h_v-w)-\sqrt{47488z(51+z)} .
$$
Write $E=\sum_Y[\gamma_v-6]_+$. For $0\le h<35$, $0\le\gamma\le h+6$,
$$
 h(46-h)+\tfrac25 h\gamma\ge12h+10[\gamma-6]_+.
$$
This follows by checking the endpoints $0,6,h+6$. For $h\ge35$, $\tfrac25 h\gamma$ alone covers the last term. In addition
$$
  h(46-h)+(h+6)(h-w)=(52-w)h-6w.
$$
Thus (2) for $j=2$ implies
$$
 V_2\le6y+41H-10E-z\big(35(40-w)-6w\big)+\sqrt{47488z(51+z)}        \tag{3}
$$
when $w\le40$.

We have $E\ge5x-6y$. If $2x\ge n$, each vertex with $\gamma_v>5$ has $s_v=0$ by the unchanged-contact injection in one color. Its old number of neighbors in $X$ is at most $6+h_v$ while the mean is at least 26. The variance bound on this count is at most 47488. Each such vertex costs at least $400-40h_v$ of it. There are at most $119+H/10$ such sites. Since $\gamma_v\le5+\mathbf1_{\gamma_v>5}+[\gamma_v-6]_+$, this also gives
$$
                   E\ge 5(x-y)-119-H/10\qquad(2x\ge n).             \tag{4}
$$

## Finite elimination

The [exact checker](check_six.py) uses integers and rational numbers. The following are its universes and inequality choices.

* For $1\le k=n-u\le2780$, use exactly the [previous interval test](../cassidy_near_zero_20261229/LATIN.md#first-restrict-the-number-of-touched-vertices), with its first 32 multipliers. The 1,175 unordered degree pairs on each interval still certify the higher cutoff 8399.
* For $0\le u\le187$ and $0\le x\le\lfloor8399/5\rfloor$, set $y=n-u-x$. The bound on $x$ holds because every removed edge touches at most one vertex of $X$. The script uses $H_0=2\cdot8399-6(n-u)+x$ in every upper bound for $H$. Necessarily $H_0\ge0$, $5x\le6y+H_0$ and $V_4\le6y+53H_0$ by (2) and $h_v\le46$.
* For the same pairs, write $b_X,b_Y$ for the numbers of vertices in those classes touching $U$. Use the [previous boundary lower bound](../cassidy_near_zero_20261229/LATIN.md#the-boundary-of-the-untouched-set)
$$
    b_X+b_Y\ge u\left(\frac{105^2}{205+4u}-1\right).
$$
All removed neighbors of the $b_X$ sites have $h_v\ge1$. For $1\le h\le46$,
$h+6\le(164h-3h^2)/23$ by $(h-1)(46-h)\ge0$. From $5b_X\le\sum_{h_v\ge1}d_v$ and (2) for $j=4$,
$$
     b_X\le(185H+18y-3V_4)/115,\qquad b_Y\le(6y+H-5x)/6.
$$
The second estimate counts removed incidences in $Y$ outside the $5x$ contacts with $X$.
* For every surviving pair the checker verifies $w<40$. It tries all integers $0\le z\le\lfloor H_0/35\rfloor$ in (3), using the maximum of the applicable lower bounds for $E$ including zero and (4). Substituting $H_0$ only weakens these requirements. The checker compares squares only for positive gaps. None of the 47,213 triples remains.

Run the checker from this directory to reproduce [the output](check_six.out).

`python3 -B check_six.py | diff -u check_six.out -`
