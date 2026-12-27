# A uniform energy gap through 224 units of excess

**PROVED with finite integer inequalities.** Fix any legal four-branch chart. Let $X$ on the branch contrasts over $\mathbb F_{71}$ be symmetric with zero diagonal blocks, agree with the 218 prescribed matchings there, and satisfy $X^2+X=56I$. Extend on branch constants by $J_{57}-I_{57}$. Score the 2,968 by 2,968 exterior block by the sum $\mathcal E$ of squares of its **ordered** entries represented in $[-35,35]$.

Either these representatives are a genuine Moore completion of score 154336, or
$$
                         \boxed{\mathcal E\ge170382.}
$$
This extends the [previous threshold of 167400](../moore57_projection_20261227/ENERGY.md). It is a bound on **nonbinary** points. It does not exclude the exact score, or claim attainment of the upper endpoint.

## 1. Where reduction modulo 71 loses information

Adjoin the root and parents. A good vertex has a binary row, a bad one does not. Suppose that $D=(\mathcal E-154336)/71$ is positive and at most 224. It is even by symmetry, zero diagonal and odd modulus. Each bad vertex is exterior and its row costs $71t_i$ in excess with $t_i\ge2$ by [the one-row argument](../moore57_projection_20261227/ENERGY.md#the-gap-in-one-row). Good rows have their prescribed degrees since each block is shorter than 71. Thus $D=\sum t_i$ and the number $h$ of bad vertices is at most 112. The previous proof already excludes $h\le91$ independently of their costs.

Order the integer adjacency good then bad and write
$$
               G=\begin{pmatrix}A&B^t\\B&Y\end{pmatrix}.
$$
Here $Y$ denotes the **bad submatrix**, without a Fibonacci change. Good pairs satisfy the integer equation exactly since their route counts are below 71. Put $C_c=\{j:B_{jc}=1\}$, $b_c=|C_c|$ for good $c$. For bad $i$ let $57-v_i$ be its number of good neighbors. At most one good neighbor lies in each other branch since two good leaves there already share a parent. The selected branches and the parent give five, so $0\le v_i\le52$.

By the [rectangular identities](../moore57_overlap_20261227/COMPLETE.md#2-the-overlapping-equations-force-the-image-of-every-known-column),
$$
 F=J-B(I+A)\text{ is binary},\quad B^t F=F^t B,\quad
 F^t\mathbf1=B^t v,\qquad \sum_{j\in C_c}v_j\le h-b_c.
$$
The inequality uses that $F_{jc}=0$ on $C_c$. No pair of bad vertices occurs in two columns by the good-pair equation. Write $Z=(YB-F)/71$, an integer matrix. Call a column wrapped if its column in $Z$ is nonzero. A singleton $C_c=\{i\}$ would force the whole column $Y_{*,i}$ binary, impossible. Hence $b_c$ is zero or at least two. In particular each branch with bad leaves contains at least two, by considering its parent. We use
$$
 \sum_i v_i(v_i-1)+\sum_c b_c(b_c-2)=h(h-58)=W,\qquad
 \sum_jY_{ij}^2=v_i+71t_i .                                      \tag{1}
$$
The first equality is the [incidence budget](../moore57_nonlinear_20261227/NINETY-ONE.md#step-2-real-incidence-space) from the rectangular degrees. The second subtracts good neighbors from the row norm.

## 2. A wrapped column forces many others

Assume there is a wrapped column $c$ of smallest size $s=b_c$. Necessarily $2\le s\le56$. Let $I$ be the support of $Z_{*,c}$, $r=|I|$, $V=\sum_{i\in I}v_i$, $\Delta=224-2h$. For every $i\in I$,
$$
             \left|\sum_{j\in C_c}Y_{ij}\right|\ge70.
$$
Cauchy gives $t_i\ge g=\max(2,\lceil(4900/s-52)/71\rceil)$, so $r(g-2)\le\Delta$.

If $t_i=2$ the exterior row has squared norm 194 and all 52 block sums equal one over the integers. Indeed a changed sum has absolute value at least 70 and costs at least 98 by integer balancing. Two such blocks would already cost 196. A lone change must be an even multiple of 71 by parity and would cost at least $141^2/56>194$. Hence the sum of the bad part of this row is $v_i$. A sum $\le-70$ on $C_c$ would cost at least $210-2s$ squares there by $n^2\ge3|n|-2$ on integers and $70+v_i$ elsewhere. This exceeds $142+v_i$. A positive wrap requires at least 71 there, costing at least $213-2s+71-v_i$ in total. Thus $v_i\ge71-s$. At most $\Delta$ rows have $t_i>2$, so
$$
      \max(0,r-\Delta)(71-s)(70-s)\le W,\qquad V(V-r)\le rW.       \tag{2}
$$

Now $B^tZ$ is symmetric. For $i\in I$, each column $d$ through $i$ with $B_{*,d}^t Z_{*,c}=0$ must bring a different opposite-sign member of $I$. Across $I$ these canceled incidences number at most $\lfloor r^2/2\rfloor$. Therefore, putting
$$
 n=\max(0,57r-V-\lfloor r^2/2\rfloor),\quad q=\lceil n/r\rceil,\quad
 m=\max(q,n-\tbinom r2),
$$
some $i\in I$ has at least $q$ columns $d$ through it with $B_{*,d}^t Z_{*,c}\ne0$. There are at least $m$ distinct such columns in total since each repeated incidence beyond the first on a column can be charged to a different pair from $I$. Symmetry forces **every one** to be wrapped. Their sizes are at least $s$. By pair uniqueness through $i$ and by (1),
$$
 q(s-1)\le h-1,\qquad V(V-r)+rms(s-2)\le rW.                       \tag{3}
$$
For $r=1$, the parent of $i$ is among these wrapped columns. Its branch therefore has at least $s$ bad leaves. Each other affected branch has at least two. A wholly good branch hits every slot in each other branch exactly once by its 56 binary rows and pair uniqueness. Thus $V=v_i\le\lfloor(h-s)/2\rfloor$ if $r=1$.

## 3. Pay for the common slot just once

Fix that $i$. Let $u=\max_{j\in C_c}|Y_{ji}|$. Then $su\ge70$, $u\le35$, and
$$
 u^2\le52+71(2+\lfloor\Delta/2\rfloor).
$$
The last inequality uses symmetry. An entry of magnitude $u$ appears in two different rows since the diagonal is zero. At least one of those rows spends at most half the available extra units.

The entries in column $i$ on $C_c$ cost at least $u^2+(70-u)^2/(s-1)$ squares. For each of the chosen $q$ columns $d$, symmetry gives a $j(d)\in C_c$ with $Z_{j(d),d}\ne0$. Consequently
$$
       \left|\sum_{k\in C_d\setminus\{i\}}Y_{j(d),k}\right|\ge70-u .
$$
The sets of remaining $k$ are disjoint, even if some of the $j(d)$ coincide. These terms occupy at most $h-1$ positions of the rectangle with row set $C_c$, all outside column $i$. Cauchy and the sum of (1) over its rows give the decisive inequality
$$
 u^2+(70-u)^2\left(\frac1{s-1}+\frac{q^2}{h-1}\right)
       \ \le\ 142s+71\Delta+h-s.                                  \tag{4}
$$
In particular no assertion that the chosen $j(d)$ are distinct is needed.

**FINITE-EXACT.** Run `python3 -B check_energy.py`. The [integer loop](check_energy.py) tests $92\le h\le112$, $2\le s\le56$, $1\le r\le h$, $0\le V\le52r$ with the tighter singleton cap, and all permitted $u$. After the preliminary bounds, 5,192,306 tuples fail the partner count, 901 fail the remaining incidence bound, and the last 2,032 fail (4). Hence $Z=0$. [Recorded output](check_energy.out) also identifies a numerical survivor at budget 226. Passing these necessary inequalities alone constructs no matrix.

## 4. An exact mixed equation leaves at most one exceptional direction

This part works for $h\le120$ whenever $Z=0$. Every parent column now gives the exact block sums on its branch, so $G\mathbf1=57\mathbf1$. The integral residual
$$
                   R=(G^2+G-56I-J)/71
$$
is supported on the bad square, with diagonal $t_i>0$ there. It commutes with $G$, hence its bad block kills $B$. Thus $K=\ker_{\mathbb R}B^t$ has a vector nonzero in every position. Indeed it contains the bad columns of $R$, and their nonzero diagonal entries exclude containment in any coordinate hyperplane. A finite union of proper hyperplanes cannot cover a real space.

Every nonzero member of $K$ has support at least **96**. If its positive and negative support sizes are $p,k$, each sign needs at least five partners of the other sign by the five good contacts, all distinct by pair uniqueness. Write $a=p+k$. At positive slots $v_i\ge57-k$ and at negative slots $v_i\ge57-p$. For $10\le a\le95$, the average $v_i$ there is at least $57-2pk/a\ge57-a/2$. Jensen and (1) give
$$
       120\cdot62\ge W\ge a(57-a/2)(56-a/2).
$$
The positive product on the right is log-concave on this interval, with both endpoint values larger than 7440. This proves the support bound.

Suppose $\dim K\ge2$. Group its nonzero coordinate functionals by proportionality. Killing one class still leaves a nonzero vector, so each class has size at most $h-96\le24$. Let $E$ count size-two columns. Each such column pairs opposite functionals and each pair occurs at most once. Thus a class of size $a$ gives at most $a^2/4$ of them and $E\le6h$.

Conversely take the signs of a full-support member of $K$. Each nonempty column uses both signs, hence at least $b_c-1$ opposite pairs. All those pairs are distinct across columns. Since $3(b_c-1)\ge2b_c-\mathbf1_{b_c=2}$ on nonempty columns,
$$
                  3h^2/4\ge2\sum_c b_c-E .
$$
But the mean $v_i$ is strictly below 9 by (1), since $9\cdot8>62$. Thus $\sum b_c>48h$, giving $E>96h-3h^2/4\ge6h$, a contradiction. It follows that $R$ has rank one.

## 5. The last eigenvalue cannot lift

The image of $R$ is orthogonal to constants and invariant under $G$. Its eigenvalue $\lambda$ for $G$ is an integer since the other eigenvalues are 57 on constants and $7,-8$ on the remaining 3,248 dimensions. Trace zero gives
$$
            \lambda\equiv-57+8\cdot3248\equiv7\pmod {15}.
$$
On the other hand $\operatorname{tr}R=D$ gives
$$
             (\lambda-7)(\lambda+8)=71D .
$$
Since $D\le224$, $|\lambda|\le130$. The only integers in this range congruent to 7 modulo 15 and to either 7 or $-8$ modulo 71 are $7,-8$ themselves. Both force $D=0$. This rules out the entire proposed range. Evenness now gives $D\ge226$ for any nonbinary point, proving the gap.

The argument has a useful boundary. With no wraps, at most 120 bad rows force rank one regardless of cost, and a nonzero residual then requires $\lambda=7+1065n$ or $-8+1065n$ with $n\ne0$. The finite budget is used to exclude wraps and bound this last eigenvalue. At a genuine binary point there is no exceptional direction on which to use the trace contradiction.
