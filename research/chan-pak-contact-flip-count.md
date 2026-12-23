# One contact flip and the two scales of its mixed coefficients

**PROVED.** Use the transitive spine and two marked apices of the
[four-letter quotient](chan-pak-four-letter-quotients.md), with either
orientation between the apices. Edit a single apex-to-spine contact
at site $i$ in a word of width $n$. Put $l=\max(i-1,n-i)$,
$r=\min(i-1,n-i)$. For any fixed bound $B$, the number of words
whose absolute gain is at most $B$ is
$$
 O_B\left((1+n)^2 2^{2n-l+0.35r}\right).                       \tag{1}
$$
This includes zero gains. There are no guards and no restrictions on
endpoint contacts. In particular even allowing either apex and all
positions with $r\le0.433(n-1)$, the number of presentations of gain
two is exponentially smaller than $3^n$, since
$1+1.35\cdot0.433<\log_2 3$. This leaves less than 14 percent of
the positions in which the number of presentations might reach the
ternary scale. For example, the actual $23\to25$ contact flip
$1021\to1121$ is allowed. The estimate is asymptotic.

For families with heights $\ge 3^{n-o(n)}$ this also gives
$O(X^{(1+1.35\cdot0.433)/\log_2 3+o(1)})$ distinct pairs with
both heights at most $X$ in these outer bands, summing all widths.
The height hypothesis holds if, within $o(n)$ sites of each end,
the apices have wins at distinct sites on the left and losses at
distinct sites on the right. Install these four sites at the gap
ends of one apex order and let every interior site choose among
three gaps, as in the [delay argument](chan-pak-four-letter-quotients.md).
For unrestricted heights (1) counts words by width only.

## A positive coefficient on each side

Reverse all arcs and the chain if necessary so that $l=i-1$.
Let $u,v$ be the rows of wins of the edited apex $a$ and untouched
apex $b$. Write $g=H(u_i=1)-H(u_i=0)$. For fixed $v$ the gain is
affine in all other $u_j$. Its coefficient at $u_j$ is $-A_j$,
where $A_j$ counts paths with the consecutive triple $j,a,i$ or
$i,a,j$, testing all arcs except these two contacts. Indeed a
path testing both contacts has factor $u_i(1-u_j)$ or
$u_j(1-u_i)$ and no path tests a third. This argument does not
depend on the apex-edge orientation.

Let $L$ be the binary value of $v$ left of $i$ read from the exterior
inward, and $R$ the binary value of $1-v$ right of $i$ likewise.
Let $t$ count initial zeros on the left and $s$ terminal ones on the
right. For $j=i-d$ write $P_j=\lfloor L/2^d\rfloor$ and set
$$
 T=R+\tfrac13\sum_{h=1}^{l}(2/3)^{h-1}(1-v_{i-h}).
$$
Then
$$
 A_{i-d}=2P_j(3^{d-1}T+R)+
 O\big(3^d T+(P_j+1)2^d+R+1\big).                          \tag{2}
$$

Here are the details, also giving the finer estimate below. Split
the chain among the three gaps in path order. For $i,a,j$ the
sites before $j$ have two choices, the interior $j+1,\dots,i-1$
has three and the sites after $i$ have two. If $b$ follows $a$,
gap zero ends at $i$ and gap one starts at $j$. Gap two must
start at a $b$-win if nonempty and gap one end at a $b$-loss.
If $b$ precedes $a$, gap one ends at $i$ and gap two starts at
$j$. Gap one must start at a $b$-win and gap zero end at a
$b$-loss if nonempty. In either order the two tested gaps are
different. Among the two available gaps on the left is the gap
needing a win, and among those on the right is the one needing a
loss. Requiring these contacts in their respective outer pieces
gives $P_j R3^{d-1}$ per order. With only the left requirement
fulfilled there, a loss in the interior at $i-h$ gives
$P_j 3^{d-1}(2/3)^{h-1}/3$ for $1\le h<d$.
The rest costs $O(P_j 2^d)$ since the loss gap must avoid the
interior. The same count with roles reversed gives
$$
 R3^{d-1}\sum_{h=1}^{d-1}v_{j+h}(2/3)^{h-1}/3+O(R2^d)
$$
when only the right requirement is fulfilled there. When neither
is fulfilled in its exterior piece the exterior assignments are
forced. The interior costs $O(3^d T+2^d)$ by the same loss test.
Finally for $j,a,i$ all interior sites are forced into the one
remaining gap. The two exterior tests now give $P_jR$ per
order with $O(P_j+R+1)$ exceptions. This proves (2), extending
the interior sum at cost $O(P_j2^d)$.

If $R>0$ put $k=0$. Otherwise let $k$ count consecutive ones
immediately left of $i$. Then $T\asymp R$ for $R>0$, and
$T\asymp(2/3)^k$ for $R=0,k<l$. The cases $t=l$ or $k=l$
already fix $l$ bits. On
$$
 k+C\le d\le l-t-C
$$
equation (2) therefore gives
$A_{i-d}=(2/3)LT(3/2)^d(1+\theta_d)$ with
$|\theta_d|<0.01$ by taking an absolute $C$ large enough.
Thus every other position in this range can be decoded from the
gain with all remaining bits fixed. The sum of the preceding
ideal coefficients is at most $4/5$ of the next.

## Which bits are forced before decoding

Write $g=P-N$ according to whether the affected path traverses
$a,i$ or $i,a$. On the positive side there are only two gap choices
on the left, with at most $L+1$ assignments since the gap starting
at a $b$-win either starts there or avoids that piece. On the
right, the last $s$ sites must avoid the gap ending before $b$.
Hence $P\le 2(L+1)3^{r-s}2^s$. On the negative side each
$u_{i-d}=1$ permits the backward triple $i,a,j$ counted above,
whose count alone satisfies the same relative estimate (2)
in the displayed range. Since $N\le P+B$, this forces $u_{i-d}=0$
there for
$$
 d>k+D+O_B(1),\qquad D=r-s+s\log_{3/2}2 .
$$
Put $p=l-t-k$. Counting $t+s+k$ forced bits in the untouched row,
the forced zeros just found, and every other bit up to the cutoff
saves at least
$$
 l+s-\tfrac12\min(p,D)-O_B(1)                               \tag{3}
$$
binary choices. The end trims cost only a constant. When $R=0$
this already saves more than $l-O_B(1)$ since $s=r$.

## The extra digits in a central interval

Suppose $R>0$ and put $m=\min(l-t,r-s)$. We improve (3) by
$0.15m-O(1)$ bits. Write $x_d=v_{i-d}$, $y_d=1-v_{i+d}$ and
$$
 f_d(x)=-x_d+\sum_{h=1}^{d-1}((2/3)^h-2^{-h})x_{d-h}.
$$
The sum of the infinite positive weights is one. The refined
counts in (2), using $P_j=2^{-d}(L-\sum_{h\le d}2^{h-1}x_h)$,
give
$$
 A_{i-d}=2LR(3^{d-1}+1)2^{-d}+R3^{d-1}f_d(x)
 +O((L+R)2^d+3^d+L(3/2)^d).
$$
For the other flank exchange $L,R$ and $x,y$ by reversal.
In particular the relative error on omitting the second term
and the remainder together is $O(2^{d-m})$. The $+1$ comes from
forward triples and cannot be dropped.

Take $a_0=\lceil0.197m\rceil$, $h=\lfloor0.506m\rfloor$.
For large $m$, leave free all left $u$ bits in $a_0\le d\le h$
and selected right $u$ bits there. Below $a_0$ freeze the left
bits. Above $h$ retain the previous every-other decoding after
skipping a constant number of sites. Indeed all the free inner
coefficients together are $O(LR(3/2)^h)$, less than the slack
in that decoding after this skip.

With the exterior decoded, two solutions must have the same
sum of the two free-row bits at **each** distance in this interval.
To see this, subtract, divide by $2LR$ and multiply by $2^h$.
For differences $c_d\in[-2,2]$ of the sums we obtain
$$
 \left|\sum c_d3^{d-1}2^{h-d}\right|
 \ll 2^{h-a_0}+6^h2^{-m}=o(3^{a_0-1}).
$$
Both exponents are strict since
$0.197\log_2 6>0.506$ and
$1+0.197\log_2 3>0.506\log_2 6$.
The left side is a multiple of $3^{a_0-1}$ and hence vanishes.
The first nonzero coefficient would contradict reduction modulo
three after division by its power of three.

Finally use the smaller terms to read the selected right bits.
Divide $A_{i-d}-A_{i+d}$ by $3^{d-1}\max(L,R)$. Uniformly
through the interval this is
$$
 \frac{R f_d(x)-L f_d(y)}{\max(L,R)}+o(1).
$$
In this test replace $L,R$ by truncating their last $h$ bits
to zero, an additional $o(1)$ error. Reveal the two untouched
bits at each distance from the center out, fixing all exterior
bits first. The truncated multipliers are now fixed. At each
available step the displayed main term has absolute value at
least $1/2$ for at least half the four choices, since one fresh
bit has coefficient of magnitude one. Select that distance
on success and skip the next distance. Otherwise advance by one.
The actual selected differences have normalized magnitudes
between $0.49$ and $2.01$. They are superincreasing in absolute
value since $2.01\sum_{j\ge1}9^{-j}<0.49$. Once the sums are
known this decodes all selected right bits.

If $J$ sites are selected in $q$ remaining trials then
$\mathbb E 2^{-J}\ll\lambda^q$, $\lambda=(1+\sqrt5)/4$.
Induct conditionally on every past. The worst upper bound occurs
at success probability $1/2$ because the successful branch has
relative factor $1/(2\lambda)<1$, and
$\lambda^2=\lambda/2+1/4$. Thus averaging over the untouched
bits, the saving over the old $h/2$ bits is at least
$$
 (0.506-0.197)(1-\log_2\lambda)m-0.253m-O(1)>0.15m-O(1).
$$
The average is legitimate because the two untouched rows of
digits in this interval lie strictly inside the fixed exterior
delays. For bounded $m$ enlarge the constant.

Since $D\ge r-s$, (3) plus this improvement saves at least
$l+s-D/2+0.15(r-s)-O_B(1)\ge l-0.35r-O_B(1)$.
Indeed a shortfall $p<r-s$ increases (3) by at least half its
size relative to using $D$. Summing over $t,s$ (or $t,k$ when
$R=0$) proves (1), allowing all $2B+1$ possible gains.

**Scope.** This argument alone leaves the center above the ternary scale. The concurrent [moving-contact estimate](chan-pak-moving-contact-bounds.md) covers that region too. Without a lower height condition, a
width estimate alone cannot exclude many small common heights
arising from long delayed words. This does not settle Chan–Pak.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_contact_flip_count.py`. The [checker](../04-computation/experiments/chan_pak_contact_flip_count.py) compares the mixed terms with the gap enumeration on every untouched row at widths two through six and samples the remainder at widths through 128. These tests illustrate the proof. They supply no asymptotic estimate by themselves.
