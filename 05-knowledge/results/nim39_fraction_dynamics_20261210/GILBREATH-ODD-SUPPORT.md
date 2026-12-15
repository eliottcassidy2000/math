# How a wall cut transmits its occupied residue classes

**PROVED, binary algebra.** Take odd primes $p_i$ starting at 3,
$f_i=(p_i-1)/2\bmod2$, $g_i=(p_{i+1}-p_i)/2$, $A(t,i)=(D^tg)_i$
for adjacent absolute difference $D$, and $W_t=A(t,0)$. Only
$g_i\bmod2=\Delta f_i$ with $\Delta=1+S$ for forward shift $S$
is needed for the algebra. Let $s<n$ be the last earlier odd wall
depth in the sense $W_s\equiv1\bmod2$, $W_{s+1},\ldots,W_{n-1}$
even. Put $u=n-s$. Both parities of $W_n$ are allowed.

Choose $0\le d\le s$, $m=s-d$, and inspect the row-$d$ support of
$X=A(s,u)$. Write
$$
 J=\{0\le j\le m:A(d,u+j)\ \text{is odd}\}.
$$
For any dyadic $M>d$ let $r_M=|J\bmod M|$ count **distinct** occupied
residue classes. On any rectangular array of ranks $i=qM+r$ with
consecutive $q$ and $0\le r<M$, restricted to whole rows with
$0\le i,\ i+M\le n$, the matrix of adjacent row differences satisfies
$$
 \operatorname{rank}_{\mathbf F_2}
   \big(f_{qM+r}+f_{(q+1)M+r}\big)_{q,r}
       \le 4+2r_M.                                               \tag{1}
$$
Even a long list of odd entries can have low rank if they occupy
few residue classes. This preserves the positions modulo $M$ that
are lost by counting the odd entries alone.

## A truncated Pascal column is a product

Use $P_j(x)=\binom{x}{j}\bmod2$ for all integer $x$, periodically
extended with any dyadic period greater than $j$. Define the
binary Newton polynomial
$$
 F(i)=\Delta^d\sum_{t=0}^s (W_t\bmod2)P_t(i).
$$
By binary inversion $F(i)=\Delta^{d+1} f_i$ on $0\le i<n-d$.
It has degree $m$ and equals $1_{j\in J}$ at $i=u+j$ for
$0\le j<m$. At $j=m$ its value differs from $1_{m\in J}$ by
$W_n\bmod2$, since the original wall expansion omitted just that
last coefficient on $[0,n]$. Accordingly put
$J'=J$ if $W_n$ is even and $J'=J\mathbin{\triangle}\{m\}$ otherwise.

Newton inversion from $u$ gives
$$
 F(u+x)=\sum_{j\in J'} K_{m,j}(x),\qquad
 K_{m,j}(x)=\sum_{k=j}^m \binom{k}{j}P_k(x)
            =P_j(x)P_{m-j}(x-j-1).                              \tag{2}
$$
Indeed the integer summand before reduction is
$\binom{x}{j}\binom{x-j}{k-j}$. The alternating sum over $k-j$
telescopes by Pascal to $(-1)^{m-j}\binom{x-j-1}{m-j}$.
Modulo two the signs disappear. Prove this first at large positive
$x$ and use periodicity. On $0,\ldots,m$ the product is exactly
the indicator of $j$.

## All columns except the occupied ones have only two high factors

Write $x=qM+r$, $j=hM+\ell$, $m=vM+w$ with residues in $[0,M)$,
and $\epsilon=1_{\ell>w}$. If $r\ne\ell$, Lucas's rule gives
$$
 K_{m,j}(qM+r)
  =P_\ell(r)P_{(w-\ell)\bmod M}(r-\ell-1)
       P_h(v-\epsilon)P_{v-\epsilon}(q).                        \tag{3}
$$
Indeed $r<\ell$ already gives zero. For $r>\ell$ there is no
borrow from the high part of $x-j-1$, so the two upper factors are
$P_h(q)P_{v-\epsilon-h}(q-h)$, which recombine as shown.
For $r=\ell$ the upper factors instead give $K_{v-\epsilon,h}(q)$.
When $v=0$ only $\epsilon=0$ occurs.

Hence on the $u$-aligned grid every column outside $J\bmod M$
lies in the span of $P_v(q),P_{v-1}(q)$, omitting the second if
$v=0$. The possible extra term at $j=m$ in (2) costs **nothing**
here since $K_{m,m}=P_m$ has upper factor $P_v$ on every column.
On the unshifted grid $i=qM+r$ the high argument of $i-u$ has
one of two fixed translations of $q$. There are still only $r_M$
exceptional columns. Thus the rank of the polynomial array $F$
on any such grid is at most $4+r_M$.

Finally $\Delta^M f_i=f_i+f_{i+M}=\Delta^{M-d-1}F(i)$ on the
indicated ranks. Every column on the right is a fixed linear
combination of columns of the polynomial array at rows $q$ and
rows $q+1$. Exceptional columns therefore contribute at most
$2r_M$. The shared factors are $P_v,P_{v-1}$ at up to three
consecutive translations of $q$. Their span has dimension at
most four since $P_{v-1}(q)=P_v(q+1)+P_v(q)$ for $v>0$.
This proves (1). We use the polynomial extension for the rank
bound, so no prime values beyond the stated range enter.

**CONDITIONAL** on attainment of the rightmost mod-four zero
supremum, fix $0<a<b<1$ and a positive integer $L$. For all
sufficiently large $n$, there are $\gg_{a,b,L}\log n$ dyadic widths
$M\in[n^a,n^b]$ with $r_M\ge L$ **simultaneously at every**
$0\le d\le s$ with $d<M$. Indeed take $K=2^{4+2L}$ in the
[prime-sign rank theorem](GILBREATH-RANK-BANDS.md).
Its fixed number of rows fits below $n$ as $b<1$. The same
row differences in (1) work at every indicated cut.

## An isolated odd entry off the critical line

**CONDITIONAL** on $\beta>1/2$, where $\beta$ is the supremum of
the real parts of the nontrivial zeros of $L(z,\chi_4)$, the
[short-window sign exclusion](GILBREATH-LOG-MISMATCH.md) alone
gives the following consequence. For each fixed $0<\delta<1$,
all sufficiently large $n$ with $W_n$ even, and every
$d\le\min(s,n^{1-\delta})$, one has $|J|\ge2$.
This last conclusion is thus **PROVED unconditionally** since the
case $\beta=1/2$ is attained and covered by (1) with
$1-\delta<a<b<1$.

Indeed $F$ has degree $m$, hence is nonzero. A singleton $J$
would give just the product in (2). Fix $1-\delta<a<b<1$.
If either order in that product has a set bit of value
$H\in[n^a,n^b]$, there is an interval of length $H$ in $[H,4H]$
where the corresponding translated bit vanishes, so $F=0$ there.
Otherwise put $L=n^{(a+b)/2}$. In $[L,4L]$ the bits above the
band have at most one location of change per factor, since their
periods are dyadic with half-period greater than $n^b$. There is
an interval of length $\gg L$ where $F$ has a dyadic period
$P\le 2n^a$ from the remaining low bits.

In either case on a rank interval of length comparable with its
scale $Z=H$ or $L$, $F$ has period $P$ with
$P+d+1\le Z^{1-\eta}$ for a fixed $\eta>0$ and large $n$
(use $P=1$ for the zero interval). Then
$\Delta^{P+d+1}f=\Delta^P F=0$ there wherever defined.
Raising the order to the next dyadic gives an actual sign period
at most $2Z^{1-\eta}$ on a subinterval still of length $\gg Z$.
The [short-window argument in the odd wall proof](GILBREATH-ODD-WALL-CLOCK.md)
excludes this. This argument uses one product regardless of how
many binary runs its orders have. For many products the rank
bound (1) retains information even when their zero intervals differ.

At an even first failure $W_n=h$ the
[last-one identity](GILBREATH-FIRST-FAILURE.md) gives $X=h+1$ odd.
If the path to $X$ pays zero after date $d$, the
[route gcd identity (2)](GILBREATH-ROUTE-GCD.md) makes every
odd entry counted by $J$ an odd multiple of $h+1$. Distinct such
entries can still feed a common winner. No independent payments
are inferred from their number.
