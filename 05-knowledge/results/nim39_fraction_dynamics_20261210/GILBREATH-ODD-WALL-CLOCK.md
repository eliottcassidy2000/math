# Two late odd payments on the same Gilbreath winner

**PROVED using the prime-rank estimates below.** Use consecutive odd primes
$p_0=3,p_1=5,\ldots$, half-gaps $g_i=(p_{i+1}-p_i)/2$, adjacent absolute
differences $A(t,i)=(D^t g)_i$ and wall $W_t=A(t,0)$. The payment at
date $j$ is the other parent's value in row $j-1$ when a path advances
to row $j$. On a positive winner the retained parent is strictly larger
and its height decreases by the payment.

Let $s<n$ be **any two successive ones** of $W_t\bmod 2$, and put
$u=n-s$. Every route to $X=A(s,u)$ has an odd payment at a date
$$
                         a>n^{1-\delta}                         \tag{1}
$$
for each fixed $0<\delta<1$ and all sufficiently large $n$ depending
on $\delta$. The route can turn arbitrarily, even at ties. No safety
assumption is needed. **CONDITIONAL** on attainment of the supremum
$\beta$ of the real parts of the nontrivial zeros of $L(z,\chi_4)$,
one has $a\gg n$ with an absolute positive constant.

If $n$ is the first $W_n>1$ and $W_n$ is **odd**, the
[first-failure identity (1)](GILBREATH-FIRST-FAILURE.md) gives the row
$(A(s,0),\ldots,A(s,u))=(1,\ldots,1,W_n+1)$. On advancing to row
$s+1$ this becomes a string of zeros followed by $W_n$. The winner
therefore passes through $X$, pays **one** at $s+1$ and pays zero
after that. Equation (1) forces a **separate** odd payment before
this last unit, even if intervening even payments are unrestricted.

There must also be two earlier positive payments, one at date 1 and
one in $(d,\lfloor n^{2/3}\rfloor]$ for $d=\lfloor c\log\log n\rfloor$
and a suitable $c>0$. Indeed take the actual winning ancestor at depth
$\lfloor n^{2/3}\rfloor$. Its height exceeds one, and its support in
the first $n+1$ gaps has a primitive row-$d$ cut by
[uniform primitivity (1)](GILBREATH-ROUTE-GCD.md), e.g. with
$\epsilon=1/24$. The [route gcd identity (2)](GILBREATH-ROUTE-GCD.md)
forces a payment there. Date 1 is positive since all gaps are positive.
Take $\delta=1/4$ in (1) to separate the dates. In particular **four
positive payments starting at 1 and 2 cannot suffice** for a sufficiently
late odd first failure. This is an asymptotic restriction. The case of an
even first failure, including $W_n=2$, remains **OPEN** by this argument.

## From the last odd sibling to a single translated Lucas mask

Put $f_i=(p_i-1)/2\bmod2$, so $(-1)^{f_i}=\chi_4(p_i)$ and
$\Delta f_i=g_i\bmod2$ with $\Delta=1+S$ for the forward shift $S$
over $\mathbf F_2$. Write $P_j(i)=\binom{i}{j}\bmod2$. Use periodic
extension to all integer $i$ by any dyadic period greater than $j$.
Lucas's rule says $P_j(i)=1$ precisely when every set bit of $j$
is present in $i$. Pascal's identity gives $\Delta P_{j+1}=P_j$.

The row-$s$ parities at positions $0,\ldots,u$ are $1,\ldots,1,0$ by
binary Pascal inversion of the wall segment $1,0,\ldots,0,1$.
In particular $X$ is even. Choose any route to it. Let $a\le s$
be the last odd payment date or zero if none. Applying the route gcd
identity just to the segment from row $a$ to $X$ shows that
**every** row-$a$ entry at $u,\ldots,n-a$ is even. Thus $g_i\bmod2$
on $[u,n]$ agrees with a binary Newton polynomial $Q$ of degree $<a$,
where $Q=0$ if $a=0$. Indeed $\Delta^a$ vanishes there wherever defined,
and the first $a$ values determine the rest by its recurrence.

Now use the [single discrepancy in the Newton expansion](../../../research/hardy_gilbreath_height_six_cannot_supply_odd_first_failure_20261214.md)
with this variable degree. The polynomial
$B(i)=\sum_{j=0}^s(W_j\bmod2)P_j(i)$ agrees with $g_i\bmod2$ for
$0\le i<n$ and differs by one at $i=n$. Consequently $B+Q$
on $[u,n]$ is $0,\ldots,0,1$. A binary Newton polynomial of degree
at most $s$ is uniquely specified by any $s+1$ consecutive values
since $\Delta^{s+1}$ has both endpoint coefficients one. It follows
that $B+Q=P_s(\,\cdot-u)$ everywhere. Integrate once, absorbing the
initial constant into the primitive of $Q$. This gives
$$
 f_i=R(i)+P_{s+1}(i-u),\qquad 0\le i\le n,                      \tag{2}
$$
where $R$ has degree at most $a$ and period $D$, the least power
of two greater than $a$. The earlier argument used a fixed small $D$.
Here $D$ can grow, so it takes a different obstruction to rule out (2).

## The prime-sign obstruction

**PROVED.** On $0\le i<N$ suppose
$$
                  f_i=R(i)+P_k(i-c)                           \tag{3}
$$
for any integer $c$, $k\ge0$ and any binary word $R$ of dyadic period
$D$. For every fixed $0<\eta<1$ and sufficiently large $N$ one has
$D>N^{1-\eta}$. **CONDITIONAL** on attainment of $\beta$, one has
$D\gg N$. All constants and thresholds are uniform in the words,
shifts and orders. Applying this with $N=n+1$ and using $D\le 2a$
when $a>0$ proves (1), with slack in the exponent.

**Where a bit must occur.** Argue along a sequence violating the
conclusion. We use two local period exclusions.

* If $\beta>1/2$, assume $D\le N^{1-\eta}$. On ranks of size $L$
  tending to infinity there cannot be an exact sign period at most
  $L^{1-\epsilon}$ throughout **any** interval of length $\gg L$
  in $[L,4L]$, for fixed $\epsilon>0$. Indeed by the prime number
  theorem such a block contains the ranks of all primes in a fixed
  positive relative neighborhood of some $Y\asymp L\log L$.
  Apply the [short-window sign theorem](GILBREATH-LOG-MISMATCH.md)
  with $1<b<1/d(\beta)$ and a smaller exponent saving. Its relative
  window shrinks to zero. This works even for an unattained supremum.
* If $\beta$ is attained, assume $D=o(N)$. The
  [fixed-ratio sign theorem](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md)
  excludes any exact period $o(L)$ on $[L,CL]$ in ranks, for a
  sufficiently large fixed $C$. Again enlarge the ratio by a constant
  to pass from prime values to ranks using the prime number theorem.

In the first case every band $[N^r,N^t]$ with $1-\eta<r<t<1$ must
eventually contain a set bit $H$ of $k$, where a bit denotes its
power-of-two value. In the second case the same holds for each band
$[D(N/D)^r,D(N/D)^t]$ with $0<r<t<1$. To see this write $U,V$
for the band endpoints and $L=\sqrt{UV}$. If the band is empty,
the lower bits together with $R$ have a common period at most $2U$.
All higher bits change only on one translated grid of spacing greater
than $V$, so they have at most one common location of change over
$[L,C^3L]$. At least one of $[L,CL]$ and $[C^2L,C^3L]$ has no
change. This contradicts the corresponding period exclusion, since
$2U=o(L)$ and in the first case $2U\le L^{1-\epsilon}$ for some
fixed $\epsilon>0$. Take $C\ge4$.

Each required bit $H$ gives a full zero interval of length $H$
for the translated mask inside $[H,4H]$. This follows by taking
a complete zero half of the bit of $i-c$ at $H$. There the signs
have period $D$. For $\beta>1/2$ and $H\in[N^r,N^t]$ this already
contradicts the short-window exclusion because $D\le H^{1-\epsilon}$
for some fixed $\epsilon>0$. For $\beta=1/2$ the supremum is attained
by the functional equation and existence of nontrivial zeros. We
prove the linear bound for every attained $\beta$ next.

## Two possible blocks would make a prime-rank limit monotone

Assume $\beta$ is attained, so $1/2\le\beta<1$. Write
$S(j)=\sum_{0\le i<j}(-1)^{f_i}$. For a large rank scale $Z$ take
$Y>e$ with $Y/\log Y=Z$ and set $K_Z=Y^\beta/\log Y$. We use
[prime-rank compactness, §1](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md)
with its [fixed-window spectral input](../../../research/weil_gilbreath_linear_mismatch_attained_rightmost_zero_20261214.md).
The functions $S(\lfloor Zt\rfloor)/K_Z$ are bounded in $L^2$
on each compact subinterval of $(1,\infty)$. Along a subsequence
of any sequence $Z\to\infty$ they converge strongly there to
$$
 F(t)=t^\beta\left(-{\bf1}_{\beta=1/2}
      -\sum_{\rho=\beta+i\gamma}
            \omega_\gamma t^{i\gamma}/\rho\right),              \tag{4}
$$
where $|\omega_\gamma|=1$ and the sum counts multiplicities. Take
the common subsequence by phase convergence and exhaustion by compact
intervals. Changing a rank convention by one costs $1/K_Z$.

Put $M=\sqrt{ND}$ and use the two bands with $(r,t)=(1/5,3/10)$
and $(7/10,4/5)$ to choose required bits $H',H$ respectively. Then
$$
                D=o(H'),\quad H'=o(M),\quad M=o(H),\quad H=o(N).
$$
Partition ranks into aligned blocks $[j,j+D)$ with $j\equiv c\bmod D$.
Each block of signs is one of **two fixed words**. It is either the
baseline word $(-1)^{R(i)}$ or that word flipped precisely where
the bits of $k$ below $D$ occur in $i-c$. All higher bit tests are
constant within a block. Write $m$ for the baseline sign mean.

First, $|m|\ll K_H/H$. Inside the length-$H$ zero interval from the
large bit take two groups of complete blocks, one in the second
quarter and one in the fourth. Each group has size $\gg H$ in ranks
inside $[5H/4,4H]$. The average of $S(i)$ in each group is $O(K_H)$
by the $L^2$ bound and Cauchy–Schwarz. Throughout the interval the
signs are $D$-periodic, so the averages of $S(i)-mi$ on the two groups
are equal. Their mean ranks differ by $\gg H$, proving the bound.
In particular
$$
        |m| M/K_M=o(1)
$$
since $K_Z/Z=Y^{\beta-1}$ and the prime-value scales for $M,H$
have ratio tending to zero.

Second, $S(j)-mj$ is monotone at aligned block starts. Its increments
are zero or one fixed excess, of either sign. Pass to a subsequence
with fixed direction and strong convergence (4) at scale $M$. Inside
any fixed window $[aM,bM]$, $1<a<b$, select the full blocks where
the $H'$ bit of $i-c$ vanishes. They are baseline blocks and occupy
asymptotically half the window since $D\mid H'$ and $H'=o(M)$.
The average of $S(i)-mi$ over each selected block is its starting
value plus the **same** within-block constant. Consequently averages
over the selected ranks in any two disjoint windows are ordered in
the fixed direction. This comparison needs no pointwise control of
partial sums inside a block, even if $D$ exceeds $K_M$.

It follows that $F$ has a monotone representative. Indeed choose two
ordered Lebesgue points of $F$ and $|F|^2$, and small disjoint fixed
windows about them. By Cauchy–Schwarz the deviation of each selected
average, normalized by $K_M$, from the corresponding point value
is bounded in the limit by twice the root mean square deviation of
$F$ over that window. Here use strong convergence, the negligible
linear term and the positive limiting density of selected ranks.
Shrink the windows to deduce the ordering at the two points.

## A nonzero frequency is larger than the mean

Monotonicity would make the distribution
$$
 \mu=e^{-\beta v}\,d F(e^v)
    =(\partial_v+\beta)\big(e^{-\beta v}F(e^v)\big)
$$
a measure of one sign on $v>0$. By (4) its constant term is
$-\tfrac12{\bf1}_{\beta=1/2}$ and its coefficient at any rightmost
ordinate $\gamma_0$ has modulus equal to the multiplicity of that
zero, at least one. There is no real zero in $(0,1)$ since the
alternating series for $L(z,\chi_4)$ is positive there.

Explicitly take a nonnegative smooth density $\varphi$ of mass one
compactly supported in $(1,2)$ and write $w_T(v)=\varphi(v/T)/T$.
One sign would imply
$$
 \left|\int e^{-i\gamma_0 v}w_T(v)\,d\mu\right|
       \le \left|\int w_T(v)\,d\mu\right|.
$$
Testing (4) distributionally cancels each divisor $\rho$ by the
factor $\beta+i\gamma$. Rapid Fourier decay and the
[unit-strip zero count used in (2)](GILBREATH-LOG-MISMATCH.md)
give a summable majorant for the tested series for $T\ge1$.
As $T\to\infty$ only the selected frequency on each side survives.
The left limit is at least one and the right limit is at most
$1/2$, a contradiction. This proves the claimed linear bound.

The two scales play distinct roles. The large zero interval bounds
the baseline drift. The small zero intervals allow comparison of
the same part of each repeated word even when the other parts differ.
For an even wall failure the terminal $X$ is odd, so an absence of
odd payments no longer yields the even cut used to derive (2).
