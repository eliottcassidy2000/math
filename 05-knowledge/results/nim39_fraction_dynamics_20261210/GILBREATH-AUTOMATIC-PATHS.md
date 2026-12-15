# A bounded paid Nim weight rules out automatic directions on the route to three

**PROVED using the analytic inputs cited below, unconditionally.** On
the consecutive odd primes consider a first failure $W_n=2$ and
the actual winner through $X=3$ at depth $s$, with the notation of
[the last-one identity](GILBREATH-FIRST-FAILURE.md). Read its
directions $d_j$ as in [the path block formula (1)](GILBREATH-PATH-BLOCKS.md).
Fix $0<\alpha<1$ and $K$. Suppose the sum of the numbers of binary
one-runs of **positive payment dates** $j>n^\alpha$ is at most $K$.
For all sufficiently large $n$ the directions
$$
                       n^\alpha<j\le s
$$
cannot be the Thue–Morse word $d_j=\operatorname{popcount}(j)\bmod2$.
The same holds for any fixed policy $d_j=e(j)$ such that both $e(j)$
and the graph of $\phi(j)=\sum_{1\le t\le j} e(t)$ are recognized
by finite automata reading binary digits synchronously with leading
zeros. The threshold may depend on the policy. For Thue–Morse this
follows by grouping $2t,2t+1$ into complementary pairs, leaving at
most one extra letter. Fixed shifts and interchanging the directions
also work. This is a restriction on the actual path, with no cap
on surrounding heights. Arbitrary direction words remain **OPEN**.

## Why the paid dates give a stationary substitution

Let $f_i=(p_i-1)/2\bmod2$ for the odd primes starting at $p_0=3$,
so $(-1)^{f_i}=\chi_4(p_i)$. Put $C=n-\phi(s)$. Then
$v_j=C+\phi(j)$ on the indicated dates since $v_s=n$. The last unit
is paid at $s+1$ and later steps are straight and free. Include this
unit among the parameters. We have $s=n^{1-o(1)}$ by the
[prefix period bound](GILBREATH-FIRST-FAILURE.md).

In the path block formula the coefficient at $j$ uses the direction
pair, the parity of the payment and the parity of the current height.
The latter is the XOR of the odd payments at dates strictly above $j$,
since $W_n=2$. Hence for $0\le i\le n$ we have
$$
          f_i=R(i)+G(i-C;\,s+1,\text{late odd dates}),             \tag{1}
$$
where $R$ has dyadic period at most $2\lceil n^\alpha\rceil$ and
$G$ is computed by a fixed finite automaton. Indeed extend the
policy and the late payment data down to date one. Any discrepancy
on dates $j\le n^\alpha$ is a sum of translated Lucas masks of
orders at most $\lfloor n^\alpha\rfloor$, absorbed into $R$.
For $j\le s$ the mask tests whether $j$ is a submask of
$\phi(j)-(i-C)$. At $j=s+1$ use $\phi(s)-(i-C)$ as upper argument
and coefficient one. The direction after $s$ is zero.

For clarity, use a common bit length $L=\lceil\log_2(n+2)\rceil+2$
and signed differences reduced modulo $2^L$. This preserves all
mask tests. Comparisons and addition with carry are finite-state
relations, using reversal of regular languages if needed. The
individual summand tests therefore form a regular relation in the
digits of the arguments and $j$. Run a deterministic recognizer
on both choices of every digit of $j$, keeping the parity of the
counts reaching each state. The resulting finite vector automaton
computes the XOR over $j$. This proves (1), with the dates padded
to a fixed list using zero for missing entries.

On a dyadic width $B$ above the period of $R$, every complete
aligned $B$-block in the coordinate $x=i-C$ has one of a bounded
number of sign words. The state after reading the high digits of
$x$ and the parameters suffices, since $R$ has the same phase on
every such block. Each ordinary aligned block uses at most two
such words with fixed offset, extending (1) periodically for this
description if necessary. Thus the [prime-sign rank theorem](GILBREATH-RANK-BANDS.md)
already gives a contradiction if the rightmost mod-four zero
supremum $\beta$ is attained.

For the remaining case we use the weight hypothesis. The parameter
digits change only $O_K(1)$ times in total. In any fixed power band
strictly between $n^\alpha$ and $n$, there is an interval of bit
positions $[l,h)$ of length $\gg_K\log n$ (constant also depending
on the band) where the vector of parameter digits is constant.
For $l\le j\le h$ let $U(q,j)$ be the sign word at width $2^j$
from state $q$ on the low $j$ bits, including the common background.
Throughout this range
$$
          U(q,j+1)=U(T_0q,j)\ U(T_1q,j)                           \tag{2}
$$
by concatenation. The state maps are fixed across these levels.
Neither the initial words at $l$ nor the translation $C$ need be
fixed as $n$ varies.

## Unattained edge forbids a compact nonconstant profile

Suppose $\beta$ is unattained, so $\beta>1/2$ by the functional
equation. Write $S(k)=\sum_{0\le i<k}\chi_4(p_i)$. We use two facts
on any rank interval of length $B$ starting between $B$ and $2B$.

1. The oscillation (largest minus smallest cumulative sum) is
   $B^{\beta+o(1)}$ uniformly. The upper bound follows from the
   [explicit-formula estimate in the short-window proof](GILBREATH-LOG-MISMATCH.md).
   For the lower bound, a saving of any fixed power on such an
   interval would give estimate (1) there with slope zero on a
   contained prime-value window. Take its center $Y\asymp B\log B$
   by the prime number theorem and choose $1<b<1/d(\beta)$ so the
   window shrinks in relative size. The compact filter in §2 of
   that proof contradicts (1) directly.
2. Along no sequence of such scales can
   $(S(\lfloor Bt\rfloor)-b_B)/A_B$ converge locally uniformly
   to a continuous nonconstant function on an open interval in
   $(1,3)$, for arbitrary constants $b_B$ and $A_B=B^{\beta+o(1)}>0$.

Here is the proof of the second fact. Solve $Y/\log Y=B$ on the
large branch. By the prime number theorem the same convergence
holds for $(\sum_{p\le Yt}\chi_4(p)-b_B)/A_B$ on compact interior
intervals. In the coordinate $v=\log t$ write the limit as $F(v)$.
Testing the derivative against a smooth compactly supported $\psi$
gives
$$
   \langle F',\psi\rangle =
    \lim\frac1{A_B\log Y}\sum_m\Lambda(m)\chi_4(m)
                  \psi(\log(m/Y)).
$$
Indeed the extra factor $\log p/\log Y$ tends to one in the
smooth test norm, and the prime powers cost $Y^{1/2+o(1)}$ before
normalization.

Choose $1/2<\sigma<\beta$. By the
[fixed-modulus density bound](GILBREATH-LOG-MISMATCH.md) there
are $O(T^\tau)$ nontrivial zeros with $\Re\rho\ge\sigma$ and
$|\Im\rho|\le T$ for some $\tau<1$. For $H\ge1$ the products
$$
   P_H(z)=\prod_{\Re\rho\ge\sigma,\ |\Im\rho|>H}(1-z/\rho)
$$
converge absolutely and tend to one as $H\to\infty$. Their finite
partial products have modulus at most $\exp(C(1+|z|)^\tau)$:
sum $\log(1+|z|/|\rho|)$ by the counting bound, increasing $\tau$
slightly if necessary.

Take a smooth density $\psi$ supported inside the test interval
with Fourier decay $O(\exp(-c|\xi|^\theta))$, $\tau<\theta<1$.
Such approximate identities at every location and scale are given
by convolving the uniform laws on symmetric intervals of lengths
$a j^{-1/\theta}$ for $j\ge1$, then translating. The lengths sum
and the first $\gg|\xi|^\theta$ factors of the Fourier product
are bounded by $1/2$ for large $|\xi|$. Apply the finite products
in $-\partial_v$ to $\psi$. By Fourier inversion and this decay
they converge in every smooth norm to $\psi_H$ supported in the
same interval. Its transform $\int e^{zv}\psi_H(v)\,dv$ equals
$P_H(z)\int e^{zv}\psi(v)\,dv$, and $\psi_H\to\psi$ in every
smooth norm as $H\to\infty$.

Use the [character explicit formula as tested in §2](GILBREATH-LOG-MISMATCH.md)
with $\psi_H$ fixed. All zeros in the product disappear. Those
with real part below $\sigma$ contribute $O_H(Y^\sigma)$ by smooth
decay and unit-strip counts. The finitely many remaining zeros
each have real part strictly below $\beta$ by nonattainment.
The elementary terms are negligible. Thus $\langle F',\psi_H\rangle=0$.
Send $H$ to infinity and use the translated approximate identities
to obtain $F'=0$. This proves fact 2.

## A stationary substitution forces just such a profile

For each $j$ in the band select the complete block aligned in $x$
whose starting prime rank lies in $[2^j,2^{j+1})$. Its sign word is
$U(q_j,j)$. Pass to a subsequence with the maps in (2) fixed.
For a state $q$, let $E_r(q)$ denote the set of descendants reached
by all length-$r$ binary words. These sets are eventually periodic
in $r$ because the update is deterministic on a finite set of
subsets. Take a common preperiod $r_0$ and period $P$ for all $q$.

By pigeonholing the state and $j\bmod P$, choose
$j_1<j<j_2$ with both gaps $\gg\log n$, all three blocks from
the same state $q$, and $j_1-l\gg\log n$. This follows by using
the upper half of the band and taking three separated quantiles
of the most frequent class. Write $B_i=2^{j_i}$ and $B=2^j$.

Let $z(t)$ be the vector of total sign sums of the words $U(q',t)$
over the states $q'$. It evolves by a fixed matrix
$z(t+1)=Tz(t)$ from (2). Fix $r_0\le r<r_0+P$ and $q'\in E_r(q)$.
The scalar sequence
$$
               z_{q'}(j-r+mP)
$$
in the integer variable $m$ satisfies a fixed linear recurrence
from $T^P$. Away from the first bounded number of levels it is a
sum of polynomials in $m$ times $\lambda^m$ over the nonzero
eigenvalues of $T^P$, with degrees below their multiplicities.
This follows from Jordan form. At the two outer levels, all terms
$z_{q'}(j_i-r-kP)$ for any fixed bounded number of consecutive
$k\ge0$ have absolute value at most $B_i^{\beta+o(1)}$. Indeed
they are sums over actual descendant subblocks by periodicity
of $E_r$, and fact 1 bounds them.

We spell out the resulting uniform estimates. A fixed number $D$
of consecutive scalar values determines every exponential-polynomial
coefficient in coordinates based at their endpoint, with a bounded
inverse matrix. One can take $D$ the total multiplicity of nonzero
eigenvalues, by linear independence and the invertible recurrence
on this space. Zero eigenvalues alone would give all zero sums
at interior levels. In transporting the coefficients to $m=0$,
the contribution for $\lambda$ is therefore bounded by
$$
  O\big((1+\log n)^D B_i^{\beta+o(1)}
                    |\lambda|^{(j-j_i)/P}\big).
$$
Use $i=1$ for $|\lambda|<2^{\beta P}$ and $i=2$ for
$|\lambda|>2^{\beta P}$. At the middle level every such coefficient
is $O(B^\beta n^{-\epsilon})$ for some fixed $\epsilon>0$.
The same bound with possibly smaller $\epsilon$ holds for their
evaluations backwards down to $j_1-r$, since the outer bounds
interpolate geometrically and $B_1^\beta\ll B^\beta n^{-\epsilon}$.

Let $A$ be the maximum modulus of the middle coefficients with
$|\lambda|=2^{\beta P}$ over the finitely many choices of $r,q'$,
or zero if none. The same estimates give $A\le B^{\beta+o(1)}$.
Every descendant of the middle block at depth
$r_0\le t\le j-j_1+r_0$ has sum of magnitude at most
$$
          C(1+t)^D2^{-\beta t} A+O(B^\beta n^{-\epsilon}).         \tag{3}
$$
Indeed write $t=r+kP$ and evaluate the displayed recurrence at
$m=-k$. At depth $j-j_1+r_0$ the words themselves are subblocks
of the smaller selected block, by the common phase modulo $P$.
Thus even their partial sums have oscillation at most
$B_1^{\beta+o(1)}$.

Decompose any prefix of the middle block into complete dyadic
descendants plus a final partial one at this last depth. Splitting
first at depth $r_0$ costs a fixed number of pieces, then at most
one more per level. By (3) the oscillation is $O(A)+O(B^\beta
n^{-\epsilon/2})$. Fact 1 forces $A=B^{\beta+o(1)}$. The same
decomposition for any interval of relative length at most $2^{-t}$
uses at most two pieces per level starting at depth $t$, for
$t\ge r_0$. After division by $A$, its oscillation is bounded by
$O(\sum_{k\ge t}(1+k)^D2^{-\beta k})+o(1)$ for fixed $t$.

Consequently the centered cumulative profiles of the middle blocks
on $[0,1]$, divided by $A$ and linearly interpolated, have a uniformly
convergent subsequence with continuous limit. This limit is nonconstant
by the coefficient definition of $A$: some one of the first $D$
backward scalar samples for a maximizing $r,q'$ has magnitude
$\gg A$ by the bounded inverse. It is a sum over a descendant at
bounded depth, so pass to a subsequence fixing its location. The
starting rank divided by $B$ also has a subsequential limit in
$[1,2]$. Returning to absolute rank coordinates yields a nonconstant
limit on an open subinterval of $(1,3)$, contradicting fact 2.
This finishes the unconditional exclusion.
