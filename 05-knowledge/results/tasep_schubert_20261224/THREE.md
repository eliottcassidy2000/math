# A one-alphabet multiplicity bound from inverse descents

**PROVED, using the cited graded trace and elementary Pieri rule.**
This settles the entire range of three or more inverse descents in
Defant's Question 6.2. The construction works in the quotient by the
maximal jump-rate factor. Multiplying that quotient back is a different
multiplicity question.

Rotate a state $w$ of size $n$ to begin with 1. Use the move heights $H$
of Long §1.1, the $m$ suffix rotations from Defant §3.1 in increasing
order of height. Write
$$
 T_i=i+H_i,\qquad \lambda_j=\#\{i:T_i\le j\},\qquad
 p_j=H_j+\lambda_j,\qquad f_j=p_j-j,\qquad
 r=\lambda_m,\qquad s=\lambda_r
$$
with $\lambda_0=0$. The $T_i$ strictly increase. Each label moved at
step $i$ next moves at $T_i$ if that step exists, since all later
rotations include its position and it advances one place until last.
The inverse descent count rises precisely when $n$ moves (Long §4).
Write $L=\operatorname{des}(w^{-1})$. Starting from $r_0=m$, let
$r_{j+1}=\lambda_{r_j}$ until reaching zero. The number of positive
terms including $r_0$ is exactly $L$. Indeed $T_i\le x$ if and only
if $i\le\lambda_x$, so $r_j>0$ means that the $(j+1)$-st move of
$n$ exists. In particular $r_1=r$, $r_2=s$ and $s>0$ is equivalent
to $L\ge3$. Consecutive positive terms differ by at least two because
$H_i\ge2$.

**Theorem.** If $L\ge3$, the construction below gives an index
$\sigma$ and an integer $1\le d\le r-s-1$ such that
$$
 c^w_{\sigma,\mathrm{id}}(q)\ \ge_{\rm coeff}
 q^d(1+q+\cdots+q^{L-2}).
$$
In particular the coefficient of $\mathfrak S_\sigma(x)$ in
$F_w(x,0)=\psi_w(x,0)/\eta_w(x,0)$ is at least $L-1$. No assertion
of equality or of a classification at exactly two inverse descents is
needed here.

## The part of the trace we use

Use right-to-left composition and append fixed points. Let $C,R$ have
Lehmer codes $(n-j+\lambda_j)_{j=1}^m$ and $(f_j)_{j=1}^m$, followed
by zeros. Long §3, equations (3)–(4) and Lemmas 5–6 give the following
sufficient test. Take $\rho$ of length $\ell(R)$ with
$\operatorname{Inv}(\rho)\subseteq\operatorname{Inv}(C)$, where
inversions are by position, and set $\sigma=\rho C^{-1}$. Put
$V_i=p_{T_i}$ for $1\le i\le r$. In a list $Y$ of $p_m$ letters, place
$v_i$ at position $V_i$ and put zero elsewhere. This is Long's
substitution word at $u=0$.

For any $\beta$ with last descent at most $r$ and any $\gamma$, set
$\nu=\gamma R$. The following conditions contribute at least
$q^{\ell(\beta)}$ to $c^w_{\sigma,\mathrm{id}}(q)$.

1. $\ell(\nu)=\ell(R)+\ell(\gamma)$ and $\nu$ is increasing after $m$.
2. $\mathfrak S_\nu$ occurs in $\mathfrak S_\rho\mathfrak S_\beta$.
3. $\mathfrak S_\beta(v)$ occurs in $\mathfrak S_\gamma(Y)$.

Indeed Long's sequence of divided differences sorts $R$ by moving the
entry at $j$ to $p_j$ for $j=m,\ldots,1$. Its code there is $p_j-j$
and the tail has already been sorted. Length additivity makes every
one of these swaps a descent on $\nu$, with endpoint $\gamma$. The
two occurrences are precisely the two positive factors in the trace.
The bound in Long's Lemma 6 need not be checked separately because
each trace summand is nonnegative and the trace vanishes above the
bound. Only $\rho$ requires inversion containment in $C$.

## A small Pieri observation

For a finite set $J$ of positive integers let $g(J)$ be the product
of adjacent transpositions $s_j$ written in **increasing** index
order. On each maximal consecutive run $[a,b]$ it raises each value
$a,\dots,b$ by one and sends $b+1$ to $a$. Its Schubert polynomial is
$$
 \mathfrak S_{g(J)}(z)=
 \prod_{[a,b]\text{ run of }J}e_{b-a+1}(z_1,\dots,z_b).
$$
One proof uses the elementary Pieri rule as stated in Long Lemma 9
(Sottile, Theorem 1, II). Start with the rightmost run. When adding
a run $[a,b]$ on the left, the current permutation fixes the first
$b+1$ positions. The covers crossing the cut $b$ with distinct left
indices must be $(b,b+1),(b-1,b+1),\dots,(a,b+1)$ in that order.
At each step any smaller unused left position is blocked by the next
unused one, and any farther right position by an intermediate value.
This proves the product formula, including a single run.

A useful consequence is that if consecutive blocks partition
$[k,r]$, then the product of $e_{b-a+1}(v_1,\dots,v_b)$ over those
blocks contains $\mathfrak S_{g([k,r])}(v)=e_{r-k+1}(v_1,\dots,v_r)$.
Here the blocks may abut, so only occurrence is asserted. Add them
from left to right. Given $g([k,a-1])$, use the same covers
$(b,b+1),\dots,(a,b+1)$. The last exchanges $k$ at position $a$
with $a+1$ at position $b+1$, with only larger values intervening.
They are all covers and the endpoint is $g([k,b])$.

## Constructing the index

At step $j$, $R$ selects the largest unused value at most $p_j$.
This follows from its code and monotonicity of $p$. In fact $p_j>j$.
Among earlier indices $i$ with $j-i<H_i$, at most $H_j-2$ can occur.
Otherwise the index at distance $H_j-1$ would have height $H_j$, forcing
$H_j$ equal heights in a row, against the repetition bound. Thus
$f_j\ge1$ and 1 is never selected in the first $m$ positions.
At each $T_i\le m$ the value $p$ increases, so $R_{T_i}=V_i$ is
a new maximum.

Define
$$
 t=r_{L-1},\qquad M=\min R[1..t],\qquad
 v=\max\{x<M:x\notin R[1..r]\},\qquad
 d=M-v,\qquad k=r-d+1 .
$$
Here $v$ denotes an integer and $v_i$ the substitution letters.
The missing value 1 ensures existence. The first $t$ distinct entries are
at most $p_t$, so
$$
 1\le d\le p_t-t=H_t-t\le H_s-1\le r-s-1,
$$
where $\lambda_t=0$, $t\le s$ and $T_s\le r$. Hence $k\ge s+2$. Write $i_x=R^{-1}(x)$ for
$v<x\le M$ and $b=R^{-1}(v)$. All $i_x\le r<b$ and $i_M\le t$.

Set $J=\{V_k,\ldots,V_r\}$, $\gamma=g(J)$ and $\nu=\gamma R$.
Obtain $\rho$ from $\nu$ by swapping positions
$$
 (i_{v+1},b),\ (i_{v+2},b),\ \ldots,\ (i_M,b)
$$
in that order. Return $\sigma=\rho C^{-1}$.

## A trace term at each depth

For each $0\le h\le L-2$, take
$$
 \beta_h=g([k,r]\cup\{r_{j+1}:1\le j\le h\}),\qquad
 \gamma_h=g(J\cup\{p_{r_j}:1\le j\le h\}),\qquad
 \nu_h=\gamma_h R.
$$
Thus $\gamma_0=\gamma$ and $\nu_0=\nu$. All added indices form
isolated runs. For the first set this follows from $k\ge s+2$
and the gaps in the $r_j$. For the second, $\lambda_{r_j}=r_{j+1}$
gives
$$
 V_{r_{j+1}}\le p_{r_j}<V_{r_{j+1}+1}.
$$
Here the right-hand index exists since $r_{j+1}\le s<r$. In
particular $V_k\ge p_r+2$. Consecutive extra indices are separated
by at least two since $p_{r_j}-p_{r_{j+1}}\ge r_{j+1}-r_{j+2}\ge2$
whenever both are used. Also $p_t<p_{r_j}$ for all added indices,
since $\lambda_t=0<\lambda_{r_j}$. Thus their value pairs
$\{p_{r_j},p_{r_j}+1\}$ are mutually disjoint, lie strictly above
$M$, and are disjoint from all positions moved by $\gamma$ acting
on values.

**Length and tail.** Every value in $J$ was selected as a new maximum
in $R$, as was each $p_{r_j}$ at its first appearance in the sequence $p$.
For each run $[a,c]$, multiplying $R$ on the left applies the swaps
of consecutive values from $c$ down to $a$. At each step the smaller
value was selected earlier than the original $c+1$. Thus each swap
adds one inversion. All $\nu_h$ have the required lengths
and increasing tails, since each $g$ preserves order on the complement
of its index set and all those indices were selected in the prefix.

**Eligibility.** The values $v,\ldots,M$ lie below $p_r$ since
$M\le p_t<p_r$.
The $d$ swaps defining $\rho$ each exchange a larger value $x$ on
the left with $x-1$ on the right. Thus $\ell(\rho)=\ell(R)$.
Changing the entry at $b$ from $v$ to $M$ preserves the increasing
tail when $b>m$, since all intervening values occur in the prefix.

The code of $C$ selects a new maximum at step 1 and every $T_i$,
and a new minimum at every other step. The selected values form an
interval, with maximum $n+r$ at the end (Long Lemma 7). Thus for a
permutation supported on $[n+r]$ with increasing tail after $m$,
inversion containment amounts to retaining those new maxima.
All indices here fit since $p_m+1\le n+r$. In $\nu$, each position
$T_i$ still holds a new maximum. The inactive earlier ones are
unchanged, the active ones increased by one, and no smaller value
increases by more than one. None of the changed positions $i_x,b$ is
a $T_i$. Indeed $M$ is the minimum of the first $t$ entries and
all smaller changed values occur after $t$. Raising $v$ to $M$ cannot
destroy a later maximum because $M$ already occurred earlier in $R$.
This proves the required containment for $\rho$.

**First factor.** Reversing the $d$ swaps from $\rho$ to $\nu$
gives covers across cut $r$ with distinct left indices. Elementary
Pieri gives $\mathfrak S_\nu$ in
$\mathfrak S_\rho\mathfrak S_{\beta_0}$.

For $h>0$, the isolated-run formula factors
$\mathfrak S_{\beta_h}$ as $e_d(z_1,\dots,z_r)$ times the linear
Schubert polynomials at cuts $r_2,\ldots,r_{h+1}$. Use the linear
factors first, in reverse order. The first Monk step at cut
$r_{h+1}$ performs $(i_M,b)$, possible since
$i_M\le t\le r_{h+1}<b$. For $j=h,h-1,\ldots,2$, use the
linear factor at cut $r_j$ to swap the positions of
$p_{r_j},p_{r_j}+1$ in $R$. Each is a cover crossing that cut
because the smaller value is selected by step $r_j$ and the larger
is not. All these swaps are disjoint from one another and from the
$d$ original swaps by the value separation proved above.

Finish with the remaining $d-1$ reversed swaps in their original
reverse order and the swap of the positions of $p_r,p_r+1$.
These $d$ covers cross cut $r$ with distinct left indices, as
required by the elementary factor. The endpoint is $\nu_h$.

**Second factor.** Each run in $J$ corresponds to a consecutive block
$[a,b]$ of indices in $[k,r]$ whose values $V_a,\dots,V_b$ are
consecutive. Its elementary polynomial at $Y$ becomes
$e_{b-a+1}(v_1,\dots,v_b)$. The Pieri observation gives the required
occurrence of $\mathfrak S_{\beta_0}(v)$. The extra singletons at
$p_{r_j}$ become $v_1+\cdots+v_{r_{j+1}}$, producing
$\mathfrak S_{\beta_h}(v)$ by the isolated-run formula and positivity.
The trace terms have degrees $d+h$ for $h=0,\ldots,L-2$, as claimed.

## Boundary examples

For $w=15432$, one has $H=(2,3,3,4,4,4)$, $r=3$, $s=1$,
$V=(4,6,7)$, $M=2$, $v=1$ and $d=1$. This gives $\rho=13456827$
and $\sigma=2753146$ after dropping a trailing fixed point. Long §3.1
reports the exact coefficient $q+q^2$.

For $H=(3,4,4,4,5,5,5,5)$ at $n=6$, the same construction gives
$r=4$, $s=1$, $V=(5,7,8,9)$, $M=3$, $v=1$, $d=2$,
$\rho=(2,4,1,5,6,7,9,10,3,8)$ and $\sigma=38614257$.
The bound is $q^2+q^3$. The extra degree in the construction matters
because the 2 at position 3 of $R$ blocks an immediate exchange of
3 and 1.

If $s=0$, the singleton factor at position $p_r$ would see no letters
at $u=0$ (when $r>0$). This is the exact failure of this construction
at two inverse descents.

## Evidence and scope

The proof uses [Defant v1](https://arxiv.org/abs/2612.35056) and
[Long v1](https://hexagonmath.org/pdf/2612.06708v1) as cited inputs.
For a separate **FINITE-EXACT** test run `python3 check_three.py` here.
The [script](check_three.py) constructs the witnesses and evaluates
Long (1) and (4) by the last-descent transition and signed coefficient
extraction, without using Pieri to predict the values. The
[output](check_three.out) covers all 388 rotation classes with at least
three inverse descents for $3\le n\le7$. All pass. In 29 of the 360
qualifying classes at seven the inequality is strict for the chosen
index. For example $1432756$ gives $q^2+2q^3$ against $q^2+q^3$.
The bound does not claim equality, maximality, or a description of
every grade.
