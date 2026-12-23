# The selected gap survives all ordinary components through order six

**PROVED with finite arithmetic.** The [same-gap bracket](chan-pak-same-gap-bracket.md)
can be chosen so that, at its $x$, every strong host with the same
scaled lower terminal and last-site rule satisfies
$$
                         |N-p|\gg At/(\log p)^{58}                \tag{1}
$$
if the ordinary word before the fixed site has strongly connected
components of order at most six. All ordinary sizes, products and
contact masks are allowed. The corresponding bound for $7N,7p$
is immediate. The two signs and the simultaneous conclusions of
the bracket are retained. This does not exclude other gap multipliers,
a second free row or larger components.

The [order-five argument](chan-pak-placement-hole.md#all-components-through-order-five)
used injective digits after fixing the tile type. At order six some
digits have four different masks. Instead we average over the low
digits of the gap. Even the resulting one-step sum is greater than
one. The repair keeps track of which primes have already divided the
suffix often enough to constrain the prefix.

## Finite inputs and the relevant interval

Use the [ordinal products](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word)
and the notation of the order-five argument. The 35 strong types at
order six include these 24 with $\gcd(g,f)=1$.

| $(g,f)$ | multiplicity | $(g,f)$ | multiplicity |
|---|---:|---|---:|
| $(17,224)$ | 2 | $(19,256)$ | 2 |
| $(23,272)$ | 2 | $(23,296)$ | 2 |
| $(25,304)$ | 2 | $(29,320)$ | 4 |
| $(31,328)$ | 2 | $(37,352)$ | 1 |
| $(37,376)$ | 4 | $(41,416)$ | 1 |
| $(43,424)$ | 2 | | |

Include the three earlier coprime types $(1,2),(5,32),(11,100)$.
For every remaining type through order six, three or thirteen
divides both entries. The odd prime factors of all $f$ form
$$
                \mathcal L=\{3,5,7,11,13,17,19,37,41,47,53\}.
$$
Choose $x$ with the bracket's prescriptions, adding
$v_3(x)=2$, $v_7(x)=v_{11}(x)=v_{13}(x)=1$ by lifting the required
zeros, and making $x$ a unit at every other prime of $\mathcal L$.
At 17 and 53 this already follows from $A,\beta$ and the inverse
condition. At 19, 37, 41 and 47 we may exclude zero as well as
the at most five forbidden classes if the prime divides $q$.
Only these first digits need be fixed at such primes. Higher powers
of $q$ may use any compatible lifts. Keep $t\equiv2G_0\bmod16$.

The divisor argument bounds the total number of noncoprime tiles
by five. The coprime tiles use ten primes in $g$,
$$
            \mathcal G=\{5,11,17,19,23,29,31,37,41,43\}.
$$
For all these tiles $g^8<f^5$, and $2g\le f$ for every tile.
The finite checks enumerate permutation orbits of all labelled
tournaments at order six and use the earlier representatives below it.

Split an admissible word into $VB$ just after the last active tile.
Then $x=P_V f_B$ and $d=1-Q/f=d_V g_B/f_B$. Write $f_B=2^l w$
with $w$ odd. Since $f_B\mid x$, $l\le b+2$ and the prescribed
valuations on $\mathcal L$ give $w=O(1)$. Thus $f_V\gg t$.
The first tile must be active for strength, so $P_V\asymp f_V$,
the ordinary size $n=O(\log p)$, and $d_V\gg1$ by the final contact.
Consequently
$$
 g_V\ll f_V^{5/8},\qquad
 xd=P_Vg_Bd_V\gg f_Vg_B,\qquad
 ng/(xd)\ll (\log p)t^{-3/8}.
$$
As before, with $U=2^{b+7}d$, $j=(x-h_0)/t\in[49,51]$, and $G=5G_0$
the intended product, the ordinal estimate gives
$$
 \frac{N-p}{At}
   =j-U\left(1+O(G_0/t+(\log p)t^{-3/8})\right)+O(G/t).
$$
This includes the possible $S$ term since $S\le g$. Only
$48\le U\le52$ needs covering. In that range
$U=2^{b+7-l}g_B d_V/w$ forces $l=b+O(1)$ and $g_B=O(1)$,
so only boundedly many triples $(l-b,w,g_B)$ are relevant.

## Charge a whole suffix to one residue

Fix a small $\rho>0$ as below. Scan $V$ from the right until
the suffix $Y$ first satisfies $r_Y=g_Y/f_Y\le\rho$.
Then $r_Y\asymp\rho$ and $Y$ has length at most
$D=\lceil\log_2(1/\rho)\rceil$. There are enough tiles in $V$
since $f_V\gg t$ and $D=O(\log\log p)$.
Write $V=LY$. For the given suffix and triple,
$$
 d_V=1-(g_Y+Q_Y)/f_Y+r_Yd_L,\qquad
 x\equiv f_B g_L P_Y\pmod{f_B f_Y}.                              \tag{2}
$$
Thus $U$ lies in a real interval of length $O(\rho)$ determined
without $L$. For each proposed value of $g_L$ the second condition
has probability $O(1/f_Y)$, **including collisions of masks and
common factors of $g_L$ with $f_Y$**.

Here probability means uniform low digits of $t$ subject to the
fixed local prescriptions. Indeed the slope of $x$ in $t$ is
$2^{b+7}$. Hence (2) is empty or one class modulo
$f_B f_Y/\gcd(f_B f_Y,2^{b+7})\gg f_Y$, since $l=b+O(1)$.
All these reduced moduli divide a fixed constant times
$(\operatorname{lcm}_i f_i)^D$, a power of $\log p$ at most.
Include in this common modulus the fixed local factors above,
including the inverse condition at $A$. Conditioning on one fixed
progression of bounded modulus loses only a constant in probability.
For primes of $q$ in $\mathcal L$ only their first digits were
used, and all other primes of $q$ can be imposed after this averaging
since they are coprime to the common modulus. This avoids a loss
depending on $q$.

## Which primes have crossed their prescribed valuations?

Let $\mathcal C=\mathcal L\cap\mathcal G=\{5,11,17,19,37,41\}$.
For any suffix $Z$ of $V$ define
$$
          T(Z)=\{\ell\in\mathcal C:v_\ell(f_Z)>v_\ell(x)\}.
$$
If $V=L'Z$, the identity $x=f_B(f_ZP_{L'}+g_{L'}P_Z)$ forces
$v_\ell(g_{L'})\le v_\ell(x)$ for each $\ell\in T(Z)$.
In particular for $T=T(Y)$ there are only
$O((\log p)^{10-|T|})$ candidate products $g_L$. The five
possible exceptional occurrences contribute only a bounded factor.

For a mask on tile $i$ give it weight
$$
               w_i(s)=\frac1{f_i}(g_i/f_i)^s .
$$
For each $S\subseteq\mathcal C$ let $\mathcal A_S$ contain the
coprime tiles with all masks such that no prime of $S$ divides
$g_i$ and no prime of $\mathcal C\setminus S$ divides $f_i$.
Set $s_S=1-(10-|S|)/58$. The exact rational checks give
$$
      \sum_{i\in\mathcal A_S}w_i(s_S)<0.9992
                \quad\text{for all 64 choices of }S.             \tag{3}
$$
Each of the $2^n$ masks on an order-$n$ representative counts
separately. The largest upper bound occurs at $\{5,41\}$.
For comparison, ignoring all restrictions gives a sum greater
than $1.043$ even at $s=1$.

To apply (3), keep appending tiles to the left of the scanned suffix
$Z$, so $S=T(Z)$ only grows. Besides the five exceptional occurrences
set aside the following steps.

* When $\ell\notin S$, set aside a step with $\ell\mid f_i$.
  There are at most $v_\ell(x)+1$ such steps per prime.
* After $\ell$ enters $S$, set aside a step with $\ell\mid g_i$.
  There are at most $v_\ell(x)$ such steps by the bound on the
  entire remaining prefix at that first crossing.

This leaves boundedly many runs, each over some $\mathcal A_S$
with $S\subseteq T$. At the final exponent $s_T\ge s_S$ their
sums of weights still satisfy (3). Summing arbitrary lengths by
geometric series and allowing the bounded set-aside steps from
the full finite menu yields
$$
          \sum_{Y:\,T(Y)=T}\frac{r_Y^{s_T}}{f_Y}\ll1,             \tag{4}
$$
where the sum is over suffixes allowed by the preceding restrictions.
No independent distribution of successive digits is assumed.

## Fix the real interval after the low digits

Enlarge each candidate interval by $3\rho$ on both sides.
From (2), the product bound and (4), the expected total length is
$$
 \ll\sum_{T\subseteq\mathcal C}
     (\log p)^{10-|T|}\sum_{Y:\,T(Y)=T}\frac{\rho}{f_Y}
 \ll\sum_T(\log p)^{10-|T|}\rho^{1-s_T}.
$$
Take $\rho=c(\log p)^{-58}$. For sufficiently small fixed $c$ this
is less than one. Fix a low residue class giving total length below
one. Choose a point of $[49,51]$ outside these enlarged intervals
and an interval of length $\rho$ on one side of it inside $[49,51]$.
Every $j$ there stays at distance at least $2\rho$ from all potential
$U$ in $[48,52]$.

The real preimage in $t$ has length $\asymp\rho p^\epsilon$.
Inside it take the translated interval of length $W=p^{\epsilon/2}$
from the bracket. The total progression costs at most
$q(\log p)^{O(1)}$, so the same power-saving exceptional-set argument
and both sieves apply with strict exponent slack. The errors above
are $o(\rho)$ for bounded $U$, and $U>52$ gives fixed separation.
This proves (1). The stronger earlier separations for smaller menus
can be retained simultaneously by taking their enlarged covers to
have lengths below a quarter each and using the least interval length.

## Reproduction

Run `python3 -B 04-computation/experiments/chan_pak_six_obstruction.py`.
The checker enumerates the strong types of order six, tests the shared
primes, and uses rational upper bounds in all 64 phases.
