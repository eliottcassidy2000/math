# A one-contact successor at every binary address and two synchronized prime examples

**PROVED with a four-row finite certificate.** Fix a forward chain,
add $a\to b$, and encode the wins of $a,b$ over a site by $2u+v$.
Let $V$ be any binary word, allowing empty and leading zeros.
Write $x$ for its binary value and $h(V)$ for the Hamilton path
count on $V$ with only apex $b$. On the full two-apex tournament,
with no terminal, one contact gives
$$
 \begin{aligned}
 H(V121321)&=160+194x+15h(V)=G(x),\\
 H(V121121)&=162+194x+15h(V)=G(x)+2 .
 \end{aligned}                                                    \tag{1}
$$
The edited arc joins $a$ to the fourth site from the start of
the displayed suffix, as in the [one-contact problem](chan-pak-contact-flip-count.md).
If $V$ begins in 1 or is empty, both tournaments are strong.
Indeed $b$ reaches the first site and the last reaches $a$,
giving a spanning cycle with the two apices.

There are $\Theta(X)$ normalized strong presentations of (1)
with both counts at most $X$. Use the ordinary binary expansion
at each positive $x$ and the empty word for zero. Then
$1\le h(V)\le1+x$, as shown below. This distinguishes width
from common height. One bit per site suffices to reach the
counting threshold when the second apex enters late. Different
presentations may have the same integer height.

## Why the increment survives an arbitrary binary prefix

For any nonempty binary prefix $U$ of value $y$ ending in bit $j$
and any fixed four-letter tail $W$, the count $H(UW)$ is a
linear combination of
$$
                     1,\qquad j,\qquad y,\qquad h(U).
$$
To prove this, allocate sites to the gaps before, between and
after the two apices. In order $a,b$, no prefix site can start
the middle gap since $a$ loses to the whole prefix. The alternatives
are all prefix sites in the initial gap, or a final gap begun
at a $b$-win. The latter count is $y$, by the position of its
first site. Both alternatives leave the initial gap empty or
ending in a loss for $a$, the same boundary condition.

In order $b,a$, no prefix site can start the final gap. With
all prefix sites in the initial gap, the last bit is needed.
Otherwise the middle gap starts at a $b$-win and ends in a loss
for $a$ within the prefix. There are $y$ such assignments. Of
these $h(U)-(1-j)$ have the initial gap empty or ending in a
loss for $b$, by the one-apex count with the middle gap nonempty.
All completions depend only on these boundary conditions. This
proves the four-coordinate assertion.

**FINITE-EXACT.** Direct subset path counting gives the following
independent rows. For a subset and final vertex the recursion
sums counts ending at its inneighbors after deleting it, starting
with singleton counts one.

| $U$ | $j$ | $y$ | $h(U)$ | $H(U21121)$ | $H(U21321)$ |
|---|---:|---:|---:|---:|---:|
| 00 | 0 | 0 | 1 | 75 | 71 |
| 01 | 1 | 1 | 1 | 177 | 175 |
| 10 | 0 | 2 | 3 | 299 | 295 |
| 11 | 1 | 3 | 1 | 371 | 369 |

Consequently the columns are
$60+5j+97y+15h(U)$ and $56+7j+97y+15h(U)$.
Their difference is $4-2j$. Put $U=V1$. The final 1 adds a sink
in the one-apex board, so $h(U)=h(V)$ with $h(\varnothing)=1$.
Substitution gives (1).

## Moving both binary prefixes in ratio seven

Use the [last-win binary recurrence](chan-pak-last-win.md)
$$
 P(0)=0,\qquad P(2q+j)=P(q)+j(q+(q\bmod 2)).
$$
Equivalently $P$ sums $2^{d-1}+[d=1]$ over pairs of ones at
distance $d$. On a word $v_1\dots v_t$ of value $x$, split at
the single apex. Empty sides, clean cuts and overlapping index
ranges give respectively
$$
 h(V)=v_1+1-v_t+\sum_{i<t}(1-v_i)v_{i+1}
       +\sum_{i<j}2^{j-i-1}v_i(1-v_j)
     =1+x-(x\bmod 2)-P(x).
$$
The last expression also works at zero. Thus
$$
                  G(x)=175+209x-15P(x)-15(x\bmod2).
$$

Choose $z=0$ to synchronize lower counts or $z=2$ for upper
counts. For positive $a,b$, let $m$ be the bit length of $b$,
let $b^*$ be its $m$ bits reversed as an integer, and put
$$
 x_q(e)=qa\,2^{m+e}+b,\quad q=1,7,\quad e\ge1.
$$
The intervening zero prevents adjacency corrections between
the fields. The cross term in $P(x_q)$ is exactly $qa\,b^*2^e$
by multiplying their two binary sums. Hence
$$
 G(x_q(e))+z=qa(209\cdot2^m-15b^*)2^e+G(b)+z-15P(qa).
$$
In particular
$$
 G(x_7(e))+z=7(G(x_1(e))+z)
 \quad\Longleftrightarrow\quad
 15(7P(a)-P(7a))=6(G(b)+z).                               \tag{2}
$$
This criterion is independent of the number of separating
zeros. Each solution realizes four actual counts
$p,p+d,7p,7p+d$ for every $e\ge1$, with
$p=G(x_1(e))+z$ and $d=2-2z$. Each horizontal difference
is a single contact flip. The boards at $p$ and $7p$ may
have different orders.

| $a$ | $b$ | $z$ | $P(a)$ | $P(7a)$ | $G(b)+z$ | $p$ |
|---:|---:|---:|---:|---:|---:|---|
| 45299 | 645 | 0 | 36636 | 204890 | 128905 | $9256442959\cdot2^e-420635$ |
| 117599 | 3897 | 2 | 115220 | 495014 | 778815 | $96242904001\cdot2^e-949485$ |

**FINITE-EXACT.** Trial division proves that all three displayed
entries in each row are prime. The fourth tournament count is $7p$.

| line | $e$ | $p$ | $p+d$ | $7p+d$ |
|---|---:|---:|---:|---:|
| lower | 14 | 151657561019621 | 151657561019623 | 1061602927137349 |
| upper | 2 | 384970666519 | 384970666517 | 2694794665631 |

The [checker](../04-computation/experiments/chan_pak_contact_flip_family.py)
computes the prefix certificate by adjacency, tests (1) on all
binary words through length eight, checks (2) on both rows and
evaluates the four actual heights at $1\le e\le20$ and $23,61,128$.
It tries all possible odd divisors through each square root.

    python3 -B 04-computation/experiments/chan_pak_contact_flip_family.py

## Two independently variable runs of zeros

**PROVED with integer certificates.** The same synchronized construction
gives $\Theta((\log X)^2)$ **distinct** values of $p\le X$ on each
of two surfaces. In (2) take $a=r2^k+u$, $b=s2^k+v$ and allow every
$e\ge1$ independently.

| $z$ | $r$ | $s$ | $u$ | $v$ | $k$ | $I_0$ | $I_1$ |
|---:|---:|---:|---:|---:|---|---:|---:|
| 0 | 1900352 | 15735 | 3267 | 870 | $\ge16$ | $-414335$ | $-18984961875/1024$ |
| 2 | 924976 | 11625 | 1787 | 1347 | $\ge15$ | $-549015$ | $-20089611555/2048$ |

Write $R(w)=w^*/2^{\mathrm{bitlength}(w)}$ and $Q(w)=7P(w)-P(7w)$.
Since $7u,v<2^{k-1}$, applying the same cross-term formula again
reduces (2) to the two checked identities
$$
 Q(r)+Q(u)+6P(s)=2(G(v)+z)/5,\qquad
 7r(R(u)-R(7u))=2s(209-15R(v))/5.
$$
The intercept $G(b)+z-15P(a)$ becomes $I_0+I_1 2^k$, where
$I_0=G(v)+z-15(P(s)+P(r)+P(u))$ and
$I_1=s(209-15R(v))-15rR(u)$. Restrict temporarily to $e\ge k$.
The slope times $2^e$ is divisible by $2^k$, so the exponent of
two in $p-I_0$ is exactly $k-10$ or $k-11$, respectively.
Thus $p$ recovers $k$, then $e$ by strict increase. Since
$p\asymp 2^{2k+e}$, this sector gives the lower bound and counting
all parameter pairs gives the upper bound. Both rows and the two
intercept coefficients are checked by the same script using exact
fractions.

**OPEN.** The neighbor of $7p$ is $7p+d$. Multiplying both
entries would require $7(p+d)$ on the other side. The two one-parameter families alone have
only $O(\log X)$ members below $X$. Neither infinitely many
prime examples nor coverage of arbitrary prescribed primes
follows from the linear number of presentations in (1).
