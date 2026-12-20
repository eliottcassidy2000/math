# How soon a second null vector must show a turn

**PROVED with cited character-sum inputs.** Put $n\ge33$,
$k=2^n$, $P=2^k+1$. Use the [one-round word](fermat-first-round-rank.md)
$a=[U^2\cup3U^2]$ on residues, zero on nonunits. Write
$$
                   v(x)=1+[x=0]+a(x)
$$
with binary addition. This always belongs to the kernel of
$(a(i+j))_{i,j\bmod P}$. At a prime it vanishes. At a composite it
is independent of the constant vector, and its first positive one
is an isolated prime $\ell$ with
$$
                 5\le\ell\le P^{0.1317}.                       \tag{1}
$$
Asymptotically one can replace $0.1317$ by
$\alpha+o(1)$, $\alpha=1/(1+4\sqrt e)$. The exponent concerns
the **first missed input**, not the support size of the vector.

Indeed cyclic convolution satisfies $a*a=a$ by squaring in
characteristic two and $a(2x)=a(x)$. The sign reversal in the
matrix is harmless since $-1$ is a power of two, and $a$ has
even weight. The occupied inputs form a subgroup of the units.
Thus a first positive miss before $P$ must be prime. It is
at least five, and both neighbors are occupied since
$\ell+1=2((\ell+1)/2)$. A composite has a miss at its least
prime factor $p_0$ at the latest.

## A proper character and the exponent

A composite $P$ has at least two distinct prime divisors by the
[prime-power exclusion](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle).
There is a quadratic character $\chi$ of squarefree modulus $D$,
a product of one or two prime divisors of $P$, such that
$$
                  \chi(3)=1,\qquad p_0\le D\le P/p_0 .
$$
Use the Legendre symbol at a prime with 3 a square if possible.
Otherwise take the product at two distinct primes. In this
second case $P$ must have at least three prime factors counted
with multiplicity, by the negative Jacobi sign of 3.
Every occupied input has character one.

By [Pollack, Theorem 1.1](https://www.pollack-math.net/hudson.pdf#page=2),
for each $\epsilon>0$ and all sufficiently large $D$, there is a
prime with character $-1$ below $D^{1/(4\sqrt e)+\epsilon}$.
Here $D\ge4k+1$ tends to infinity. This gives
$\ell\le\min(p_0,(P/p_0)^{1/(4\sqrt e)+\epsilon})$ and the
claimed asymptotic exponent. A miss need not be a unit.
The explicit estimate (1) is proved below without using
an unspecified threshold for this theorem.

## Many turns inside intervals

For integers $1\le H\le X$, $X+H<P$, count edges $j,j+1$
inside $[X,X+H]$ on which $v$ changes. At a composite write
$R=\max(\sqrt X,\ell)$. For every fixed $\epsilon>0$, if
$H^2/(XR)\ge P^\epsilon$, the number of these edges is at least
$$
                       \frac{H^2}{XR} P^{-o(1)}.               \tag{2}
$$
The estimate is uniform under that restriction as $n$ grows.
In particular every interval $[X,2X]$ with
$P^{\alpha+\epsilon}\le X<P/2$ contains polynomially many
changes. These are consecutive inputs in the original variable.
In the two [Collatz centers](fermat-collatz-centers.md), taking
$z=2j+1$ gives $v(z-1)=v(j)$ and $v(z+1)=v(j+1)$.
Only the residue is shared between the two branch lifts.

To prove (2), put a power of two and $\ell$ times a power of
two in $[2R,4R)$. They have opposite values, so there is a
turn $u,u+1$ between them. For every occupied integer
$$
                d\in [X/u,(X+H)/(u+1)]
$$
the interval $[du,d(u+1)]$ contains a turn, since multiplying
by $d$ preserves both values. These intervals are disjoint
since $d\le 2X/u<u$. The allowed interval for $d$ has length
$\gg H/R$ by $Hu\gg X$ with a factor tending to infinity,
and upper endpoint at most $X/R$.

Take the square roots of both endpoints. The resulting interval
has length $L\gg H/\sqrt{XR}$. It contains $\gg L$ integers
coprime to $P$. Indeed inclusion-exclusion has error at most
$2^{\omega(P)}=P^{o(1)}$ since each prime is at least $4k+1$,
and $\varphi(P)/P$ tends to one by the same bound.
Among these integers at least $L^2 P^{-o(1)}$ ordered pairs
are in the same coset of the occupied subgroup, whose index
is $2^{\omega(P)-1}$. Their products are occupied because
that quotient has exponent two. Each product occurs at most
$P^{o(1)}$ times. For the latter elementary divisor bound,
fix $\eta>0$, use $a+1\le p^{\eta a}$ for primes
$p\ge2^{1/\eta}$, and absorb the bounded ratios for the
finitely many smaller primes into a constant. This proves (2).

## Explicit bound from the first unknown width

Assume for contradiction $P$ is composite and
$\ell>Y=P^c$, $c=0.1317$. In particular every prime dividing
$D$ exceeds $Y$, and $Y<D<P^{1-c}$. Use natural logarithms
and set
$$
 L=\log P>5.9\cdot10^9,\quad r=8192,\quad \mu=1/40000,
 \qquad N=\lfloor D^{(1+1/r)/4}P^\mu\rfloor .
$$
Write $S=\sum_{t=1}^N\chi(t)$. We give the constants for a
Burgess averaging argument because the modulus has at most two
prime factors, each much larger than the shift length below.

**Lower bound.** Every $Y$-smooth integer has character one.
If $N\le Y$ then $S=N$. Otherwise bounding the exceptions by
multiples of primes above $Y$ gives
$$
 \frac SN\ge1-2\sum_{Y<p\le N}\frac1p
 \ge1-2\log\frac{\log N}{\log Y}-\frac{40}{\log Y}
 >8\cdot10^{-5}.
$$
Indeed $((1-c)(1+1/r)/4+\mu)/c<1.648645$.
For the prime sum one needs only
$|\sum_{p\le x}(\log p)/p-\log x|\le10$ for $x\ge2$,
followed by partial summation. To check it at integers $b$,
use
$$
 b\sum_{p\le b}\frac{\log p}p-\sum_{p\le b}\log p
 \le\log(b!)\le b\sum_{p\le b}\frac{\log p}{p-1}.
$$
The middle quantity is between $b\log b-b$ and $b\log b$.
The sum of $\log p$ is below $4b$ by bounding each dyadic
block via the middle binomial coefficient at its right endpoint.
The difference between the two weighted prime sums is at most
$\sum_{j\ge2}2j^{-3/2}\le4$. Rounding $x$ down costs less than one.

**Upper bound.** Put
$$
 C=2^{20},\quad B=\lfloor D^{1/(2r)}\rfloor,
 \quad A=\lfloor N/(CB)\rfloor,\quad
 M=\#\{a\le A:(a,D)=1\},
$$
using positive indices. We have $AN<D$, $M\ge A/2$,
$A\ge N/(2CB)$ and $B^r\ge\sqrt D/2$ directly from the sizes.
Average the shifted sums over such $a$ and $1\le b\le B$,
using shifts $ab$. Their difference from $S$ is at most $2N/C$.
With $I(x)$ counting pairs $(t,a)$ with $t/a=x\bmod D$ in these
ranges and $F(x)=\sum_{b\le B}\chi(x+b)$, this gives
$$
 |S|\le 2N/C+\frac1{MB}\sum_{x\bmod D} I(x)|F(x)|.
$$
Here $\sum I=MN$ and $\sum I^2\le 2NA(1+\log A)$.
Indeed a collision gives the integer equality $ta'=t'a$ since
$NA<D$. Write $a,a'$ as a common factor times a coprime pair
with maximum $j$. There are at most $2j$ choices of the pair,
$A/j$ common factors and $N/j$ choices of the corresponding
multiple for $t,t'$.

In the expansion of $\sum|F|^{2r}$ at most $(2r)^r B^r$ tuples
have every shift occurring evenly, by pairing the slots. Every
other tuple gives a polynomial with an odd-multiplicity root
modulo each prime dividing $D$, since $B<Y$. By the
[Weil bound, Theorem A.1](https://link.springer.com/article/10.1007/s40879-021-00521-5),
each local complete sum has magnitude at most $2r\sqrt p$.
Multiplying over at most two primes gives
$$
     B^{-2r}\sum |F|^{2r}\le
      (2r)^rD/B^r+(2r)^2\sqrt D\le3(2r)^r\sqrt D .
$$
Hölder applied to $I^{1-1/r}I^{1/r}|F|$ and the preceding bounds
now gives
$$
 \frac{|S|}N\le\frac2C+
 \left(\frac{4(1+\log D)}{MN}\,3(2r)^r\sqrt D\right)^{1/(2r)}
 \le\frac2C+\sqrt{2r}\,[192C(1+L)]^{1/(2r)}e^{-\mu L/r}
 <5\cdot10^{-6}.
$$
The last expression decreases for $L\ge5.9\cdot10^9$.
This contradicts the lower bound and proves (1).

**OPEN.** The interval and prefix bounds locate a miss conditional
on compositeness. They do not force a miss independently. Even
the shortened prefix has exponentially many positions in $k$.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_first_round_turns.py` for the rational inequalities in the explicit bound. The checker uses lower partial sums for exponentials with positive arguments. It makes no assumption about a particular factorization.
