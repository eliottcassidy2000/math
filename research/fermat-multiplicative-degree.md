# The least multiplicative difference degree for the marked cycles

**PROVED.** On a composite Fermat rung, the minimum degree needed to
separate even one pair of marked cycles is enough to separate every
pair interchanged by the half-rotation multiplier. This statement
uses differences in unit labels. The [spatial degree bound](fermat-carry-invariants.md)
concerns the input bits and still applies to the resulting observers.

Use the [marked equation](fermat-marked-cycles.md) with
$k=2^n$, $n\ge3$, $P=2^k+1$, $J=1+2^{k/2}$ and $U=(\mathbb Z/P)^\times$.
Double and triple on $U$. The common quotient
$$
             G=U/\langle2,3\rangle
$$
has one point per unit cycle of the Rule 90 update modulo rotation.
Tripling can equally be replaced by $3/4$, the [translated Collatz
branch](fermat-rule90-tripling.md#3-full-period-exact-rank-and-the-actual-squaring-times).
Write $D$ for multiplication by $J$ on $G$.

Given $Y:G\to\mathbb F_2$, set $\partial_aY(x)=Y(ax)+Y(x)$.
Say its multiplicative degree is at most $d$ if every product of
$d+1$ such differences vanishes. The directions $a$ are arbitrary
and repeats are allowed. This definition only needs the quotient.
The required witness condition is
$$
         \bigoplus_{j=2}^{k-2}\partial_JY([1+2^j])=1 .             \tag{1}
$$
Functions on $G$ extend by zero on nonunits, giving rotation- and
tripling-invariant functions on the full word space. All marks are units.

At a prime $G$ is trivial and (1) is impossible. Suppose $P$ composite.
Let $r$ be the number of distinct prime divisors and put
$$
 h=\min_{p\mid P}v_2(p-1),\qquad s=h-n-2,\qquad m=2^s,
 \qquad B=\binom{m+r-1}{r-1}.
$$
Then the minimum degree of a witness is **exactly $m$**. The full
space of functions of degree at most $m$ has binary dimension $B$.
Exactly $2^{B-1}$ of them satisfy (1). Every one of these witnesses
obeys $Y(Dx)=1+Y(x)$ on **all** of $G$. In particular an arbitrary
odd collection of unit marks would give precisely the same list
of minimum-degree witnesses.

## The intrinsic quotient and the local orientations

The multiplier $J$ has exact order $4k$ modulo every prime divisor
of $P$, since $2^k=-1$ there and $J^2=2^{1+k/2}$. Thus $h\ge n+2$.
In each cyclic group of units modulo an odd prime power $p^e\Vert P$,
$J$ is a $2^s$-th power since the group order has valuation at least
$n+2+s$ and $J$ has order $4k$ there too. Hence $J=b^m$ on $U$.
The Nim identity
$$
                     \partial_J=\partial_b^{\,m}
$$
follows by repeated squaring in characteristic two. This proves the
lower bound. At degree at most $m$, every first difference of
$\partial_JY$ vanishes, so this derivative is constant. The $k-3$
terms in (1) test that constant.

Every function of degree at most $m$ descends to
$$
                 V=G/G^{2m}
$$
since $\partial_{a^{2m}}=\partial_a^{2m}=0$. To compute $V$,
pick a generator modulo each $p$ and let $c_p$ read the exponent
modulo $2m$. These maps jointly identify $U/U^{2m}$ with
$(\mathbb Z/2m)^r$ by the Chinese remainder theorem and the
odd-order kernels of reduction to the residue fields. In these coordinates
$$
 c_p(J)=m\,[v_2(p-1)=h],\qquad c_p(2)=0 .
$$
Indeed $J$ has local exponent of valuation $v_2(p-1)-n-2$, and
$J^2$ generates $\langle2\rangle$. Write
$C=\sum_{p\mid P}v_p(P)c_p$. By $(3/P)=-1$, $C(3)$ is odd.
Also $C(J)=0$. In fact $h<k$ since $P$ is composite. Multiplying
the prime factors with multiplicities modulo $2^{h+1}$ shows that
the total multiplicity at the minimum $h$ is even, since
$P\equiv1\bmod 2^{h+1}$.

Thus the vector of 3 is primitive and its span meets $\ker C$
only at zero. Projection along this vector identifies $V$ with
$\ker C\simeq(\mathbb Z/2m)^{r-1}$. The vector of $J$ survives
unchanged as a nonzero vector with entries zero or $m$. Choose
coordinates on $V$ making it $m e_1$. Explicitly, for any prime
$p$ attaining the minimum one possible first coordinate is
$$
            A=c_p-c_p(3)C(3)^{-1}C\pmod{2m}.
$$
It sends $J$ to $m$ and 2 and 3 to zero. It is a primitive
coordinate on $V$ since it is the restriction of $c_p$ to $\ker C$
and has odd coefficient there in any basis where $J$ is $m$ times
a basis vector. The other coordinates can be adjusted by multiples
of $A$ to kill $J$.

## The Nim basis

Write $d=r-1$ and represent the coordinates of $x\in V$ by integers
in $[0,2m)$. The products
$$
       B_a(x)=\prod_{i=1}^{d}\binom{x_i}{a_i}\pmod2,
                   \qquad 0\le a_i<2m
$$
are a basis by triangularity. Each factor tests whether all one-bits
of $a_i$ are present in $x_i$, by factoring $(1+Z)^{x_i}$ into its
binary digits. The unit difference in direction $i$ lowers $a_i$
by one, killing a factor with $a_i=0$. Pascal's identity works
across the wrap because $(1+Z)^{2m}=1+Z^{2m}$ modulo two.

An arbitrary difference is a polynomial with zero constant term in
the unit differences, by writing each translation as a product of
unit translations. Hence a nonzero linear combination has degree
equal to the largest $\sum_i a_i$ present. For equality, apply
the unit differences with multiplicities from a largest term.
That term becomes one and all others vanish. There are exactly
$B$ basis terms of degree at most $m$. Only $a=m e_1$ has nonzero
$J$-difference in this range, since the derivative lowers $a_1$
by $m$. Its coefficient is therefore exactly (1). In particular
$$
                Y(x)=\binom{A(x)}m\bmod2
                     =\operatorname{bit}_s A(x)
$$
is a witness. This proves the dimension and count.

**Boundary.** Only the definition of multiplicative degree and
the construction of the quotient $G/G^{2m}$ are intrinsic here.
The arithmetic proof that $J$ survives uses a proper prime divisor.
The aggregate character $C$ alone kills $J$. The construction does
not establish survival for an unknown rung. Nor does it isolate the
two 13-hit cycles at $F_5$. The degree-one read takes one cycle
from each pair, including exactly one of those two.

## Small cases

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_multiplicative_degree.py`.
The [checker](../04-computation/experiments/fermat_multiplicative_degree.py)
certifies the prime factorizations by recursive order tests,
enumerates all binary functions on $V$ in these five cases and
evaluates the stated coordinate $A$ on every original mark and
its $J$-mate. Local coordinates use the first positive nonsquare
at each prime as the generator of the cyclic quotient. The last
column counts the original $1+2^j$ by phase $0,\ldots,2m-1$,
using the first minimum-depth prime in the checker's order.

| $n$ | Local depths | $m$ | Dimension | Witnesses | Original mark phase counts |
|---:|---|---:|---:|---:|---|
| 5 | 7, 7 | 1 | 2 | 2 | 12, 17 |
| 6 | 8, 8 | 1 | 2 | 2 | 33, 28 |
| 7 | 9, 9 | 1 | 2 | 2 | 56, 69 |
| 8 | 11, 11 | 2 | 3 | 4 | 76, 57, 65, 55 |
| 9 | 16, 11, 11 | 1 | 3 | 4 | 244, 265 |

At $F_8$ every multiplicative binary character invariant under
tripling misses the pairing. One quartic phase and its high bit
suffice. At $F_9$ the depth 16 of the first factor is irrelevant
to the minimum, which comes from the other two.

## Why the two 13-hit cycles still need a ternary coordinate

A function on $G$ has finite multiplicative difference degree
exactly when it is constant on the cosets of the subgroup of
odd-order elements. Indeed for $2^u$ exceeding the degree,
$\partial_{a^{2^u}}=0$ for every $a$, and powering by $2^u$
permutes the odd subgroup. Conversely the quotient by that
subgroup is a product of cyclic two-groups. The same Pascal
basis on each coordinate, with its own power-of-two length,
gives finite degree for every function there.

At $F_5$ the [marked enumeration](fermat-marked-cycles.md#what-would-close-the-argument)
gives unit cycle length $11{,}167{,}360$, common to all unit
starts by cancellation. Thus
$$
 |G|=\frac{640\cdot 6700416}{64\cdot 11167360}=6.
$$
The [two thirteens](fermat-two-thirteens.md) are the two signs over the identity cubic phase. The odd subgroup has order three. Even allowing arbitrarily high
finite degree, a binary difference observer cannot select a single
13-hit cycle or the pair of them among the six. The quadratic sign
selects three cycles at once. A read separating the two exceptional
cycles from the four others must also distinguish a ternary phase.
