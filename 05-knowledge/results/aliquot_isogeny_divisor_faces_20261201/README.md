# The 420 divisor chart: aliquot complement and missing isogeny faces

This builds on the repo's [four-prime tetrahedron](https://github.com/eliottcassidy2000/math/commit/7af8655ee65be0035c774bc2f5e8e58261342f05),
[the folded \(p^2qr\) divisor chart](https://github.com/eliottcassidy2000/math/commit/ea44263007b02dc5052521b4346844794bf6e033),
[ten odd positive-genus levels](../ten_odd_isogeny_levels_20261201/README.md),
and [the shifted aliquot fixed point at 20](../deficit_fixedpoint_fano_20261201/README.md).

## 1. Complement at 20 is an equation, not just nearby labels

For \(n>1\), let \(F(n)=\sigma(n)-n-1\), the proper-divisor sum
discarding 1. For distinct primes \(p,q\),
\[
F(p^2q)=(p+1)(p+q).
\]
Thus \(F(p^2q)=p^2q+1\), equivalently \(s(p^2q)-2=p^2q\), if and
only if
\[
q=1+\frac{2p}{p^2-p-1}.
\]
At \(p=2\) this gives \(q=5\), at \(p=3\) it is not integral,
and for \(p\ge5\) it is strictly between 1 and 2. So **20 is the
only fixed point of \(s-2\) of prime shape \(p^2q\)**.

For odd \(p\) the output \(F(p^2q)\) is even; the odd-output
case requires \(p=2\). For odd prime \(q\) the output is
\(F(4q)=3(q+2)\). It has exactly two distinct prime factors
disjoint from the input's primes precisely when \(q\ge5\) and
\(q+2\) is also prime. This is a genuine twin-prime selector, not
an infinitude theorem. In the first case, \(20\to21\) uses all
four primes of \(\{2,3,5,7\}\) and the product is
\[
20\cdot21=420=2^2\cdot3\cdot5\cdot7.
\]
Among these complementary twin-prime transports, 20→21 is also
the only one whose **output** is an allowed rational cyclic-isogeny
degree: in the [Mazur–Kenku list](https://arxiv.org/pdf/1509.00528#page=8),
the only product of 3 and a prime at least 7 is 21. The input
degree 20, by contrast, is already forbidden.

There is an exact second complement at 420:
\[
F(35)=5+7=12,\qquad 35\cdot12=420.
\]
These are the **only** divisors \(d>1\) of 420 with \(dF(d)=420\).
More generally for every twin pair \(q,q+2\) with \(q\ge5\),
take \(M=12q(q+2)\). Then \(dF(d)=M,\ d\mid M,\ d>1\)
has exactly \(d=4q\), plus \(d=q(q+2)\) when \(q=5\).

Here is a direct 24-case proof using formal \(t=q\).
Write \(d=2^i3^jt^k(t+2)^\ell\) with
\(i=0,1,2\) and \(j,k,\ell=0,1\). From multiplicativity
\(F(d)-M/d\) is a polynomial in \(t\); its entries are:

| \((i,j)\) | \((k,\ell)=00\) | 01 | 10 | 11 |
|---|---|---|---|---|
| 0,0 | \(-12t^2-24t-1\) | \(-12t\) | \(-12t-24\) | \(2t-10\) |
| 0,1 | \(-4t^2-8t\) | \(-3t+5\) | \(-3t-5\) | \(t^2+10t+7\) |
| 1,0 | \(-6t^2-12t\) | \(-5t+4\) | \(-5t-10\) | \(t^2+8t+2\) |
| 1,1 | \(-2t^2-4t+5\) | \(4t+23\) | \(4t+7\) | \(6t^2+36t+33\) |
| 2,0 | \(-3t^2-6t+2\) | \(12\) | \(0\) | \(3t^2+20t+17\) |
| 2,1 | \(-t^2-2t+15\) | \(15t+59\) | \(15t+25\) | \(16t^2+88t+82\) |

The \(d=1\) row entry uses the formal formula only and is
excluded. For \(t\ge5\) only the two stated cells can vanish.
The second one is the additive balance \(q+(q+2)=4\cdot3\).
So a linear additive test and a multiplicative complement single
out the first twin-prime block.

These complement arrows are not cycles: \(F\) continues as
\(20\to21\to10\to7\to0\) and
\(35\to12\to15\to8\to6\to5\to0\), with zero marking an exit.
The first trace passes through **both** Chan–Pak gaps in the
order 21 then 7. They sit in different isogeny regimes:
21 is positive genus with four rational noncusps, whereas 7 is
genus zero with a rational one-parameter family. This is an
exact instance of the different observables, not a path-count
proof.

## 2. What survives the divisor projection

The proper nonunit divisors of \(P=p^2qr\) form the exponent
chart \(C_3\times C_2\times C_2\) with its two extreme corners
deleted. The \(p\)-exponent slices have sizes \(3,4,3\).
On all 12 labels one can reflect coordinates independently.
For \(p\), reflection means \(0\leftrightarrow2\) and fixes 1.
The middle four carry the two free \(q,r\) toggles; the full
complement \(d\mapsto P/d\) also acts on the punctured chart and
has five pairs, no fixed label. Notice that the exact (unitary)
divisors of \(P\) have \(p\)-exponent 0 or 2, not 1. Thus the
formal \(p\)-toggle corresponds to the full prime-power direction,
never to an exact-divisor \(w_p\) on \(X_0(P)\). These divisor
reflections are combinatorial operations and are not asserted to
be an action on rational points of \(X_0(P)\).

There are two sharp comparisons with the ten odd sporadic levels.

* Their ten labels form an antichain, so cannot be the punctured
  divisor poset itself. In fact the intersection with divisors of
  **any** \(p^2qr\) has size at most three: the seven prime labels
  use one support coordinate each; 27 needs exponent three and
  cannot appear; one of 15/21 uses two coordinates disjoint from
  the seven prime labels; both use all of \(3,5,7\). The bound
  is attained by taking three of the seven prime labels as primes
  in the divisor chart.
* The four rational noncuspidal points at each of 15 and 21
  really do carry the two independent exact-divisor toggles,
  \(w_3,w_5\) and \(w_3,w_7\). With a chosen initial point this
  gives a bijection to a Boolean divisor square, and Fricke is
  the complement. This matches the middle-four slice of the
  old chart. It does not match the **whole** ten-level Fricke
  bookkeeping, which has six fixed points among 20 objects.

The faces of the 420 chart retaining the squared coordinate
have tops \(60,84,140\), each with ten proper nonunit labels.
They collect respectively \(\{15\},\{21\},\varnothing\) of the
ten odd sporadic levels. Its odd facet of top 105 contains
both 15 and 21 but is Boolean, with only six proper nonunit
labels. If the repeated prime is changed to 3, the chart with
top 315 contains both, still never making them simultaneous
on one rational elliptic curve.

## 3. The arithmetic tetrahedron has edges that cannot close a face

Make a simplicial complex on rational isogeny prime directions:
a set of primes is a face if some single elliptic curve over
\(\mathbb Q\) has rational cyclic isogenies of every listed
prime degree. The set is a face iff its squarefree product
is an allowed rational cyclic degree. Indeed the direct sum
of the rational prime-order kernel subgroups is rational and
cyclic by coprimality, and a cyclic kernel has its unique
prime-order subgroups.

On \(\{2,3,5,7\}\), the allowed pair products are
\(6,10,14,15,21\); 35 is missing. Yet **neither** triangle in
this edge graph fills: \(\{2,3,5\}\) would require 30, and
\(\{2,3,7\}\) would require 42. The other rational isogeny primes
are isolated in this specific compatibility graph. In particular,
the two 15 and 21 Boolean squares cannot be glued over their
shared 3 direction on one rational curve: 5 and 7 alone would
force 35, and all three would force 105. They cannot even occur
on different curves in the same rational isogeny class. Availability
of a rational order-\(p\) kernel is preserved across every rational
prime-degree isogeny: transfer it when the degrees are coprime,
and use the dual in degree \(p\). Any rational isogeny decomposes
into such steps after removing scalar multiplication (its kernel
contains the full smaller torsion factor in its invariant-factor
description, then the remaining cyclic kernel has its rational
prime-order filtration).

The earlier tetrahedron distinguished \((2,3,5)\) from \((2,3,7)\)
by spherical versus hyperbolic angle sum. These are exactly the
two locally compatible but unfilled triples above. Their signed
curvature excesses are \(1/30\) and \(-1/42\):
\(1/2+1/3+1/p-1=(6-p)/(6p)\). Here the obstruction applies on
**both** sides of zero and comes from global rational kernel
compatibility, not geometry. In the same way, a Moore matching
chart may satisfy each pair test without supporting the joint
circuit. No equivalence of the existence problems is asserted.

Finally, 420 itself contains 24 divisor addresses but only 12
allowed isogeny degrees among them:
\[
1,2,3,4,5,6,7,10,12,14,15,21.
\]
In particular both aliquot-complement arrows start at disallowed
degrees (20 and 35) and land at allowed degrees (21 and 12),
one positive genus and one genus zero. This is a deliberately
restricted 24-address example of bookkeeping versus realization.

Run [replay.js](replay.js) with Node to check the arithmetic,
24 polynomial cases and rational-degree projections from the
published classification.
