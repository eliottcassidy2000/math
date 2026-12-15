# Where a first Gilbreath failure with three decreases would have to occur

**PROVED using the linked analytic results.** Let \(q_0=3,q_1=5,\dots\)
list the odd primes, \(g_i=(q_{i+1}-q_i)/2\), and \(D\) be absolute
adjacent difference. Gilbreath asks for \((D^N g)_0\le1\) for every
\(N\). At a first violation \(h\ge2\), trace larger parents from the
apex back to a top gap \(G\). Read that path forward. Each drop equals
the height of the skipped sibling. Count only strictly positive drops.

Every sufficiently late first failure requires at least three drops.
If there are exactly three, write their sizes as \(a,b,1\) and the
rows they enter as \(1,u,s+1\). Then \(h\) is **even** and, with
\(\alpha=21/40\),
\[
 \log\log N\ll u\ll N^\alpha(\log N)^{\alpha-1},
 \qquad s\gg_\epsilon N^{1-\epsilon}\quad(0<\epsilon<1).
\]
Put \(J=h+1,\ K=J+b=G-a\). Every odd prime divisor of \(K\) at
most \(u+1\) divides \(a\). Also \(3\mid aG\). In particular for
\(a=1\), \(3\mid G\) and **all** odd prime factors of \(K\) exceed
\(u+1\). If \(K\) is then a power of two, its exponent is odd.

The upper bound uses a fixed-depth result uniform over all moduli at
the shorter exponent \(21/40\). The lower bound uses a different
result allowing growing depth. Neither estimate supplies a numerical
first safe threshold. Gilbreath remains **OPEN**.

## Fixed-depth lemma at exponent 21/40

For every fixed integer \(R\ge0\), there exists \(C_R\) such that in
every sufficiently large \([X,X+C_R X^\alpha]\), form the consecutive
prime half-gaps using only primes in the interval. For every \(0\le
d\le R\), the gcd of the pairwise differences of entries in \(D^dg\)
is one. Thus **no** modulus \(m\ge2\) makes a row constant.

Combine the [fixed-modulus exit construction](gilbreath_pointwise_fixed_depth_residue_breaks_20261214.md)
with the [bounded positive witness](hardy_gilbreath_uniform_modulus_fixed_depth_via_bounded_positive_prime_cones_20261214.md).
The order of the choices is important. We need just three packets.

Use [Alweiss–Luo, Theorem 1.1](https://arxiv.org/pdf/1707.05437#page=4)
at \(\delta=\alpha\). Choose a fixed \(k\) large enough for \(R+3\)
prime values of admissible linear forms. Let \(M\) be the product of
primes up to \(k\). Given any fixed \(W\) divisible by \(M\), and
\(k\) distinct nonnegative offsets \(H_i\) divisible by \(W\), we
can force at least \(R+3\) **consecutive** primes among translates of
those offsets, all congruent to a chosen sign \(\pm1\bmod W\).

Indeed for each missing integer offset \(t\) in the span choose a
distinct prime \(r_t\) larger than the span and coprime to \(W\).
Take \(A=W\prod r_t\) and \(b_0\) congruent to the chosen sign
modulo \(W\) and to \(-t\bmod r_t\) for each blocker. The forms
\(An+b_0+H_i\) avoid the primes dividing \(A\) and are admissible
at every other prime since it exceeds \(k\). The omitted offsets are
composite for large \(n\). Apply the cited theorem in
\([x-x^\alpha,x]\) with \(x\asymp X/A\). After scaling, the span
used is \(A x^\alpha+O(1)\), with all parameters fixed. By choosing
the right endpoint to fit, each packet occurs in any sufficiently
large interval of length a sufficiently large constant times \(X^\alpha\)
near \(X\). Use three ordered disjoint intervals of this type.

* First choose \(W=M,\ H_i=M(R+4)^i,\ 0\le i<k\). Among any
  \(R+3\) consecutive hits the successive half-gaps increase by a
  factor at least \(R+3\). In fact the next offset is at least
  \(R+4\) times the current one. If positive entries increase by
  a factor at least \(t>1\), their differences increase by a factor
  at least \(t-1\), by comparing both differences to their common
  endpoint. Thus through row \(R\) there are two entries differing
  by a positive integer at most \(C=\max H_i\). The same \(C\)
  works whichever offsets yield the hits.
* Now set \(W=2M\,\mathrm{lcm}(1,\ldots,C)\), and use \(H_i=iW\)
  for the second and third packets with signs \(+1,-1\) respectively.
  For any \(2\le m\le C\) there is a first departure from \(1\bmod
  2m\) after the second packet, by the third. A wholly internal cone
  in the second packet is zero modulo \(m\). The exit half-gap
  preceded by \(d\) internal half-gaps of the run gives a nonzero
  depth-\(d\) apex modulo \(m\), since the extreme passes up to sign.
  This gives two different residues for each \(m\) in the range.

The first packet already handles \(m>C\). All three constructions
use fixed forms. In particular no uniformity of the prime cluster
theorem in a growing product of primes was used. ∎

## Application to the path

Let \(s\) be the last earlier wall 1. The [growing-depth gcd argument,
§4](gilbreath-growing-depth-local-gcd.md) gives the stated lower
bounds on \(s\) and on the first row \(u\) reaching \(J=h+1\), with
the last drop of size 1 at \(s+1\). Positivity forces a drop into row
1. These are three different steps for large \(N\). The
[odd-height obstruction](gilbreath-odd-failure-penultimate-payment.md)
rules out exactly three when \(h\) is odd.

If the only drops are \(a,b,1\), the height \(K\) persists from
row 1 through row \(u-1\). By [divisibility during a constant
height](gilbreath_prime_gcd_fences_and_late_tolls_20261214.md), all
\(u-1\) supporting first differences are multiples of \(K\). Hence
the \(u\) supporting gaps are congruent to \(a\bmod K\), since they
include the first pair \(G,a\) in some order. There is a second
constraint on a much longer interval. In the terminal cone starting
at index \(N-s\) all of row \(u\) is divisible by \(J\). So all
\(s-u+2\) entries of row \(u-1\) in that cone equal \(b\bmod J\),
since one is the skipped sibling of size \(b\). This class can be zero.

Write \(Z\) for the last of the \(u+1\) primes supporting the first
congruence. The fixed-depth lemma at \(R=0\) forces these primes
into a span \(O(Z^\alpha)\). Otherwise the packet contains the whole
interval in the lemma beginning at \(Z-2C_0Z^\alpha\), contradicting
constancy modulo \(K\). The [Brun–Titchmarsh bound at modulus one](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2)
gives \(u\ll Z^\alpha/\log Z\), hence the asserted upper bound by
\(Z\ll N\log N\) and monotonicity for large arguments.

In particular the first prime of the packet exceeds \(u+1\) once
\(u\) is sufficiently large. If an odd prime \(p\mid K\) does not
divide \(a\), the supporting primes advance by the nonzero step
\(2a\bmod p\). For \(p\le u+1\) one of them is a multiple of \(p\)
strictly larger than \(p\), impossible. This also removes the
possibility of the exceptional prime equaling the divisor itself.

There is a second small-prime test independent of divisors of \(K\).
As \(u>2\), the step into row 2 costs zero. The first pair \(G,a\)
therefore extends on one end to an equal pair \(G,G\) or \(a,a\),
by overlap with the omitted first difference. Two identical gaps
away from the prime 3 must be multiples of 3. Otherwise the three
primes cover all residues modulo 3. Thus \(3\mid aG\). This uses the
[height-five wheel argument](gilbreath_height_four_prime_wheel_extinction_20261214.md)
for arbitrary sizes. If \(a=1\), then \(K=G-1\equiv2\bmod3\), proving
the assertion for powers of two.

## Checks and limits

The positive word \((1,1,2,5,2,8,5)\) has wall
\((1,0,1,1,1,0,2)\), path heights \((8,6,3,3,3,2,2)\) and
\(b=J=3\). Its terminal row \(u-1\) is \((3,3,6,3)\) inside the
cone. Thus a proof that expects a nonzero second residue needs
additional arithmetic information. The word is not a prime prefix.

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_three_decreases.py)
tests all 8,099 choices of \(R+3\) out of 13 offsets for \(0\le R\le9\),
and 3,087 bridges between common residue packets for caps 2 through 10.
Among words of lengths 5 through 8 beginning \(1,1,2\) on the alphabet
1 through 8, 296 fail first at the end with three drops. Both
congruences hold throughout. Of these, 93 have \(b>1\) and 20 have
\(J\mid b\).

    python3 -B 04-computation/experiments/gilbreath_three_decreases.py
    python3 -BO 04-computation/experiments/gilbreath_three_decreases.py

The [signed path sieve](gilbreath-signed-path-sieve.md) limits how
often cheap paths occur among all origins. The [spacing criterion](gilbreath-spacing-extension.md)
controls whole blocks of bounded continuations from one verified
edge. The [nested interval count](gilbreath-inside-out-exposure.md)
bounds failures under explicit input laws. None selects or excludes
every exceptional origin for the actual primes. The
[height-six branch](gilbreath_height_six_terminal_three_colour_route_decoder_20261214.md)
\(G=6,\ K=4,\ J=3,\ h=2\) still survives these tests. The progression
test has no odd divisor to use there and a repeated 6 is allowed
modulo 3.
