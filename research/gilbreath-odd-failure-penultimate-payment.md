# A late odd first failure requires four distinct decreases

**PROVED, using the linked prime-sign estimates.** Let \(q_0=3,q_1=5,\ldots\)
be the odd primes. Put \(g_i=(q_{i+1}-q_i)/2\), starting at \(i=0\),
and \(D x_i=|x_i-x_{i+1}|\). A first failure at depth \(N\) means
\((D^N g)_0=h\ge2\) with all earlier left entries at most one.
This is exactly the obstruction to keeping the leading 1 in the
difference triangle starting with 2, since \(1\) is updated to
\(|1-2(D^N g)_0|\).

Follow the strictly larger parents of this bad apex to a top gap \(G\).
Read forward, calling each omitted sibling height a payment. Positive
payments strictly decrease the height, and their sum is \(G-h\).

For every fixed \(0<\epsilon<1\), at a sufficiently late first failure
of **odd** height, the penultimate positive payment enters a row
\[
                              u>N^{1-\epsilon}.
\]
There are **at least four positive payments**, uniformly in \(G\).
In particular this excludes loss at most three even when the source
height varies without a fixed bound. The result has no effective onset.
It strengthens the [fixed-source nested periods argument](ramanujan_gilbreath_odd_first_failure_nested_period_obstruction.md)
and the [three-unit prime-factor screen](gilbreath_odd_three_loss_bertrand_lucas_26_bit_certificate_20261214.md)
in their asymptotic scope. The latter still gives effective all-depth
exclusions in its stated range.

## Two odd readings near the end of every sufficiently long prefix

Write \(b_i=g_i\bmod 2\) and
\[
 A_N(d)=(D^d g)_{N-1-d}\bmod 2,\qquad 0\le d<N.
\]
This edge uses the first **\(N\)** gaps, one fewer than the prospective
failure. We show that for all sufficiently large \(N\) there are at
least two ones at depths \(d>N^{1-\epsilon}\).

Let \(\beta\) be the supremum of the real parts of nontrivial zeros of
\(L(s,\chi_4)\), where \(\chi_4\) is the nonprincipal character mod 4.
If the supremum is attained, use the [separated orders theorem](gilbreath-rule90-separated-orders.md)
with \(m=2\), which even gives linear distances. This covers
\(\beta=1/2\) by the functional equation and existence of zeros.
For the rest it suffices to consider \(\beta>1/2\). In this case the
[local spectral obstruction](gilbreath-rule90-local-spectral-obstruction.md)
excludes every period at most \(T^{1-\delta}\), for any fixed
\(\delta>0\), on the half-gap bits in any fixed relative rank interval
\([aT,bT]\) with \(0<a<b\) and large \(T\).
Indeed a period \(P\) makes the consecutive prime signs
\(2P\)-periodic there, as the product of the \(P\) successive sign
ratios is constant and squares to one. Decrease \(\delta\) slightly
to absorb the factor two. The same exclusion holds on any interval
inside \([0,2T]\) of length at least \(cT\) for fixed \(c>0\), by a
finite grid of smaller relative intervals bounded away from zero.

Suppose there is at most one such reading, at \(s\) if present.
The binary difference is adjacent XOR. Inverting Pascal on the
reversed tape gives
\[
 b_i=\bigoplus_{d\subseteq N-1-i} A_N(d)
     = f(i)\ \oplus\ {\bf1}_{s\subseteq N-1-i}\quad(0\le i<N),
\]
with the last summand absent if needed. Here \(\subseteq\) denotes
binary submask inclusion. The inverse is the same transform because
each strict Boolean interval has even cardinality. The part \(f\)
has period the least power of two **above** \(N^{1-\epsilon}\), since
each of its tests reads only those low bits.

If \(s\) has a set bit of value
\(N^{1-\epsilon/2}\le B\le N/2\), consider \(0\le i<2B\).
On these \(2B\) ranks the bit \(B\) of \(N-1-i\) is zero on a cyclic
interval of length \(B\), hence on an ordinary interval of length at
least \(B/2\). The single extra term vanishes there. The period of
\(f\) is at most \(2N^{1-\epsilon}\le B^{1-\epsilon/4}\) for large
\(N\). This contradicts the local exclusion with \(T=B\).

Otherwise the low bits of the extra test have period at most
\(2N^{1-\epsilon/2}\). There is at most one remaining bit, of value
strictly above \(N/2\). Its test changes at most once on the prefix.
On an interval of length at least \(N/2\) the whole expression
therefore has a dyadic period at most \(2N^{1-\epsilon/2}\).
This contradicts the same exclusion with \(T=N\). The argument also
covers the absence of an extra term. No assumption about the zero
supremum remains. ∎

This is a special case where a single surviving Lucas mask can be
removed by choosing the observation scale **after** finding a set bit.
For several unrelated masks the intervals on which they vanish need
not coincide. The proof does not give arbitrary multiplicity in the
unattained case.

## Why the edge just before failure has only one late reading

Let \(s<N\) be the last earlier wall 1, which exists since \(g_0=1\).
On the whole cone through depth \(N\), row \(s\) is
\[
                       (1,\ldots,1,h+1).
\]
Indeed the first departure from a constant row gives its absolute
difference from that constant at the wall at precisely that offset.
The zeros between \(s\) and \(N\) force constancy up to the final site.
Nonnegativity rules out \(1-h\). The larger-parent path therefore
pays 1 into row \(s+1\), then nothing more. Let \(u\le s\) be the
first row where it reaches \(h+1\).

The terminal row-\(s\) cell has support in row \(u\) entirely divisible
by \(h+1\). To see the [integer divisibility argument](gilbreath_prime_gcd_fences_and_late_tolls_20261214.md),
start with the single height \(h+1\) and expand its interval as the
path grows. With all former sites divisible, a new site passes up to
sign modulo \(h+1\) along the outside edge of the omitted parent's
cone. A zero payment forces that new site divisible as well.

When \(h\) is odd this entire support is even. Its descendants are
even too. At every \(u\le d<s\), the cell ending at top index \(N-1\)
belongs to that subtriangle, since its start \(N-1-d\) is at least
\(N-s\). At row \(s\) the penultimate cell equals 1. At every later
depth the prefix omitting the last site has already become zero.
Consequently
\[
                \{d\ge u:A_N(d)=1\}=\{s\}.
\]
The two-reading theorem implies \(u>N^{1-\epsilon}\). In particular
\(u>0\) and the entry into row \(u\) really is the penultimate
positive payment. If the zero supremum is attained the argument gives
\(u\gg N\).

## Exclude three payments of any sizes

Raw half-gaps are positive, so the first payment enters row 1.
Suppose the only payments occur into \(1,u,s+1\), with \(u>1\).
Then from row 1 to row \(u-1\) the height stays fixed at some
\(K>h+1\). Its \(u-1\) supporting first differences are divisible
by \(K\) by the same argument. This cannot hold on so long an
interval of actual primes.

In detail, take \(\epsilon=1/8\) and let \(Z\) be the last prime in
that support. The \(u\) top gaps span at least \(2u\), with
\(Z=O(N\log N)\) by the prime number theorem. Therefore the packet
contains every prime in an interval \([X,X+X^{2/3}]\) with
\(X=Z-2Z^{2/3}\) for large \(N\). Apply the
[fixed-depth uniform-modulus theorem](hardy_gilbreath_uniform_modulus_fixed_depth_via_bounded_positive_prime_cones_20261214.md)
at depth one, or [the growing-depth version](gilbreath-growing-depth-local-gcd.md).
It gives a first difference not divisible by \(K\), a contradiction.
The uniformity in the modulus is essential here. Fewer payments are
already excluded by \(u>1\).

## Boundary and checks

For even \(h\), divisibility by \(h+1\) need not imply evenness. For
example \(1,2,3,0\) has wall \(1,1,0,2\), \(s=1,\ u=0\), and old
edge bits \(1,1,0\). The [gcd bound](gilbreath-growing-depth-local-gcd.md)
still puts \(u\gg\log\log N\) on the actual primes for either parity.
There is no argument here excluding a later entry for even \(h\) or
four or more payments for odd \(h\). Gilbreath remains **OPEN**.

The [joint checker](../04-computation/experiments/gilbreath_nested_intervals.py)
enumerates all words on \(0,\ldots,6\) through length seven. Of those
starting with 1 and first failing at the last fold, 268 have odd and
803 even final height. All odd cases have the asserted single reading
and inverted Pascal formula. The row-one divisibility passes on all
21 of the odd cases with positive inputs, three payments and \(u>1\).

    python3 04-computation/experiments/gilbreath_nested_intervals.py
    python3 -O 04-computation/experiments/gilbreath_nested_intervals.py

**FINITE-EXACT.** Among the 17,855 prefixes with \(N\ge128\) and
\(q_N\le200000\), every old edge even has two readings at or beyond
\(\lfloor N/4\rfloor\). Packed prefix XOR agrees with direct integer
triangles below 128 and sampled direct submask reads thereafter.
This finite linear threshold is not claimed asymptotically.
