# Primitive clock birth, strong-component birth, and the first-25 square wedge

This extends the [tournament matrix count-cycles](../tournament_matrix_count_necklaces_20261208/README.md),
the [first-25 prime atlas](../first25_prime_pi_840_clock_20261204/README.md),
and the [signed odd-table wedge](../micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md).
There are two genuinely different notions of a new prime, and a third
notion of which factors must travel together.

## 1. Strong components carry prime packets

Write \(M_n=2^n-1\). A prime \(p\mid M_n\) is primitive precisely when
\(\operatorname{ord}_p(2)=n\).
[Bang–Zsigmondy](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BB7919C8E1AE66878AE8D7BC7F0EBFA3/S0008414X0003385Xa.pdf/finding_and_excluding_bary_machintype_individual_digit_formulae.pdf)
supplies such a prime at every \(n\ge2\) except 6.
For the tournament comparison, an ordered join of components concatenates
Hamiltonian words, so its necklace length is the product of component
lengths. If a primitive \(p\) divides \(M_n\), some strong component of
**every** witness of that count has length divisible by \(p\). Its count
cannot even divide a single earlier \(M_j\), much less be the count of
a component taken from a witness for such a rung. This is a necessary
component birth, not an existence proof deduced from Zsigmondy.

The tournament sequence \(M_n\) does have explicit witnesses at all
indices except 3: \(M_1=1,\ M_2=3\); \(M_3=7\) is forbidden;
and for \(n\ge4\) use the [centered-spoke construction](../cullen_woodall_carmichael_spokes_20261208/README.md)
on a transitive spine \(0,\ldots,n\). Its added apex beats
\(0,j,n+1-j\) with \(j=\lfloor n/2\rfloor\). Those sites include the
first but not the last of the spine, so the witness is strong.
The matching plus-count witness \(2^n+1\) uses just site 0 as the
apex's out-neighbor. Both formulas are replayed at short lengths.

The exceptional case **6** is particularly instructive. No new
prime appears at \(M_6=63=3^2\cdot7\): 3 has order 2 and 7 order 3.
Yet **every witness at 63 must have its entire nontrivial part in one
strong component**: the component carrying 7 could have count only
7,21 or 63, and the first two are forbidden. Thus 63 is an
indecomposable tournament count even though it is a composite integer
with old prime factors. At \(M_9=511=7\cdot73\), the same packet rule
forces one nontrivial strong component, now *with* a primitive prime.
At \(M_{11}=2047=23\cdot89\) the two primes are both primitive, but
both individual counts have witnesses, so here the two packets may
separate. An ordered \(H=23\) join \(H=89\) has the same count-cycle
length as the strongly connected centered-spoke witness, not the
same strong component structure.

There is a useful infinite **jointly physical and arithmetic** chain.
For a realized \(M_n\), append one strong block with count \(2^n+1\)
to obtain \(M_{2n}\). This retains the old witness as an induced
tournament. For every prime \(p\mid2^n+1\),
\[
v_2(\operatorname{ord}_p2)=v_2(n)+1
\]
because the order divides \(2n\) but not \(n\). Thus the new layer
constitutes a genuinely separate 2-adic order packet from every
earlier layer in the doubling chain, even when it is internally
composite. In particular **63→4095→16777215→…**, corresponding to
\(n=6,12,24,\ldots\), can keep the marked strong component carrying 7
unchanged forever. The expansion cannot start at \(M_3=7\) by this
append rule. The first rung must create that component differently.

## 2. Two finite exact boundaries from the first 25 primes

By the primitive divisor theorem, the only candidates for bank-smooth
\(M_n\), except \(n=1,6\), are \(n=\mathrm{ord}_p(2)\) for a bank
prime p. For the plus number \(2^n+1\), apply the theorem at \(2n\):
a primitive prime at exponent \(2n\) lies in the plus factor, so
candidate indices are half the even orders, plus exceptional n=3.
Stripping the small primes on these finite candidate lists gives
the following **all-index** answers:

| Bank | \(2^n-1\) supported entirely in the bank | \(2^n+1\) supported entirely in the bank |
|---|---|---|
| First 9 (through 23) | 1,2,3,4,6,8,12 | 1,2,3,4,5,6,9 |
| First 25 (through 97) | 1,2,3,4,5,6,8,9,10,11,12,18,20 | 1,2,3,4,5,6,7,9,10 |

In particular at **every n≥21**, some strong component of an actual
\(M_n\) witness has a prime factor >97. This bound is about the
whole prime support, not a statement that the *primitive* factor
must exceed 97 at every one of those indices.

A separate finite test asks for each bank prime p the **minimum number
of vertices needed for p to divide a Hamiltonian-path count**. It is
also the minimum strong order: if a smaller witness of divisibility
had multiple components, one of those is already a smaller witness.
Complete fixed-Hamilton-frame enumeration yields:

| Minimum order | Odd primes first dividing a count |
|---:|---|
| 3 | 3 |
| 4 | 5 |
| 5 | 11,13 |
| 6 | 17,19,23,29,31,37,41,43 |
| 7 | 7,47,53,59,61,67,71,73,79,83,89,97 |

For every p in this bank except 7, the same search supplies the
exact prime count p at its first divisibility order. **7 is the
exception: its clock is born at exponent 3, but it cannot appear
even as a divisor of a path count before order 7.** At order seven
\(H=35\) is possible (outgoing row masks
\(18,116,121,115,96,65,1\)), so 5 can carry 7 in one strong
packet whereas 3 cannot. This is a precise separation between a
clock date, an exact count, and a factor date.

## 3. The square-sum graph maps into the two signed Collatz rails

For an odd prime \(p\), set
\[
\varepsilon_p=(-1/p),\qquad n_p=(p-\varepsilon_p)/4,\qquad
x_p=3n_p+\varepsilon_p .
\]
These are the two complementary central entries of the inherited
eighth-wedge table for \(p=4n_p+\varepsilon_p\), ordered as the
source and upper entry; the sign is retained. If two odd primes
are joined by the square-sum edge \(p+q=(2s)^2\), then
\[
\varepsilon_p=-\varepsilon_q,\qquad
n_p+n_q=s^2,\qquad x_p+x_q=3s^2,\qquad
(n_p\bmod2)\oplus(n_q\bmod2)=s\bmod2.
\]
Proof: their even square sum is divisible by four, so the signs
are opposite; the two sum identities follow by cancellation.
Reducing \(n_p+n_q=s^2\) modulo two gives the last formula.
Thus the square-sum edge between primes becomes a square-sum
edge between **signed source addresses**, and a triple-square-sum
edge on the upper entries. Conversely a square-sum edge on such
prime-derived sources with opposite signs lifts by \(p=4n_p+\varepsilon_p\).
The sign is needed for the inverse, just as it is needed for the
individual Collatz step. This is not an assertion that an unmarked
Collatz iteration preserves square-sum adjacency.

For the actual two shortcut steps, when both sources are even
their new sum is \(s^2/2\); when both are odd it is \(3s^2/2\).
Here s is even, so these are respectively twice and six times a
square. A mixed edge has a different read: the doubled successor
sum is \(s^2+2n_{\rm odd}+\varepsilon_{\rm odd}\).
In the first-25 graph this gives 4 even/even edges, 6 odd/odd edges,
10 mixed edges, and the 4 edges incident with 2 (outside the
odd-table convention). This reproduces the overall 24-edge count
of the [earlier square-sum atlas](../gamma99_first25_prime_detours_20261201/README.md)
and marks which pairs can use the same shortcut rule.

Two examples show why none of these marks should be collapsed:
* The only odd-prime neighbor of 7 in the first-25 square-sum bank
  is 29: \(7+29=36\). Their signed wedge sources are 2 and 7,
  of opposite parities, and their doubling orders are 3 and 28.
  The edge relates those two different clocks; it does not identify
  them.
* The same-order pair 23,89 (both primitive at exponent 11)
  is **not** a square-sum edge. Their signed sources are 6 on
  the minus rail and 22 on the plus rail, both even. The 11-clock
  alone cannot recover the sign or the square contacts.

Replay: node replay.cjs. It checks the finite bank and minimum-order
lists, witnesses for all prime counts in the bank except 7,
the two signed wedge identities on every listed edge, and the
small explicit Mersenne constructions. No universal prime or
sevenfold selector follows from these restricted families.
