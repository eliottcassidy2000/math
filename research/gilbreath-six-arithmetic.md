# The 6 to 4 branch requires repeated changes of prime-gap level

**PROVED for the arithmetic bounds, FINITE-EXACT for the sharp wheel cutoff.**
In the [three-decrease problem](gilbreath-three-decreases.md), consider the
branch with carried heights \(6,4,3,2\) and positive drops \(2,1,1\).
Let \(u\ge2\) be the depth at which 3 is first reached, so the preceding
height-4 support contains \(u\) consecutive half-gaps \(g_i\). Define
\[
                  a_i=\left\lfloor (g_i-2)/12\right\rfloor .
\]
For this support write \(R\) for its number of maximal constant runs
of \(a_i\), and \(M\) for the number of distinct \(a_i\).
One necessarily has
\[
 u\ll R\,\big(1+M\log u\big)^2,\qquad
 R\gg u^{1/3}(\log u)^{-2/3}.
\]
These restrictions allow arbitrarily large individual gaps. Also,
**every 29 consecutive gaps** in this support include a half-gap at
least 14. This includes the first 29 sites reached by the route itself
when \(u\ge29\). The number 29 is sharp for local prime-wheel constraints,
even with the two later unit drops. These results place conditions on
the remaining branch without excluding it.

## Two possible prime positions at every fixed level

Follow the larger-parent path forward. After the initial pair \(6,2\)
in either order, skipped siblings are zero until the step entering 3.
Thus all first differences on the length-\(u\) support are multiples
of 4 by [the zero-payment divisibility argument](gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md).
In particular each \(g_i=4v_i+2\), \(v_i\ge0\). The block cannot contain
prime 3, since the next gap there is 1. Write \(p_i\) for its consecutive
prime vertices, and put \(z_i={\bf1}_{p_i\equiv1\bmod3}\). Then
\[
 v_i=1+z_{i+1}-z_i+3a_i,\qquad
 p_{i+1}-p_i=12(1+2a_i)+8(z_{i+1}-z_i).
\]
Indeed reducing the second identity modulo 3 gives the first congruence
from \(p_{i+1}-p_i=8v_i+4\), and \(1+z_{i+1}-z_i\in\{0,1,2\}\)
fixes the representative. The nonnegative integer \(a_i\) is exactly
\(\lfloor v_i/3\rfloor\).

On any run of \(m\) gaps at level \(A\), relabel its initial vertex 0.
The vertices have just two possible positions per index,
\[
 p_j=P+12(1+2A)j+8z_j,\qquad P=p_0-8z_0,\quad 0\le j\le m.
\]
For large \(m\) let \(Y=\lfloor\sqrt{m-\lceil\sqrt m\rceil}\rfloor\).
If two distinct primes \(5\le b,c\le Y\) do not divide \(1+2A\), one
may choose \(j\) by CRT to make the position with \(z_j=0\) divisible
by \(b\) and the position with \(z_j=1\) divisible by \(c\).
The interval \(\lceil\sqrt m\rceil\le j\le m\) contains a complete
period modulo \(bc\). Both positions there exceed \(b,c\), so the
prime cannot be either one. Hence all but at most one prime between
5 and \(Y\) divide \(1+2A\). The prime number theorem yields
\(\log(1+2A)\ge(1-o(1))\sqrt m\) as \(m\to\infty\). In particular
\[
                           m\ll \log^2(e+A).                       \tag{1}
\]
The same derivation works using only the omission of an occupied
residue for each wheel prime, with no small-prime exceptions needed
in that model.

## Why an unbounded gap cannot pay for an arbitrary run

In a growing support of length \(t\ge2\), the next endpoint \(x\) added
before entry into 3 must give sibling zero. In that sibling it passes
through \(t-1\) folds \(y\mapsto|y-b|\) with centers from the previous
support. All centers are at most the old maximal gap \(G\).
Back-substitution from zero yields \(x\le(t-1)G\), for either choice
of end.

Track the largest **level** seen so far plus one. Initially it is one.
If that quantity is \(K\), all previous gaps are at most \(12K\), and
after appending \(x\) the new quantity is at most
\(\max(K,1+x/12)\le tK\). Only a strictly new record can increase it,
so the final value is at most \(u^{M-1}\), even if the route turns
at every step. Summing (1) over all \(R\) runs now gives the first
bound. Since \(M\le R\) the second follows. This is where the
fixed initial pair and exact zero siblings strengthen a bare residue
test.

## Reading the low level and the exit

Within a constant level, \(v_i-3A\) takes values 0, 1 and 2, and its
non-1 symbols must alternate between 0 and 2 by the formula for \(z\).
Let \(D\) denote adjacent absolute difference. A 2 in the second
difference would require an adjacent pair of first differences 0 and 2,
forcing the input to contain two adjacent 0s or two adjacent 2s.
Thus \(D^2v\) is binary there. On every internal window of depth
\(j\ge2\),
\[
             (D^j g)_i = 4\big((1+S)^{j+1}z\big)_i ,
\]
where \(S\) is forward shift and the parentheses on the right are
evaluated in \(\mathbb F_2\). This uses parity only after excluding
larger heights. With varying levels the parity of \(D^jg/4\), for
\(j\ge1\), has the extra term \((1+S)^j(a\bmod2)\). Integer heights
then require further information.

At the 4 to 3 transition the new half-gap \(x\) must be odd, since the
sibling has height 1 and all other gaps in it are even. Let \(y=x\pm1\)
be the unique nearest member of \(2+4\mathbb Z\). A sibling of height
1 at \(x\) is equivalent to a sibling of height zero at \(y\).
Indeed adjacent inputs change every fold by exactly one in absolute
magnitude, and at \(y\) this positive-depth sibling is a multiple of
4. The modified gap is a diagnostic value, with no claim that the
modified sequence is prime.

## A sharp threshold at level zero

Call a finite word wheel-admissible when the offsets obtained by
summing twice its entries, including the initial zero, miss a class
modulo every prime. For \(a_i=0\) the half-gap alphabet is
\(\{2,6,10\}\). Starting with the empty word, append each of the three
letters and discard every prefix covering all classes for any prime up
through its number of vertices. Such coverage persists in every
extension, and larger primes cannot be covered. The counts at lengths
27, 28, 29 are 416, 352, 0. On the actual primes the possible exception
of a vertex equal to one of the sieve primes does not arise. For a
29-gap word the largest tested prime is 29, and any actual run starting
at or before 29 would already include the half-gap 1 from 29 to 31.

Among the 352 words of length 28, twenty have a larger-parent path
starting at 6 and staying at 4 from row 1 through row 27.
One example is the interior 28 gaps of
\[
 (3,6,10,2,10,2,6,10,6,6,2,6,6,6,10,2,10,6,6,6,2,6,6,10,6,2,6,6,10,5).
\]
This full word passes every wheel. Its last three rows are
\((1,4,3),(3,1),(2)\), and the larger-parent path makes exactly the
three prescribed drops. Its first entry is 3, so this is expressly a
local example, with no first-failure assertion for the anchored wall.

Run the checker from the repository root.

    python3 04-computation/experiments/gilbreath_six_arithmetic.py
    python3 -O 04-computation/experiments/gilbreath_six_arithmetic.py

The two modes check 16,097 nonempty wheel-admissible words in the
level-zero search, including the mod-3 label read against integer
folds, and 3,402 trials of the unit transition on all oriented eligible
supports through length six over \(\{2,6,10,14,18\}\) with right appends
among odd integers 1 through 41. Among actual primes from 3 through
one million there are 1,580 level-zero subwords of length at least two
with the indicated 6 to 4 path. A longest one starts at 789109 with
half-gaps \(6,6,2,6,10,6\). The actual census is a positive control,
with no claim that the longest observed run is a universal cutoff.
