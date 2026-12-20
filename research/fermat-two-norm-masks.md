# The two Pascal counts as square and triangular lattice chords

**PROVED.** Let \(n\ge3,\ k=2^n,\ M=2^{k/2},\ P=M^2+1=F_n\).
Let \(r=\omega(P)\), and let \(a\) count the distinct primes dividing
\(P\) that are \(1\bmod3\). Each prime divisor is \(1\bmod4k\).
Use the [original counts](fermat-fixed-square-counts.md) of
\(1\le y<P/2\) with \(y^4=sy^2,\ y^2\ne0\bmod P\), denoted \(N_s\).
The two sites \(s=1,27\) have a common geometric model.

For \(D=1,3\) respectively take positive integer solutions
\[
          u(P-u)=Dv^2,\qquad 0<u<P/2,\qquad
          g=(u,P),\quad (g,P/g)=1.                              \tag{1}
\]
We call these chords, since \((P-2u)^2+D(2v)^2=P^2\). The last
condition says that \(g\) is unitary. Give each chord weight
\(Z(g)=\prod_{p^e\parallel g}p^{\lfloor e/2\rfloor}\).
Write \(U_D\) for the number of chords and \(V_j=(3^j-1)/2\).
Then
\[
  \boxed{N_1=\sum_{D=1\ {\rm chords}} Z(g),\quad
         N_{27}=\sum_{D=3\ {\rm chords}} Z(g),\quad
         (U_1,U_3)=(V_r,V_a).}                                 \tag{2}
\]
The first shape uses the Gaussian integers. The second uses a
rectangular sublattice of the triangular lattice. In addition to
the [primitive circle at full norm](../05-knowledge/results/fermat_circle_cap_20261203/README.md),
one needs a whole family of smaller norms, with multiplicities.

## How to send a chord to a fixed-square arrival

Put \(d=P/g\). Now \(g\mid v\) since \(D\) is squarefree.
The two complementary lengths divided by \(g\) are coprime, so
they are \(A^2,DB^2\) in some order, with \(A,B>0\) coprime.
In particular \(d=A^2+DB^2>1\). Conversely any such primitive
representation gives a chord, folding at \(P/2\) and taking
\(v=gAB\). Only at \(D=1\) can the two legs be exchanged.

For \(D=1\), each prime power of \(d\) chooses one of its two
conjugate Gaussian factors in full, by primitivity. For \(D=3\)
use the Euclidean Eisenstein ring
\(\mathbb Z[(1+\sqrt{-3})/2]\). Here a prime \(p\mid d\) must split,
equivalently \(p\equiv1\bmod3\) by the nontrivial cube roots of unity
modulo \(p\). An inert prime in the norm would divide both legs.
For split primes make the same independent choices. Of the six
associates exactly two reduce to 1 in \(\mathbb F_4\) modulo 2,
since the units map onto its three nonzero elements. These are
precisely the associates with integral coefficients in the basis
\(1,\sqrt{-3}\), as the norm is odd. The Euclidean property follows
by moving into a nearest lattice cell of radius less than one.
In either ring conjugation pairs opposite choices, with no
fixed assignment for \(d>1\). Zero legs violate primitivity or
\(3\nmid P\). We obtain \(2^{\omega(d)-1}\) folded chords if
every prime splits, and zero otherwise.

More explicitly \(A/B\bmod d\) is a root of \(-D\). The reduction
sending \(\sqrt{-D}\) to \(-A/B\) kills \(A+B\sqrt{-D}\), so it
records exactly the selected prime ideals. Thus the chord gives one
pair of opposite roots. At \(D=1\) exchanging the legs only changes
the sign. Multiply the roots by \(M\) or \(3M\), respectively,
to obtain roots of \(s\). Fix one sign modulo \(d\) and append any
root of zero modulo \(g\). There are \(Z(g)\) such choices. The
Chinese remainder theorem followed by folding opposite starts
into the half interval gives exactly that many distinct starts.
The nonzero idempotent \(y^2/s\) is 1 on \(d\) and 0 on \(g\).
This construction is reversible given the sign convention. Summing
over all nonempty sets of split coordinates proves (2).

## One congruence on the square chords sees both shapes

Keep the \(D=1\) chords with \(u=3t+1\), counting each **once**.
The condition is invariant under \(u\leftrightarrow P-u\) since
\(P\equiv2\bmod3\). It tests the two lengths before any
halving, with no assumption of a Collatz itinerary. Denote its count
by \(C\). Among the primes \(p\equiv2\bmod3\) dividing \(P\), let
\(h\) count those of odd multiplicity, \(f\) those of even multiplicity.
Here \(h\) is odd and \(r=a+h+f\). We have
\[
 \boxed{4C=3^r+3^{r-h},\qquad 2C-U_1-U_3-1=3^a V_f.}             \tag{3}
\]

Indeed if \(d\equiv2\bmod3\), both squares are 1 modulo 3
and \(g\equiv1\bmod3\). If \(d\equiv1\bmod3\), one square is zero
and the lengths reduce to 0 and 2. Thus one keeps exactly negative
products of the signs \(\sigma_p=p^{e_p}\bmod3\in\{1,-1\}\).
The sum of \(2^{\omega(d)}\) over all unitary \(d\) is \(3^r\).
The signed sum is \(\prod_p(1+2\sigma_p)=-3^{r-h}\).
Taking the difference, dividing by two to select the sign and
by two for conjugation proves (3).

There are two different consequences.

* **One ternary Pascal coefficient.** For Fermat numbers in this
  range,
  \[
       \binom{C+7}8\equiv 1\bmod3
       \quad\Longleftrightarrow\quad C\equiv1\bmod9
       \quad\Longleftrightarrow\quad P\text{ prime}.
  \]
  The first equivalence uses the base-three digits \(22\) of 8.
  At \(r=1\) one has \(C=1\). When \(r>h\), \(3\mid C\), and
  when \(r=h>1\) we have \(h\ge3,\ C\equiv7\bmod9\).
  This uses [absence of proper powers](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle).
  To implement the count modulo 9 without a unitary filter, give
  each square chord with \(u=3t+1\) an ordered triple of residues
  \(z_i\bmod P\) satisfying \(u^2z_i=u\) for each \(i\).
  The linear congruence is soluble exactly when \((g,d)=1\)
  (divide by \(g\) and reduce modulo \(d\)). Then each \(z_i\)
  has \(g\) choices. Their triple weighs \(g^3\equiv1\bmod9\).
* **An extra reading of repeated factors.** For \(n\ge33\) take
  \(B\) from the [one-mask bound](fermat-mask-at-one.md).
  The two original counts modulo \(2^B\) give \(r,a<2^{B-1}\).
  With just \(C\bmod2^{B-1}\), the residue
  \(4C-3^r\bmod2^{B+1}\) now distinguishes every possible
  \(r-h\), since 3 has order \(2^{B-1}\) there. This recovers
  \(f\) as well. At \(n=33\) the precisions are 28, 28 and 27.
  A signed prime power and its underlying prime need not have
  the same sign.

## What breaks without the unitary filter

If \(g\) can be any divisor let the resulting counts be \(A_D,C_*\).
The argument for the norm still applies, now summing independently
over exponents from zero to \(e_p\). This gives
\[
 2A_D+1=\prod_{p\ {\rm split}}(2e_p+1),\qquad
 2C_*=A_1+A_3+1 .
\]
Indeed the signed factor at \(p\equiv2\bmod3\) is
\(1+2\sum_{j=1}^{e_p}(-1)^j=(-1)^{e_p}\). The correction for
even multiplicities disappears, but the test modulo nine fails.
At the auxiliary modulus \(5^3\,13^2=21125\), \(C=3\) while
\(C_*=10\). This is a counterexample for odd products of Gaussian
split primes congruent in product to 2 modulo 3. It makes no claim
of such a multiplicity pattern among Fermat numbers.

**OPEN.** A single chord at \(u=1\) satisfies the sign requirement.
Nothing above forces another. The [adjacent pair test](fermat-adjacent-marks.md)
works directly in the original binary word and does not need the extra count.

## FINITE-EXACT controls

Run `python3 -B 04-computation/experiments/fermat_two_norm_masks.py`.
The checker scans every \(P\le100000,\ P\equiv2\bmod3\) on the
six primes \(5,13,17,29,37,41\) with exponents 0 through 4
(75 products), plus \(F_3,F_4\). It compares both weighted counts
with raw quartic starts and the three unweighted counts with the
formulas. It also checks all 23,408 admissible population triples
with \(1\le r\le64\), including recovery at the smallest permitted
binary precision.

SHA-256 of checker and standard output, respectively

    bc6df69ec50c251a4430bf191d2a72d365b21de5f5b3b87810ed8f2174139ec0
    d36b1e89bbf87d7c757b188f0f516cd9026f975235c61364b062edd08ce7706b
