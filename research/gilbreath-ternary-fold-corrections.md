# Ternary comparison errors required by the prime strip

**PROVED using the cited prime estimates.** A late failure on the direct branch would give folded rows
independent [modulo two and over the reals](gilbreath-folded-cone-rank.md)
yet agreeing modulo three. Here we test that last agreement using
the actual **directions** of the absolute folds. At depths up to
\(\exp(c(\log X)^{1/4})\) a passing strip forces failures of every
common short odd period for the comparisons. Even the net error left
after all their cancellations must avoid short ternary recurrences.
At arbitrary depths a second test uses the leading ternary digit of
the depth.

## The actual and predicted rows

Fix \(7/12<\tau<1\). Use the consecutive primes in
\([X,X+X^\tau]\), for large \(X\), in increasing order. Write
\[
 p_i=6k_i-1+2z_i,\qquad z_i\in\{0,1\},\qquad
 g_i=(p_{i+1}-p_i)/2,\qquad A_t=D^t g.
\]
Let \(S\) be forward shift, \(\nabla=S-1\) and \(Dx=|\nabla x|\).
All formulas on finite words use only starts with every input
available. Let \(m\) count the primes. The necessary
[height-six strip](gilbreath-six-collatz.md#what-is-forced)
at depth \(2\le u<m\) is \(A_{u-1}\equiv1\pmod3\).

Pick any odd positive integer \(q\). At every date \(1\le j<u\)
prescribe a sign \(\sigma_j(i)=\pm1\) of period \(q\) in
position. The instructions may be different at different dates.
In \(\mathbb F_3\) form
\[
 B_0=g=\nabla z,\qquad B_j=\sigma_j\nabla B_{j-1},\qquad
 E=A_{u-1}-B_{u-1}.
\]
The final word \(E\) measures the net effect of the discrepancies
\(b_j=A_j-\sigma_j\nabla A_{j-1}\) after further signed folds.
The support of \(b_j\) is exactly the set of wrong directions
where the resulting height is nonzero modulo three. In particular
ties need no prescribed direction.

There are constants \(c_0,c_1>0\) depending only on \(\tau\).
For every choice above with
\[
               q(u+1)\le\exp(c_0(\log X)^{1/4}),               \tag{1}
\]
the following hold.

1. If all active comparison directions agree with the instructions,
   the actual folded row \(A_{u-1}\) is **nonconstant modulo three**.
   In particular the strip fails.
2. If the actual row is constant modulo three, then \(E\) is
   nonconstant. More strongly, for any nonzero polynomial
   \(P\in\mathbb F_3[Y]\) of degree \(d\ge1\) with
   \(qd\le c_1\log\log X\), the word
   \[
                             P(S^q)E                           \tag{2}
   \]
   is nonconstant. For \(q=1\) this prohibits all affine linear
   recurrences through the stated degree on the net correction,
   including even periods in that range.

In either assertion the conclusion about nonconstancy applies
unconditionally to the **predicted** word \(B_{u-1}\) or
\(P(S^q)B_{u-1}\), respectively. Constancy of the actual row
then gives the conclusion about the correction. No assumption
about the first wall is needed for this local test.

## Two inputs on the actual signs

Write \(L=\log X\). We have
\[
  m\sim X^\tau/L,\qquad
  \left|\sum_i(2z_i-1)\right|\ll m\exp(-cL^{1/4}).             \tag{3}
\]
Apply the [short-interval estimate, equation (1)](gilbreath-growing-depth-local-gcd.md)
at modulus six, splitting into intervals of length at most
\(\lceil X\rceil^\tau/2\) and allowing endpoint rounding. The
exceptional prime eventually avoids six as explained in the
[prime packet proof](gilbreath-orientation-prime-packets.md).
Absorb the logarithmic factor by decreasing \(c\).
That packet result, with its parameter \(\eta=1/2\), also gives
a run of at least \(c_2\log\log X\) consecutive equal signs.
We can take the run outside the first \(O(\log\log X)\)
positions, since there are \(X^{\tau-o(1)}\) disjoint packets.

A word of these bits cannot have an odd period
\(R\le\exp(cL^{1/4}/2)\). Each complete period has the same
nonzero integer imbalance, so the absolute sum is at least
\(\lfloor m/R\rfloor-R\), contradicting (3).
Discarding \(O(\log\log X)\) initial signs makes no difference.

## Propagating a relation back through the signs

Include \(P=1\) for the degree-zero assertion. If
\(P(S^q)B_{u-1}\) is constant, apply \(S^q-1\). Every polynomial
\(F(S^q)\) commutes with multiplication by each \(\sigma_j\).
Thus \(F(S^q)B_j=0\) implies
\(\nabla F(S^q)B_{j-1}=0\), since the signs are units.
Multiplication by \(1+S+\cdots+S^{q-1}\) replaces
\(\nabla\) by \(S^q-1\). Apply this at the \(u-1\) folds
and once to \(g=\nabla z\) to obtain
\[
                (S^q-1)^{u+1}P(S^q)z=0.                       \tag{4}
\]
This equation holds at all starts of its full support. Its degree
is \(q(u+1+d)\), well below the word length. For \(P=1\),
raise to the next power of three, giving a period
\(q3^{\lceil\log_3(u+1)\rceil}\). This is odd and violates
(3) when \(c_0\) is sufficiently small. This proves part 1
and the nonconstancy of \(E\) in part 2.

### Eliminating the other recurrence factors

For \(d\ge1\), remove any initial power of \(Y\) from \(P\),
discarding the corresponding multiple of \(q\) initial bits.
Factor what remains as \((Y-1)^l T(Y)\), with
\(T(0)T(1)\ne0\) and \(e=\deg T\le d\).
The remaining word extends uniquely to a bi-infinite solution
of (4) with this reduced polynomial, because both extreme
coefficients are nonzero. The extended word is a sum \(v+w\)
of solutions annihilated respectively by
\[
          (S^q-1)^{u+1+l},\qquad T(S^q).
\]
This follows from Bézout's identity since the factors are coprime.
The first solution has odd period
\(R=q3^{\lceil\log_3(u+1+l)\rceil}\), still within the
forbidden range by (1). If \(e=0\) the proof is complete.

For \(e>0\), take the distinct irreducible factors of \(T\)
of degrees \(e_j\). Each divides \(Y^{3^{e_j}-1}-1\) by
the order of the multiplicative group of its field. Thus \(w\)
has period
\[
 W=q3^{\lceil\log_3 e\rceil}\prod_j(3^{e_j}-1).
\]
Indeed the power of three covers all multiplicities.
We have \(g_*:=\gcd(R,W)\le3qe\) and \(W\le 3qe\,3^e\).
The observed word contains a complete common period because
\(RW=X^{o(1)}\). Consequently \(v+w\) is binary everywhere.

In each residue class modulo \(g_*\), **either \(v\) or \(w\)
is constant**. Otherwise the Chinese remainder theorem pairs
every value of one component in that class with every value
of the other. Two subsets of \(\mathbb F_3\) of size at least
two sum to all three values, impossible for a binary word.
On a constant run of \(v+w\), any two positions \(g_*\) apart
therefore have equal \(w\). Taking \(c_1\) small enough,
the run from (3) and the packet theorem has length at least
\(4qd\ge g_*+qe\). Hence \((S^{g_*}-1)w\) has \(qe\)
consecutive zeros. This is the order of its reversible recurrence
\(T(S^q)\), so the difference vanishes everywhere.
Now \(w\) has period \(g_*\mid R\), and \(z=v+w\) has the
forbidden odd period \(R\). This proves part 2.

The monochromatic run is essential to this argument. An alternating
binary word has exact balance on even lengths and is killed by
\(1+S^3=(1+S)^3\) in characteristic three. A nontrivial even
period is not excluded by balance alone.

## How many actual disagreements are necessary?

For a late terminal strip at endpoint prime \(M\) the
[three-decrease bounds](gilbreath-three-decreases.md) give
\(M^{1-o(1)}\) consecutive vertices. Restrict to the suffix
above \(M/2\), still with that many vertices. Its numerical
span is \(M^{1-o(1)}\) by minimum spacing and prime counting.
Pack disjoint intervals \([X,X+X^\tau]\) inside it, using
\(X\asymp M\). There are \(M^{1-\tau-o(1)}\) such intervals.
If the strip passes, each interval contains a nonzero net
correction, and therefore at least one wrong active direction
in its own triangle. In the range (2) each interval also has
a nonzero value after applying the chosen polynomial.
Instructions and polynomial may be selected separately per
interval. Taking \(\tau\) arbitrarily close to \(7/12\)
from above gives at least \(M^{5/12-\epsilon}\) disjoint
witnesses for each fixed \(\epsilon>0\), in the corresponding
range (1), decreasing \(c_0\) for the replacement of \(X\)
by \(M\). These are corrections **required** by the strip,
not failures of the strip itself.

## A test at unbounded depths from the leading ternary digit

This separate argument needs no upper bound (1). Take \(q=1\),
so \(B_{u-1}=\sigma\nabla^u z\) for a global sign \(\sigma\).
Write \(P_0\) for a power of three and suppose
\(P_0\le u<2P_0\). Put \(d_0=3^{v_3(u)}\).
For any binary word on \(m\) vertices, every complete chain
\[
       i,i+d_0,\ldots,i+P_0
\]
of signed row starts contains a reading of \(\nabla^u z\)
different from \(\sigma\) modulo three.

Indeed put \(Y=S^{d_0}\), \(p=P_0/d_0\), \(r=u/d_0-p\).
Then \(\nabla^u=(Y-1)^{p+r}\) in characteristic three. If
the proposed readings on the chain are constant, applying
\((Y-1)^{p-r}\) gives
\[
                 (1+Y^p+Y^{2p})z=0
\]
at the first \(r+1\) chain positions. Three bits summing to
zero modulo three must all be equal. Thus \((Y^p-1)z=0\)
at those positions. Apply \((Y-1)^r\) at the first one,
contradicting the prescribed nonzero reading.

Consequently a true passing strip in this range must have
\[
                  |\operatorname{supp} E|\ge
                 \frac{m-u-P_0}{P_0/d_0+1} .                 \tag{5}
\]
There are \(m-u-P_0\) full chains and each site belongs to at
most \(P_0/d_0+1\) of them. For \(u=P_0\) this gives
asymptotic density at least one half when \(P_0=o(m)\).

At \(u=2P_0\), \(\nabla^u z_i=z_i+z_{i+P_0}+z_{i+2P_0}\).
A reading equal to the prescribed sign means the three bits have
integer sum one for \(\sigma=1\), two for \(\sigma=-1\).
On prime blocks with asymptotically balanced signs and
\(P_0=o(m)\), the mean integer sum is \(3/2+o(1)\).
Each exception can adjust the mean in the required direction
by at most two times its frequency. Hence at least
\((1/4-o(1))m\) net corrections are required. For terminal
suffixes as above balance follows by splitting into the same
short intervals, dropping a remainder of \(O(M^\tau)\) vertices.
The binary bound alone would fail at this depth. A periodic word
of \(P_0\) ones and \(2P_0\) zeros has all the three-term sums
equal to one.

For both tests the exact locations of wrong active directions
matter. At \(q=1\), the error recursion gives
\[
 |\operatorname{supp} E|
 \le\sum_{j=1}^{u-1}
      \left(\prod_a(1+n_{j,a})\right)|\operatorname{supp} b_j|,
 \qquad u-1-j=\sum_a n_{j,a}3^a .
\]
This follows by expanding \((S-1)^{u-1-j}\) as a product
of \((S^{3^a}-1)^{n_{j,a}}\) in characteristic three.
Cancellation is allowed, so the inequality is only in this
direction.

**OPEN.** No periodic instruction for the actual directions is
known to follow from the winning path.
These obstructions to periodic instructions and small net errors
do not prove that the required cancellations are impossible.
The remaining depth range extends to order \(M^{21/40}/\log M\).

## Finite controls

**FINITE-EXACT.** Run the
[checker](../04-computation/experiments/gilbreath_ternary_fold_corrections.py)
from the repository root.

    python3 -B 04-computation/experiments/gilbreath_ternary_fold_corrections.py

* Every binary word of length 2 through 14 and every applicable
  positive depth gives 951,176 chain tests and 526,104 checks of
  (5). The three-term identity is tested separately, with periodic
  controls at \(P_0=1,3,9,27\).
* On length 33, repeat every binary seed of length 1 through 4,
  using every sign mask of period \(q=1,2,3\) independently
  through depths \(u=2,3\). For all polynomials of degree at most
  two with constant term one there are 26,460 tests of (4), with
  12,636 constant antecedents. This propagation step allows even
  \(q\) too.
* For period pairs \((3,2),(3,4),(3,6),(9,2)\), all 199,260
  ternary component pairs include 3,366 binary sums. The checker
  verifies the residue-class alternative and the shift test on
  constant runs. Finally all six-gap words over 1 through 4,
  with every choice of row signs, give 655,360 checks of the
  accumulated error against direct integer folds.
