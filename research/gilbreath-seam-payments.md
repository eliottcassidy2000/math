# Positive odd payments immediately left of a terminal three

**PROVED using the linked rank and mismatch inputs.** In a hypothetical
late first failure with distinct winning heights \(6,4,3,2\), at least
**8,190** actual positive even cells in a single column must each pay
an odd amount in their last comparison. At least **4,095** of these
payments can be chosen at pairwise time distances greater than 16,384.
The total paid into this column during the plateau before its last
step is at least **24,572**. These numerical conclusions hold starting
at \(N=268,992,510\). The payments are on the same seam of the
original triangle. They need not lie on one winning path.

Write \(g_i=(q_{i+1}-q_i)/2\) for consecutive odd primes starting
at three, \(A(t,i)=(D^t g)_i\) for adjacent absolute differences,
and \(W_t=A(t,0)\). At a first nonbinary wall time \(N\), let \(s\)
be the last earlier wall one, \(p=N-s\), and \(u\) the first row
of the three on the selected winner. Thus row \(s\) is
\((1^p,3)\). Put
\[
  m_t=A(t,p-1),\qquad d_t=A(t,p),\qquad
  b_t=m_t\bmod2,\qquad e_t=d_t\bmod2.
\]
The [strip identity](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-BINARY-PREFIX.md)
gives \(3\mid d_t,\ 3\nmid m_t\) throughout \(u\le t\le s\).
Indeed the three pays only zeroes through \(s\), forcing its entire
row-\(u\) support to be divisible by three, and
\(m_{t+1}=|m_t-d_t|\) propagates the terminal residue \(m_s=1\)
backwards up to sign. Thus a tie is impossible at every comparison
in this column. We omit the final step where \(d_s=3\) pays one.

## Exact cost and equality for arbitrary heights

**PROVED for integer strips.** Let \(E=\sum_{u\le t<s}e_t\) and
\(H=\sum_{u\le t<s}\min(m_t,d_t)\). These are the number of odd
drivers and the sum of actual payments into the marker column. Then
\[
 \boxed{H=\lceil 3E/2\rceil+
       \frac{m_u-(2-b_u)}2+
         3\sum_{u\le t<s}\lfloor d_t/6\rfloor .}             \tag{1}
\]
Each correction is a nonnegative integer. Indeed twice each payment
is \(m_t+d_t-m_{t+1}\), and \(d_t=3e_t+6\lfloor d_t/6\rfloor\).
Sum and use \(b_u=1\oplus(E\bmod2)\). Equality at the minimum
holds exactly when every driver is zero or three and every marker
one or two. These conditions follow from vanishing of both corrections
by forward propagation from \(m_u\). Then nonzero payments alternate
between one and two, ending at two if there are any.

Exactly \(\lfloor E/2\rfloor\) dates have both parents odd.
Indeed an odd driver changes \(b_t\), an even one leaves it unchanged,
and the final bit is one. These are exactly the dates when the child
is even and pays oddly. Each child is positive by the no-tie property,
hence at least two. Its own larger parent has height at least three.
An odd comparison ending in zero could have spoiled this conclusion
without the modulus-three marker.

For any interval of dates with \(L\) odd drivers the same alternation
gives at least \(\lfloor L/2\rfloor\) such payments. If \(J\)
blocks of consecutive dates in a partition each have an odd driver,
at least \(\lfloor J/2\rfloor\) blocks have such a payment. Pair
consecutive occupied blocks and use the entire interval they span,
whose intervening blocks have no odd drivers. Taking alternate
payment blocks now separates the dates by more than one full block
width in a uniform partition.

## Actual prime inputs

The finite lower bound follows from
[the uniform entrance rank theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-ALL-ENTRANCES.md).
Use its incoming free four from row one through \(u-1\), so \(r=1\).
The odd driver table by quotient and residue of \(t+1\) at width
16,384 has rank at least 16,381. There are at least that many
occupied blocks. Apply the preceding argument and (1).

**CONDITIONAL on attainment of the rightmost real part of a
nontrivial zero for the character modulo four.** For every fixed
\(21/40<a<b<1\) and positive integer \(K\), sufficiently late
failures require \(K\) of these odd payments into positive even
cells with pairwise distances larger than \(N^a\), uniformly over
\(u,p\). Use the [prime rank bands](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-RANK-BANDS.md)
at width \(B\in[N^a,N^b]\), demanding differenced prime-label row
rank larger than \(8K+4\). To see the transfer directly, write
\(f_i=(q_i-1)/2\bmod2\). As in the uniform entrance theorem, the
vanishing wall parities after \(s\) give a Newton expansion valid
at all \(0\le i\le N+1\),
\[
           f_i=\sum_{j=0}^{s+1} c_j\binom{i-p}{j}\pmod2,
 \qquad c_{t+1}=e_t\quad(0\le t\le s).
\]
For \(i=yB+z\) with \(0\le z<B\), writing \(i-p\) in the same
form involves only two possible shifts of \(y\), according to
the borrow. By Lucas factorization, also valid at negative integers
by dyadic periodicity, all terms with fixed \(\lfloor j/B\rfloor\)
give a matrix of rank at most two in \((y,z)\). Differencing rows
cannot increase the rank. The orders through \(u\) use just one
block by [three decreases](gilbreath-three-decreases.md), and the
terminal coefficient costs at most one more block. Hence more than
\(4K\) blocks are occupied on our dates. The conclusion follows.

**Unconditional when \(p\le N^{1-\delta}\)** for any fixed
\(0<\delta<1\). There are arbitrarily many such payments
already before row \(N^{1-\eta}\) for some \(\eta>0\), with pairwise
distances larger than \(N^{1-\delta}\). To verify this, choose
\(\eta>0\) with \(4\eta<\min(\delta,1-21/40)\). Start at
\(A=\lceil N^{1-3\eta}\rceil>\max(u,p)\). An interval
\([A,B)\) without an odd driver implies a period \(P\le2A\)
of the gap bits on \([p,p+B-1]\). Indeed all the order-\(A\)
differences there vanish by triangular inversion down the observed
column, and one raises to the next dyadic order by Rule 90.
Use successive intervals with \(B=\lceil A^{1+\lambda}\rceil\).
For fixed \(\lambda>0\) the
[fixed-ratio mismatch theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-LOG-MISMATCH.md)
for shifts up to a fixed power below one gives a contradiction in
the interior near rank \(A^{1+\lambda/2}\). This gives arbitrarily
many separated payments by choosing \(\lambda\) sufficiently small
for each prescribed count.
Use three successive intervals per payment, applying alternation to
the first two and discarding the third to guarantee separation.

## Controls and scope

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/gilbreath_seam_payments.py`.
The checker takes all lengths zero through seven, initial markers
one through eleven coprime to three, and drivers from zero through
nine divisible by three. Of 174,760 runs, 43,682 end at one and
255 attain the minimum. It checks both alternation phases over all
binary words of lengths one through ten, block widths one through
five and all alignments, giving 61,380 panels.

Drivers \((3,3)\) give equality from marker one and strict excess
from seven. The pair \((3,3)\) used instead as *parents* cancels
to zero when the nonzero marker residue is removed. No estimate
above forces even one driver above three, and many exposed payments
into the marker column can coexist with zero payments by the selected
three. Excluding this on the true prime tape remains **OPEN**.
