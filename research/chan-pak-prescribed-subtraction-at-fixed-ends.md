# Realizing the Pollock subtraction while keeping both tournament ends

**PROVED.** Fix any two nonempty binary words starting in one, of
integer values \(A,B\), and any even integer \(E\). For arbitrarily
large common orders there are two strong one-apex tournaments, both
with words of the form \(A\,w\,\overline B\), whose ordinary
Hamiltonian path counts differ by exactly \(E\). Only a central
block changes. Its length depends on the ends alone.

For the [Pollock ladder](chan-pak-pollock-and-the-ternary-ladder.md),
\[
 a_0=3,\quad a_{k+1}=3a_k+1,\quad
 A=192a+74,\quad B=320a+115,\quad F(a)=45a(3a+1)/2-1,
\]
take \(E=F(a)\). At **every** rung the two ordinary counts \(G\)
and \(K=G-F(a)\) can be realized within this same offset family
on \(O(\log(a+2))\) vertices. At most **eight** apex arcs change.
The patterns below use at most eight nonzero digits in their two
short ends. The padding in between is identical. Thus for
\(a'=3a+1,\ c=270a+98\), the
[common-parent replacements](chan-pak-binary-collapse-of-triangle-blocks.md)
produce actual pairs
\[
 (9G+c,9G+c+2),\qquad (9K+c,9K+c+2).
\]
The corrected lower value \(9G+c-F(a')=9K\) is also an actual count
by taking the ordinal sum with two directed triangles. The corresponding
upper value is \(9K+2\). Another realization is required there.

This is an existence theorem at each rung. It does **not** start
from every prescribed parent or identify either output with the
required parent at the next rung. Those are separate constraints.

## Converting a subtraction to an address equation

Use the [binary recurrence](chan-pak-two-recursions-and-exact-counts.md).
The ordinary vertices form a transitive chain, and the apex beats the
one sites. Write \(G\) also for its count function, \(\nu\) for binary
value, a bar for reverse complement and \(R\) for plain reversal,
retaining all places. For even positive integers \(U,V\) read as
binary words and any word \(W\) of length \(d>0\),
\[
 G(UW\overline V)=G(U)+G(V)+G(W)-2+
        2^dUV+U\nu(\overline W)+V\nu(W).                 \tag{1}
\]
Each inversion from a one to a later zero at distance \(j\)
has weight \(2^{j-1}+[j=1]\). Multiplying across cuts gives (1).
The adjacent bonuses at the two cuts vanish by evenness, and reversing
all arcs preserves the count. Every board is strong since the apex
and the entire chain form a directed cycle.

For two central words \(W,Z\) of equal length define
\[
 v=\nu(W)-\nu(Z),\qquad u=\nu(RW)-\nu(RZ).
\]
Their count difference is exactly
\[
           G(W)-G(Z)+vV-uU.                               \tag{2}
\]
Suppose \(u,v\) are coprime positive integers. Since both central
counts are odd, solve
\[
 vV_0-uU_0=E-G(W)+G(Z)
\]
in even integers by dividing by two, using Bézout, and doubling.
A common translation gives nonnegative solutions. Now set
\[
                U=U_0+vt,\qquad V=V_0+ut                 \tag{3}
\]
for even \(t\). To prescribe the outside words, choose positive
integers \(A_*,B_*\) whose binary strings extend \(A,B\).
The needed strict overlap is
\[
        B_*v<(A_*+1)u,\qquad A_*u<(B_*+1)v.              \tag{4}
\]
Indeed impose \(U/2^m\in[A_*,A_*+1)\) and similarly for \(V,B_*\).
The two intervals for \(t\), divided by \(2^m\), tend to intervals
with endpoints \(A_*/v,(A_*+1)/v\) and \(B_*/u,(B_*+1)/u\).
They overlap in positive length by (4). Consequently there are
\(\gg 2^m\) even choices for every sufficiently large \(m\) with
the other parameters fixed. One can even require an arbitrary
fixed string of low bits of \(t\) ending in zero. Changing a single
limb by two instead changes (2) by \(2v\) or \(-2u\).

## A general coprime construction

This version handles arbitrary ends. The shorter ladder construction
below is independent. Append zeros to one of the ends to scale
\(B/A\) by a power of two into \([1,2)\). Choose a nearby
\(\rho\in(1,2)\) strictly satisfying (4) in place of \(u/v\).

Choose \(y\in(1/2,3/4)\) with \(x=y/\rho\in(1/4,1/2)\).
Take \(v=5^n\) of length \(d-1\), with \(v/2^d\) close
to \(x\) and \(u/2^d\) close to \(y\), as follows. Prescribe a long
initial binary fraction approximating \(y\) and beginning in 10.
Reverse these digits for the low bits of \(v\), prescribing two
additional bits 01 immediately **above** them. This residue modulo
\(2^b\) is one modulo four. The powers of five run through all these
residues. In fact \(5^{2^i}-1\) has exact two-adic valuation \(i+2\)
by repeated squaring, so the order is \(2^{b-2}\).

Even along the resulting progression of exponents \(n\), the
fractional parts of \(n\log_2 5\) are dense by irrational rotation.
Indeed pigeonholing the first \(N+1\) multiples of the irrational
step gives a positive multiple within \(1/N\) of an integer.
Repeating that nonzero signed fractional step up to one full turn
gives a \(1/N\)-net from any starting point. Thus we can approximate
\(x\) arbitrarily closely with \(d\) arbitrarily large.

Read \(v\) in \(d\) places, so its first two bits are 01. Rewrite
this pair as the signed digits \(+1,-1\), preserving its value.
Leave the other bits alone except possibly the extra 01 above the
prescribed low bits. Either keep that pair or make the same rewrite.
Let \(W,Z\) mark the positive and negative digits separately.
Reversal gives an odd \(u\) with the prescribed leading bits up to
an arbitrarily small normalized error. The remaining signed tail is
bounded by one unit in the last prescribed place. The two choices
change \(u\) by three times a power of two in absolute value. At
least one avoids divisibility by five, hence is coprime to \(v\).
By strictness, sufficiently accurate approximations give (4).
Here \(u\) has \(d\) bits and \(v\) has \(d-1\), both odd.

## Three short patterns specific to the offset ladder

Here \(5A-3B=25\). Set \(A_*=A,B_*=B\), \(D=5v-3u\).
For positive \(D\), (4) becomes
\[
                   22v/D < A < 30v/D-1.                   \tag{5}
\]
For \(X=2^j\), form a signed word with first part \(L\), then
\(j-q-|R_0|\) zeros, then the **reversal** of \(R_0\).
Write \(+\) for 1 and \(-\) for negative one. As before take
the positive and negative supports for \(W,Z\).

| \(h\) | \(q\) | \(L\) | \(R_0\) | \(v\) | \(u\) | \(D\) |
|---:|---:|---|---|---|---|---:|
|13|2| \(\texttt{+-0+-++}\) | \(\texttt{+00000+}\) | \(39X/4+65\) | \(65X/4+87\) |64|
|1|0| \(\texttt{+-+}\) | \(\texttt{+0+}\) | \(3X+5\) | \(5X+3\) |16|
|5|1| \(\texttt{+0-++}\) | \(\texttt{++00+}\) | \(15X/2+19\) | \(25X/2+21\) |32|

The leading signed values are \(3h,5h\). Each pair is odd and any
common divisor divides \(D\), a power of two. As above \(u\) has
\(d\) bits and \(v\) has \(d-1\). For \(X\ge512\) the open
intervals (5) overlap successively down the table, including the last
with the first at \(2X\). Indeed for successive values \(s,s'\)
of \(v/D\) check \(s'>s\) and \(30s-1>22s'\). All the differences
are affine increasing in \(X\) and positive at 512. The first
lower endpoint is below \(A(10)=1994\). At \(a=3\) take the
second row with \(X=128\), giving \(v=389,u=643\).
This covers the entire requested ladder.

The chosen \(X,u,v\) are \(O(a+1)\), and all word lengths used so
far are \(O(\log(a+2))\). The unshifted overlap of (4) in the
coordinate \(t/2^m\) of (3) has length at least \(1/(uv)\) by
integrality. Choose \(0\le U_0<2v\) first and solve for \(V_0\),
then translate to make both nonnegative. For \(E=F(a)\) this
costs polynomial size since \(G(W),G(Z)=O(d2^d)\). Hence
\(m=O(\log(a+2))\) suffices. Finally \(a\bmod4\) alternates
between 3 and 2, so \(a(3a+1)\equiv2\bmod4\) and \(F(a)\) is even.

## Reproduction and scope

**FINITE-EXACT.** At \(a=3\), \(U=666146,V=1101112\), with
\(W=\texttt{1010000101}, Z=\texttt{0100000000}\), give respectively
\(751106350343137\) and \(751106350342463\). The
[checker](../04-computation/experiments/chan_pak_prescribed_subtraction_at_fixed_ends.py)
tests 120 rungs, the overlap inequalities, positive and negative even
shifts, odd-shift rejection and a perturbed address. It compares the
recurrence with direct path splitting on every word through length seven
and with weighted pairs on the first six rungs.

    python3 -B 04-computation/experiments/chan_pak_prescribed_subtraction_at_fixed_ends.py

**OPEN.** A target fixes the absolute height as well as the
difference (2). Losing that height is exactly why the argument
does not give all odd path counts above 21.
