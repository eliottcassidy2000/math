# Eight prime classes force seven independent parity tests in every phase

**PROVED using the linked short-interval estimate.** This excludes two
families of [isolated integer first failures](gilbreath-orientation-hostile.md)
from the actual prime sequence. The second family already defeats the
test for a short period in any fixed power band. It is enough to observe
where row two is odd. No assertion that every first failure belongs to
those families is made.

## The eight views and the Collatz code

Use the three bits of an odd prime \(q>3\)
\[
     z=[q=1\bmod3],\qquad f=((q-1)/2)\bmod2,\qquad
     h=\lfloor(q-1)/4\rfloor\bmod2 .
\]
Together they identify the eight units modulo 24. The first is the
orientation of its \(6k\pm1\) bin and the second reads the half-gap
parities by adjacent XOR. Use \(z+2f+4h\) as a seed modulo eight and
name the class by its first three shortcut Collatz parities. Adding
\(2^j\) to a seed preserves the first \(j\) parities and toggles
the next one since its image after \(j\) steps changes by \(3^b\),
an odd integer, where \(b\) counts odd steps. Thus this naming is bijective, as in the
[two-sided orientation decoder](gilbreath-six-collatz.md).
Here it merely permutes coordinates. The obstruction comes from
seeing all eight classes on the **same** rank progression.

Let \(E_i\) be the unit vector of the named class at rank \(i\), and
\(\Delta=1+S\) for forward shift \(S\) over \(\mathbb F_2\).
Work on any finite consecutive block of primes, using only fully
supported differences. For dyadic \(P\), \(0\le d<P\), and any
rank phase \(r\bmod P\), form
\[
 J_{d,r}=\{r+j\bmod P:j\text{ is a binary submask of }P-1-d\}.
\]
Then the following are equivalent.

1. Every phase modulo \(P\) sees all eight classes.
2. For every such \(d,r\), the vectors \((\Delta^{d+1}E)_i\)
   with \(i\bmod P\in J_{d,r}\) span the full seven-dimensional
   even-weight space.

Indeed the vectors \((\Delta^P E)_i=E_i+E_{i+P}\) in phase \(r\)
are consecutive edges of a walk on its observed classes. For a
nonempty phase their span has dimension exactly the number of
distinct classes minus one, by telescoping from the first vertex.
This proves necessity of full coverage by taking \(d=P-1\).
For sufficiency factor \(\Delta^P=\Delta^{P-1-d}\Delta^{d+1}\).
Every phase-\(r\) edge is a sum of precisely the indicated terms by
Lucas, so the stated span contains every edge. Its vectors have even
weight because \(d+1>0\).

Consequently **every nonconstant Boolean test** of the three input
bits, including each of the 254 nonconstant truth tables after the
Collatz permutation, has an odd \((d+1)\)-st difference in every
specified group of phases. A nonconstant functional on the eight
unit vectors cannot annihilate the even-weight space. For the
observable \(f\) these bits are exactly \(D^d g\bmod 2\), where
\(g_i=(q_{i+1}-q_i)/2\) and \(D\) takes absolute differences.
This includes and extends the [opposite prime-ending test at
\(d=P-1\)](gilbreath_actual_prime_odd_cells_dyadic_phase_erdos_20261214.md)
and the [fixed-depth filter viewpoint](fermat_gilbreath_short_interval_odd_cells_and_filter_rank_20261214.md).

If \(B\) is the set of phases with an odd reading for one such
observable, then \(B\) meets all \(P\) translates \(J_{d,r}\).
Each phase belongs to \(P/2^{\operatorname{popcount}(d)}\) translates,
so
\[
                      |B|\ge 2^{\operatorname{popcount}(d)}.
\]
For the scalar problem with both bit values in every phase this is
sharp. A step \(0^P1^P\) has a single pulse after one difference and
\(2^{\operatorname{popcount}(d)}\) distinct phases after another \(d\).
Likewise the sum of the eight-coordinate ranks taken phase by phase
is at least seven times that bound by the same incidence count.

## Locations, scales and the isolated candidates

For \(7/12<\tau<1\), on every sufficiently late interval
\([X,X+X^\tau]\), condition 1 holds simultaneously for every dyadic
\(P\le c_\tau\log\log X\). Indeed for each unit \(b\bmod24\) use the
[consecutive-prime packet proof](gilbreath-orientation-prime-packets.md#producing-many-packets-at-every-location)
with forms \(24n+24p'_i+b\) in place of slope 30 and residue 7.
Use \(x=\lceil X/24\rceil,\ H=\lfloor X^\tau/120\rfloor\).
The same primes up to \(k\) not dividing 24 can be avoided by setting
\(24n+b=0\) modulo each of them. Divisors of 24 never divide the
forms. The exceptional prime is coprime to 24 for large \(X\).
The distribution estimate is used at modulus \(24q\), with
normalization \(\varphi(24q)/\varphi(24)\) and the same slope and
shift bounds in [Maynard's Theorem 3.1](https://compositio.nl/Content/prize2018_maynard.pdf#page=4).
All eight applications use fixed slopes and constants. Each produces
a run of at least \(P\) consecutive primes of that class, hence
an occurrence in every phase, regardless of the initial rank.

By packing disjoint intervals of this size in \([X,2X]\), each
test holds on \(\gg_\epsilon X^{5/12-\epsilon}\) disjoint blocks,
uniformly for \(P\le c_\epsilon\log\log X\), for any sufficiently
small fixed \(\epsilon>0\). Use \(\tau=7/12+\epsilon\) and space
starts by \(2(2X)^\tau\). A changed input vertex affects only
its own block. The same argument inside the terminal prime interval
at a hypothetical direct first failure \(N\) gives
\(\gg_\epsilon N^{5/12-\epsilon}\) disjoint tests. Indeed
\(s\gg_\delta N^{1-\delta}\) by [the parity timing estimate](gilbreath-orientation-crossing.md),
so the terminal interval ending at \(Y=q_{N+1}\asymp N\log N\)
contains the final numerical span \(N^{1-\delta}\) by minimum spacing.
Take \(\delta=\epsilon/4\), \(\tau=7/12+\epsilon/4\) and absorb
logarithms into the remaining slack.

At \(P=4,\ d=2\) every adjacent pair of phases must meet the odd
support. In both [integer constructions](gilbreath-orientation-hostile.md)
all odd entries of \(D^2g\) occur in a single class modulo 4.
Thus even if we translate their rank alignment or change the sizes
of the pulses while preserving their parities, they fail the
actual-prime test. Matching such a template on the terminal block
would require changing at least \(\gg_\epsilon N^{5/12-\epsilon}\)
vertices. This comparison uses only the prime sign bit \(f\), so
it also rules out matching that bit by a reconstruction on the
fixed bins. More general support patterns remain open.

## Exact checks

    python3 04-computation/experiments/gilbreath_eight_orientation_phases.py
    python3 -O 04-computation/experiments/gilbreath_eight_orientation_phases.py

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_eight_orientation_phases.py)
tests 31 alignments for powers of two through 16 and 127 scalar
sharpness cases through 64. It also takes the first 18 full blocks of
512 consecutive primes starting at 5. Every block passes at
\(P=1,2,4,8\). At \(P=16\) just blocks 0, 10 and 14 pass.
The missing classes in the other 15 give the precise rank deficit
at depth 15. The theorem has no explicit first safe prime cutoff.
