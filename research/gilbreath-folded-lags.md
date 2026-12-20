# Actual folded rows disagree at lags with bounded odd part

**PROVED using the cited prime-sign results.** Fix
\(0<\alpha<a<b<1\) and positive integers \(K,L\). Write
\(q_0=3,q_1=5,\ldots\) for the odd primes,
\(g_i=(q_{i+1}-q_i)/2\), \(A(t,i)=(D^t g)_i\), where
\(D\) takes adjacent absolute differences. Suppose \(N\) is a
sufficiently late first failure of even height. Put
\(s=\max\{j<N:A(j,0)=1\}\) and \(p=N-s\).

There is a single dyadic \(B\in[N^a,N^b]\) such that for every
\[
 0\le t\le N^\alpha,\qquad 1\le h\le N^\alpha,\qquad
 k=h/2^{v_2(h)}\le L
\]
and either bit \(c\), there are \(K\) starts \(i\) satisfying
\[
  p\le i\le N-t-h,\qquad
  A(t,i)+A(t,i+h)\equiv c\pmod2.                         \tag{1}
\]
Their pairwise distances exceed \(2N^\alpha\) and their residues
modulo \(B\) are distinct. The starts can depend on \(t,h,c\).
For \(c=1\) these are genuine disagreements of **absolute**
integer entries. The \(c=0\) conclusion is only equality of parity.

For \(6\to4\to3\to2\) take \(\alpha>21/40\) and \(t=u-1\)
by the [three-decrease bound](gilbreath-three-decreases.md).
The [strip](gilbreath-six-collatz.md) makes all these entries
1 modulo 3. Each disagreement has magnitude at least three.
A positive rational scale relating entries on every pair cannot
repair this. A reduced numerator and denominator both odd would
preserve parity. If one is even, one entire side of the comparison
must be even. The [spread theorem](gilbreath-terminal-parity-spread.md)
gives arbitrarily many separated odd entries on that side, even
after dropping a length \(h\) end interval. An irrational scale
also fails on each such odd entry. Thus for each positive scale
there are arbitrarily many separated numerical disagreements.

The prior spread argument already handles dyadic lags. Lags such
as \(3\cdot2^j\) and \(5\cdot2^j\) require a new step. They lose
part of the interpolation data at the end of the cut. The missing
interval lies in at most two grid rows, and a polynomial multiplier
turns the observed lag into a vertical difference of stride \(k\).

## The observed word and its missing end

Use the notation and [binary interpolation of the spread theorem](gilbreath-terminal-parity-spread.md#binary-interpolation).
For clarity, \(f_i=(q_i-1)/2\bmod2\), \(S\) is forward shift,
\(\Delta=1+S\). The Newton polynomial for \(f_0,\ldots,f_{N+1}\)
over \(\mathbb F_2\) has degree \(s+1\) in the binomial basis,
since its coefficient of order \(j+1\) is \(A(j,0)\bmod2\).
Continue by this polynomial on all integer ranks. The inherited
[first-failure estimate](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-FIRST-FAILURE.md)
gives \(s=N^{1-o(1)}\).

Set \(l=2^{v_2(h)}\) and
\[
 E=(1+S^h)\Delta^{t+1}f+1+c,\qquad d=s-t-l.
\]
Over the binary field, \(1+S^h\) has a zero of order \(l\)
at 1, since \(h=lk\) with odd \(k\). Thus \(E\) has degree
at most \(d\). Among the \(d+1\) samples \(E(p+j)\) for
\(0\le j\le d\), exactly the first \(d+1-(h-l)\) are observed
as the indicator of (1). We never assume knowledge of the last
\(h-l\).

For any word \(V\) of degree at most \(d\), interpolation gives
\[
 V(p+x)=\sum_{j=0}^d V(p+j)P_j(x)P_{d-j}(d-x),\quad
 P_j(x)=\binom{x}{j}\bmod2 .
\]
We use two consequences proved in the spread theorem. First,
if the nonzero sample indices \(j\) lie in \(H\) quotient blocks
\(\lfloor j/B\rfloor\) and \(J\) residue classes modulo \(B\)
in union, the grid with rows \((V(qB+r))_{0\le r<B}\) has
binary rank at most \(8H+4J\). This includes the translation
by \(p\). Second, if \(x\bmod B\le d\bmod B\), then
\(V(p+x)=1\) requires a nonzero sample at \(j\equiv x\pmod B\).
Both conclusions allow negative \(x\).

## The rightmost real part is attained

Write \(\beta\) for the supremum of the real parts of nontrivial
zeros of \(L(z,\chi_4)\). Suppose it is attained. For \(B>t+1+l\)
the polynomial
\[
 Q(S)=\frac{1+S^{kB}}{(1+S^h)(1+S)^{t+1}}
\]
exists over \(\mathbb F_2\). Indeed \(h\mid kB\), and the
multiplicity at 1 left after dividing by \(1+S^h\) is \(B-l\).
In particular \(Q(1)=0\), so
\[
                   Q(S)E=(1+S^{kB})f .                     \tag{2}
\]
Since \(\deg Q<kB\), each output row is a sum of fixed linear
images of the corresponding input row and at most \(k\) following
rows. Thus the rank of the output grid is at most \(k+1\) times
the input rank. The rows on the right of (2) are XORs of rows
of \(f\) spaced \(k\) apart. Retaining the first \(k\) rows of
\(f\) in a rectangle and using these differences recovers all
later rows. Hence its rank is at most
\[
                     k+(k+1)(8H+4J).                        \tag{3}
\]

Select the observed ones of \(E\) greedily, after each selection
excluding its residue and its quotient block and the adjacent
two blocks. A stop before \(K\) choices would cover all nonzero
samples with \(H\le3(K-1)+2\), \(J\le K-1\), allowing two extra
blocks for the unobserved end. By the
[dyadic prime rank theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-RANK-BANDS.md)
choose \(B\) in the band giving rank larger than (3) with
these bounds and \(k=L\). The theorem supplies a rectangle of
fixed height in the genuine prime prefix. Its adjacent row XOR
rank is already a lower bound for the rank of its rows. This one
choice works for all parameters. The selected distances exceed
\(B>2N^\alpha\) eventually.

## Off the critical line

For \(\beta>1/2\), including an unattained supremum, use the
[short-window mismatch theorem](../05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line).
In fact the proof here allows \(k\le N^\eta\) for some
\(\eta>0\) depending on \(\alpha,a,b\). Choose
\(0<\eta<\min(a-\alpha,b-a)\) and fix a permissible positive
\(\theta\) with \(1+\theta<1/d_*(\beta)\), in the notation of
the cited result.

If a dyadic \(B\) in the band satisfies \(s\bmod B\ge B/2\),
use one such \(B\) and put \(\nu=0\). Otherwise use the largest
dyadic \(B\le N^b\). All bits at \(B'/2\) for dyadics \(B'\)
in the band are zero, so \(s\bmod B<N^a\).
In this second case put \(\nu=0\) if \(t+l>s\bmod B\), and
\(\nu=(d\bmod B)+1\) otherwise. Then
\[
 m=d-\nu,\qquad m\bmod B\ge B/3,\qquad
 k(t+2+l+\nu)\ll B^{1-\delta}
\]
for some fixed \(\delta>0\). Indeed \(\nu\ne0\) is possible only
with \(B\asymp N^b\) and \(\nu\le N^a+1\). The width itself is
independent of all test parameters.

Put \(V=\Delta^\nu E\). Let \(P\) be the smallest dyadic strictly
larger than \(t+1+l+\nu\). As in (2),
\[
              (1+S^{kP})f=
     \frac{1+S^{kP}}{(1+S^h)(1+S)^{t+1+\nu}}\ V .
\]
The polynomial kills the possible constant and has degree below
\(kP\). Thus on any interval of zeros of \(V\), the genuine
prime bits have period \(kP\) wherever the compared ranks are
inside that interval in the prefix.

Among ranks \([B,3B)\) take a run beginning at a rank congruent
to \(p\bmod B\), of length \(\lfloor B/3\rfloor\). Every
subinterval of length \(W=\lceil C B/(\log B)^\theta\rceil\)
contains a one of \(V\) for large fixed \(C\). Otherwise the
above period is at most \(B^{1-\delta/2}\) there, excluded by
the cited theorem at the prime of the middle rank. Indeed this
prime \(X\asymp B\log B\) and all prime ranks with values
\(X\exp(\pm(\log X)^{-\theta})\) as interval bounds fit inside
that subinterval by the same prime-counting estimate as in the
[spread proof](gilbreath-terminal-parity-spread.md#a-common-residue-interval-off-the-critical-line).

Use every other length-\(W\) interval in a disjoint partition
of this run. Transfer each one by interpolation of degree \(m\)
to a nonzero sample \(V(p+j)\) of the same relative residue.
Omit the residue interval corresponding to \(j>m-(h-l)\);
it has length \(h-l=o(W)\) and eliminates at most two chosen
intervals. Each remaining witness uses only observed entries
of \(E\), at least one nonzero between \(j\) and \(j+\nu\).
Their circular residue separation is at least \(W/2\) eventually,
as \(\nu=o(W)\). There are \(\gg(\log N)^\theta\) such starts,
and \(W/2>2N^\alpha\). This proves (1) in the second case.
Together the cases exhaust all possibilities by the functional
equation.

## Several lags and fixed root orders

The same proof works for more than two terms. Fix a positive odd
integer \(J\). Let \(H(S)\) be any binary polynomial with constant
coefficient one, degree \(w\le N^\alpha\), such that every root
in the algebraic closure has order dividing \(J\).
In the initial theorem replace the pair XOR by
\[
                      H(S)A(t,i)\pmod2
\]
and the upper limit on starts by \(N-t-w\). The conclusion holds
simultaneously for all these polynomials, including \(H=1\).

Here are the changes in detail. Take \(l\) to be the multiplicity
of 1 in \(H\), possibly zero. In \(E\) replace \(1+S^h\) by
\(H(S)\). Its degree in the binomial basis is bounded by
\(d=s-t-l\), and the unobserved end has length \(w-l\).
Use \(J\) in place of the stride \(k\), keeping the notation for
the number of covering residues separate. For a dyadic \(B\)
larger than \(t+1+w\),
\[
    \frac{1+S^{JB}}{H(S)(1+S)^{t+1}}
\]
is a polynomial of degree less than \(JB\) killing constants.
Every root of \(1+S^J\) is simple, so each allowed root has
multiplicity \(B\) in its \(B\)-th power. This proves (2) with
stride \(J\) and gives the same rank argument. In the second
spectral case take \(P\) the least dyadic strictly larger than
\(t+1+w+\nu\), replacing \(B\) by \(P\) and \(t\) by
\(t+\nu\) in this quotient. Now the forbidden period is \(JP\),
still a power below \(B\) because \(J\) is fixed. The missing
tail has length at most \(N^\alpha\) throughout.

In particular fix \(r\) and take \(h\) with bounded odd part and
\((r-1)h\le N^\alpha\). Every nonzero binary linear combination
of the entries of
\[
        v_i=(A(t,i+jh)\bmod2)_{0\le j<r}
\]
has arbitrarily many widely separated zeros and ones among starts
with the full vector observed. Indeed, factor off any initial shift
from a polynomial \(P(S^h)\) with \(\deg P<r\). For each nonzero
root \(z\) of the resulting polynomial, \(z^h\) belongs to a
field of \(2^d\) elements with \(1\le d\le r\). Thus the order of \(z\)
divides the odd part of \(h\) times \(2^d-1\). Take a fixed
common odd multiple over these finitely many possibilities.
Compensating for the initial shift and any unused trailing
coordinates drops intervals of length at most \(N^\alpha\)
at the two ends, costing at most two selected starts.

**OPEN.** The lags here are specified inside the whole terminal cut.
This argument does not prescribe both locations, establish
disagreement for every pair of disjoint prime blocks, or force
an actual strip to violate its congruence modulo three.

## Finite controls

**FINITE-EXACT.** Run the
[checker](../04-computation/experiments/gilbreath_folded_lags.py)
from the repository root.

    python3 -B 04-computation/experiments/gilbreath_folded_lags.py

It tests all dyadic widths from 2 through 32 and all
\(1\le h<B,\ 0\le t<B\), giving 1,173 exact divisions and 129
nondivisions, including the boundary where the constant survives.
Every half-gap word of lengths 3 through 9 over \(\{1,2\}\) with
a nonzero parity on its left wall is tested at all eligible
depths and lags through its last odd wall. Direct integer folds
agree with the observed part of the Newton extension in 23,522
tests per baseline. In 4,760 tests the added end is the only
place with a one. A separate test checks 12,960 periodic grid
instances for the rank inequalities in (2) and (3).
A separate 320 tests check the multiplier and vanishing of its
constant response for every binary polynomial of degree at most
three with constant coefficient one, at lags 1, 2, 3, 4, 5, 6,
8 and 10, with \(0\le t\le4\) and common stride 315.
