# Exact doubling and forbidden scales in both 3:5 families

**PROVED with a finite interval certificate.** Let \(\mathcal H\) be both
counts of both prefix families in the
[binary collapse construction](chan-pak-binary-collapse-of-triangle-blocks.md),
with **all unrestricted binary middle words**. Write \(X=135\cdot2^{10+s}\)
for any sufficiently large integer \(s\).

* Some interval in \([X,2X]\) of length \(\gg\sqrt X\) contains no member
  of \(\mathcal H\).
* For every fixed \(0<\delta<\gamma<13/30,\ \gamma>.01\), some interval in the same range
  of length \(\asymp X^{1-\gamma}\) contains \(\gg X^{1-\gamma}/\log X\)
  primes at distance \(>X^\delta\) from every member of \(\mathcal H\).
  Thus even if an ordinary count \(h\in\mathcal H\) matches such a prime
  \(p\) modulo \(M\), the exact quotient has magnitude \(>X^\delta/M\).

The second conclusion uses a cited prime theorem. Neither conclusion
excludes any tournament outside these families. Repeated descent that
requires the outermost pair to come from either prefix rule cannot
reach every prime, regardless of how one constructs its parent.
There is also a positive instance of simultaneous exact doubling and
successor below.

## The two windows on a square-root scale

Use the notation of binary collapse, including \(r\), and put
\(n=|w|\), \(l=|b|\), \(A=2^{10+n}\). For a word \(v\) write
\(\nu(v)\) for its binary integer, and \(\bar v\) for its reverse
complement. The ordinary count \(G(b)\) has
\[
 |G(b)-2^{-l}\nu(b)\nu(\bar b)|\le l+1.
\]
Indeed in the product each ordered one before a zero contributes
its inversion weight before the adjacency bonus. The reversed-order
terms sum to at most \(l\) by geometric summation, and the adjacent
bonuses plus the initial one are at most \(l+1\).

The two readings begin with \(P\,0101\) and \(Q\,1001\), then
have guard bits. Their product divided by \(2^l\) is
\(15A(r+a)(r+b')\). Reading the five digits after the two prefixes,
and bounding the remaining fractions independently, gives

| rule | \(a\) | \(b'\) |
|---|---|---|
| \(P=3r,\ Q=5r,\ r\ge1\) | \([10,12]/96\) | \([18,20]/160\) |
| \(P=3r+2,\ Q=5r+3,\ r\ge0\) | \([74,75]/96\) | \([115,116]/160\) |

For the second row the following bits are respectively zero and one.
Since \(l\le n+16+2r\) and \(|h-9G|\le135r+100\) for either count,
\[
 \left|\frac{h}{135A}-(r+a)(r+b')\right|
 \le \frac{9(n+17+2r)+135r+100}{135\cdot2^{10+n}}
 \le .00184+.00111r .
\]
The bound on length follows from \(5r+3<2^{r+3}\). Squaring the
endpoints below and comparing constant and linear terms at the two
extreme products yields
\[
 \sqrt{h/(135A)}-r
 \in[.106,.128]\quad\text{or}\quad[.742,.758]                 \tag{1}
\]
respectively. The first lower comparison uses \(r\ge1\). Decimal
constants here are rational.

## Uniform avoidance in blocks of six doublings

Enlarge the two windows to \(W=[.105,.129]\cup[.741,.759]\).
In every interval \([z_0,z_0+1/8]\) some closed subinterval of
length \(1/512\) has
\[
    \{2^i z\},\ \{2^i\sqrt2\,z\}\notin W
               \qquad(0\le i<6)
\]
throughout the subinterval. The braces denote fractional parts.
This is a **FINITE-EXACT** covering check with the following complete
universe. Round each of the initial phases \(\{z_0\},\{\sqrt2 z_0\}\)
down separately to a multiple \(p/1024\). For each of the 64 offsets
\(j/512\) bound the entire phase on that child by
\[
 \left[\frac p{1024}+\frac{jL}{512},\
       \frac{p+1}{1024}+\frac{(j+1)U}{512}\right]
\]
with \(L=U=1\) or \(L=1.414,\ U=1.415\). Retain bit \(j\) if all six
dilates of this interval miss every integer translate of \(W\).
For each of the \(1024^2\) pairs of initial cells intersect the two
retention masks. The minimum, maximum and sum of their popcounts are
\(1,20,10725008\). The [checker](../04-computation/experiments/chan_pak_fermat_scales_and_prefix_tests.py)
uses integer endpoints and floor division on each window.

Start at \([9/8,10/8]\). Scale the chosen child by 64 and repeat.
After \(t\) rounds the original interval contains an interval \(Z\)
of length \(1/(8R)\), \(R=64^t\), avoiding \(W\) at
\((\sqrt2)^j z\) modulo one for every \(0\le j<12t\).
The scale for testing \(h=Xz^2\) in (1) is precisely
\((\sqrt2)^{s-n}z\). For \(s-n=-1\) the scale is strictly between
.79 and .89. For \(s-n\le-2\) it is at most .625, below every
allowed actual value in (1). Thus on \(I=XZ^2\) a hit requires
\(s-n\ge12t\). Taking \(t=\lfloor s/12\rfloor+1\) rules out all hits
and gives the square-root gap.

## Counting the surviving small middle widths

More generally for \(1\le R=64^t\le2^{s/2}\),
\[
       |I|\asymp X/R,\qquad \#(\mathcal H\cap I)\ll X/R^2.
\]
Indeed the remaining scales \(q=2^{(s-n)/2}\) satisfy \(q\ge R\).
At each one the interval \(qZ\) leaves only \(O(1+q/R)\) integer
prefix parameters \(r\). Each parameter supplies a bounded number
of choices of guards and readings times \(2^n=2^s/q^2\).
Sum the geometric bounds over all \(q\ge R\) spaced by ratio
\(\sqrt2\).

Fix \(\max(\delta,.01)<\gamma<13/30\) and choose \(R\asymp X^\gamma\).
**CITED.** [Guth and Maynard, Corollary 1.3](https://arxiv.org/pdf/2405.20552#page=2)
gives the prime asymptotic on the middle half of \(I\), since its
length lies between \(x^{17/30+\epsilon}\) and \(x^{.99}\) for its
left endpoint \(x\asymp X\) and some fixed \(\epsilon>0\).
All heights within distance \(X^\delta\) of that half must be in \(I\).
Even counting all integers in the excluded neighborhoods removes
only \(O(X^{1-2\gamma+\delta})=o(X^{1-\gamma}/\log X)\).

## A literal exact doubling family

Use the second matching branch at \(r=0\), read from its opposite end.
Set \(a=11100110011,\ b=100101000110\). For every \(m\ge1\),
the word \(a0^m\bar b\) has the required beginning and end in that
orientation. With \(x=\nu(a)\), the inversion formula gives
\[
 G(a0^m\bar b)=x(\nu(b)+1)2^m+G(a)+G(b)-1-x+(x\bmod2).
\]
The first extra zero supplies the only adjacency bonus at the
new joins. Substitution in \(9G+98\) and \(9G+100\) produces
\[
                39394125\cdot2^m-1,\qquad
                39394125\cdot2^m+1 .
\]
Thus the midpoint really doubles and the two-vertex replacement
really adds two. At \(m=8\) the pair \(10084895999,10084896001\)
consists of primes by trial division. The fixed midpoint multiplier
is a restriction on the attainable scales.

## Fermat-scale hostile controls

**FINITE-EXACT.** Neither reading of either family attains
\(F_i=2^{2^i}+1\) for \(1\le i\le6\) or \(7F_i\) for \(1\le i\le8\).
No primality assumption enters this test. In the unrestricted problem
all those counts exist by the [single reversed edge](../05-knowledge/results/fermat_factor_split_chan_pak_20261208/README.md)
and [sevenfold construction](../05-knowledge/results/session324_busch_inverse_and_gap_structure_20261113/FERMAT_SEVEN_RAIL.md).

For each target \(h\), enumerate \(0\le n\le\operatorname{bitlength}(h)\).
This range is exhaustive by (1), which also determines \(r\) by
integer square root and floor. Check the two exact corrections modulo
nine. If \(t\) further bits on each side of the middle are fixed, let
\(i,j\) be the two resulting leading integers, including the guards.
The product approximation for \(G\) is then in
\([ij,(i+1)(j+1)]2^{n-2t}\). Discard only intervals farther than
\(l+1\) from the required parent. Initially only widths 26 for \(F_6\)
and 32,35 for \(7F_8\) survive. Branch over all four pairs of outside
bits and, if needed, both choices of a final central bit. Test the
integer recurrence at the leaves. The same procedure recovers the
three prime pairs from binary collapse and planted examples in both
branches, including odd and empty middles.

    python3 -B 04-computation/experiments/chan_pak_fermat_scales_and_prefix_tests.py
    python3 -OB 04-computation/experiments/chan_pak_fermat_scales_and_prefix_tests.py
