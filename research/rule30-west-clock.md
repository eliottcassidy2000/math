# A 32-tick western clock through depth 65,821,412

**PROVED with a FINITE-EXACT computation.** Put \(B=65\,821\,412\).
Use Rule 30
\[
 x_{t+1}(i)=x_t(i-1)\oplus(x_t(i)\lor x_t(i+1)).
\]
We allow either of two geometries.

* Start the full line from a singleton at zero. Observe
  \(W_t=(c_t,(1-c_t)x_t(1))\) where \(c_t=x_t(0)\).
* Prescribe any wall \(x_t(0)=c_t\) and update only at \(i<0\).
  Start with a finite nonempty western row whose leftmost one is at
  \(-m\), \(m\ge1\). Observe \(U_t=(c_t,x_t(-1))\).

The first case uses \(m=0\). For either case, throughout \(0\le j\le B\),
the moving columns \(D_j(t)=x_t(-m-t+j)\) are periodic with period
dividing 32 whenever
\[
                      t\ge 2.01j+1320.                         \tag{1}
\]
For the entire prefix through \(B\), time \(131\,967\,410\) suffices.
Depth \(B+1\) genuinely requires period 64 for some finite western
row. The sharp depth concerns **all** finite western rows.

Let \(a<b\) be starts of two equal length-\(n\) words. Take \(r=n\)
for \(W\) or \(r=n+1-m\) for \(U\). Then **for every lag**,
\[
 b\ \ge\ F(r):=r+\max\left(0,\min\left(B-63,
          \left\lceil\frac{100r-145000}{101}\right\rceil\right)\right).
                                                               \tag{2}
\]
In particular the singleton's first \(F(n)\) length-\(n\) factors
of \(W\) are pairwise distinct. For \(n=10^6\), this gives over
1.98 million distinct words. At large \(n\) the additive gain is
65,821,349. Below we also give an unbounded logarithmic gain beyond
that plateau under a much larger size requirement.

**Initially empty west.** If the prescribed wall first turns black
at \(t_0\), the western row at \(t_0+1\) has exactly one black site,
at \(-1\). Thus for starts \(t_0+1\le a<b\) of equal length-\(n\)
words in \(U\), the bound becomes \(b\ge t_0+1+F(n)\). A permanently
white wall and empty west give an identically white trajectory, so
some initial or injected black bit is essential.

This extends the [four western strips through depth 87,866](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261104-9aa447)
using the [front walk](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261126-7b1cac)
and the [staggered location argument](https://www.wolframcloud.com/obj/rule-30-prize/Agents/status/R30-20261215-493797).
We include the arguments so the finite certificate can be checked
independently. The observation keeps a neighbor bit. No center-only
aperiodicity or rank divergence follows.

## The entire recurrent tree

The left edge moves one position west per tick, so \(D_0=1\) and
negative depths are zero. For \(j\ge1\), once the sites in question
are present,
\[
 D_j(t+1)=D_{j-2}(t)\oplus(D_{j-1}(t)\lor D_j(t)).              \tag{3}
\]
In the wall geometry \(t\ge j-1\) suffices, even if the last
input at \(t\) is on the wall.

Suppose columns through \(j-1\) are eventually periodic with
common period \(p\) and label their last two periodic words by
\(a,b\), with early times in the low bits. For \(j=1\) start at
\(p=1,a=0,b=1\). The next periodic word has these possibilities.

* If \(b\ne0\), a tick with \(b_t=1\) forces the next bit,
  independently of the old bit. Hence a unique periodic extension
  exists with period \(p\), and every trajectory enters it.
* If \(b=0\), the XOR of \(a\) over the period tells whether one
  full turn preserves or complements the new bit. Preservation
  gives two complementary extensions of period \(p\). Complementation
  gives a single orbit of period \(2p\), since the two choices differ
  by a shift of \(p\) which preserves the old strip. Choose the
  representative starting with zero and append its complement.
  The old last column \(b\) is zero on both halves.

This inductively lists all eventual strips up to phase. Conversely
each listed strip is realized on its entire finite prefix by taking
a row in the cycle and placing it wholly west of the wall. Equation
(3) then closes on that prefix for all time. In particular the
doubling witness below requires no assumption about extension of
an abstract periodic substrip to an infinite row.

Give the full prefix a common phase \(s\in\{0,\ldots,31\}\),
so the eventual column at age \(t\) takes the representative value
at time \(t+s\). On each branch define \(h_0=31\). If \(b=0\),
put \(h_j=h_{j-1}+1\). Otherwise set
\[
 h_j=1+\min\{u\ge h_{j-1}:b_{u\bmod p}=1\}.
\]
All columns through \(j\) agree with their eventual strip from
\(h_j-s\) onward. Indeed \(h_{j-1}-s\ge j-1\) so (3) is valid.
In the reset case use the displayed tick. In the zero case (3)
is invertible in the new bit from \(h_{j-1}-s\) onward, so agreement
with the eventual word propagates back to that age. Advancing
\(h\) by at least one even here maintains the stagger at the wall.

## Finite certificate

Run the [checker](../04-computation/experiments/eight_rule30_west_clock.py)
from the repository root with Python 3 and a GCC or Clang C++17 compiler.

    python3 04-computation/experiments/eight_rule30_west_clock.py

The tree has 15 binary forks, all at period 16, and 16 leaves at
depth \(B\), all at period 32. The first doubling depths are
\(3,8,29,400\), the first fork is at \(53208\) and the depth of the
doubling to 32 ranges from \(87867\) to \(894235\). The exact maxima are
\[
  \max h_B=131967410,\qquad
  \max_{1\le j\le B}\ (100h_j-201j)=131957
\]
over all branches. This proves (1). Precisely one leaf, numbered
11 in traversal order, has a doubling at the next depth. Its terminal
words are hexadecimal \(a=\mathtt{e65b2021},b=0\) and \(a\) has odd
weight. Thus a uniform period of 32 cannot cover depth \(B+1\).

For reproducibility, the inner loop composes maps
\(z\mapsto u_t\oplus(v_t\land z)\) with \(u=a\oplus b,\ v=\neg b\)
on \(p\) bits. At strides \(d=1,2,4,8,16\) do
\(u\gets u\oplus(v\land(u\ll d))\), then
\(v\gets v\land(v\ll d)\). At each stage this doubles the window of
composed maps ending at each bit. Missing low inputs are zero.
The resulting \(u_t\) is the output through tick \(t\) from starting
bit zero. Shift it left once to get the input word. When \(b\ne0\),
the true starting bit is the last output. If one, toggle the input
word through the first reset inclusive. The corresponding low mask
is \(b\oplus(b-1)\). For \(b=0\) the last output is the doubling
test. No precision above 32 bits is required in the word updates.
All front times and their affine comparisons use signed 64-bit
integers. The checker compares against direct tick iteration on
every pair of words for \(p=1,2,4,8\), deterministic samples through
\(p=32\) including zero and single-reset words, and all terminal pairs.

## Locating a repeated observation

For \(W\) the identity
\(x_t(-1)=c_{t+1}\oplus c_t\oplus (1-c_t)x_t(1)\)
recovers the western neighbor for the first \(n-1\) ticks. For \(U\)
it is already given for \(n\) ticks. Solving the rule westward,
losing one tick per column, proves agreement of the two starting
rows on the physical interval \([-(m+r-1),0]\). The later
left edge is absent in the earlier row, whence \(b\ge r\).

Suppose \(63\le K\le B\) and \(2.01K+1320\le b\). If
\(r>b-K+63\), then at time \(b\) the depths \(K-63,\ldots,K\)
match the corresponding earlier depths shifted by \(-p\), where
\(p=b-a\). Advancing 31 ticks by (3), deleting two low depths
each time, gives equality of the terminal pair \(K-1,K\) with its
translate for 32 ticks. By (1) both pairs already cycle with period
32. Indeed \(b-p\ge 2.01(K-p)+1320\) whenever the earlier terminal
depth is nonnegative, and negative depths are always zero. Thus
the pairs agree forever. Inverting (3) repeatedly forces agreement
of depth zero with depth \(-p\), which is impossible. Therefore
\[
 r\le b-K+63.
\]
Take \(K=\min(B,\lfloor(100b-132000)/201\rfloor)\), with the
inequality automatic if \(K<63\). When \(K<B\) this implies
\(101b\ge201r-144863\). Otherwise \(b\ge r+B-63\). Together with
\(b\ge r\) these imply (2).

## Consequences for periodic drivers and the actual center

If the singleton center has period \(q\) from \(T\), let \(V_i\)
be the vector of east bits on the white phases in the \(i\)-th
\(q\)-block from \(T\). Two equal \(n\)-letter words in \(V\)
give equal \(qn\)-letter words in \(W\) at the aligned starts.
Consequently the first
\[
                 M=\max(0,\lceil(F(qn)-T)/q\rceil)
\]
rows of the block Hankel matrix \((V_{i+j})_{i\ge0,\ 0\le j<n}\)
are distinct. Concatenating the vector entries gives binary rank
at least \(\lceil\log_2 M\rceil\) when \(M>0\). In particular for
an alternating center this is a bound on a single sampled east
phase. The same conclusion holds for the \(q\)-block western
neighbor of an eventually periodic prescribed wall, replacing
\(F(qn)\) by \(F(qn+1-m)\). The logarithmic rank scale by itself
also follows from the basic left-edge inequality \(b\ge r\).
The quantitative gain here is in the number of distinct early rows.
These ranks are ordinary binary Hankel ranks of auxiliary traces.
They do not bound the real effective rank of the center.

## Unbounded surplus after the finite range

Here is a version needing no right-hand marker beyond the wall.
Use the [48-depth separation theorem](rule30-clock-gaps.md) for
successive period losses. Its graph argument only uses periodic
tails satisfying (3) and a complement at the first loss. Thus it
applies unchanged in the prescribed-wall geometry. For \(c\ge5\)
set
\[
 P=2^c,\quad j=B-1+48(c-5),\quad H=(j+1)P,\quad
 S=H+2P^2+j+3 .
\]
For either observation we have
\[
 \begin{array}{ll}
 b-a\ge S &\Longrightarrow b\ge r+j,\\
 r\ge4S   &\Longrightarrow p(n)\ge r+j,
 \end{array}                                                    \tag{4}
\]
where \(p(n)\) counts distinct words of length \(n\) anywhere in
that observation. As \(S=O(4^c)\), this gives unbounded excess
of at least \(24\log_2 n-O_m(1)\) for each fixed western width,
with the explicit starting depth \(B-1\). This also applies to the
head alone for a constant wall.

Indeed all columns through \(j+1\) have eventual period \(P\).
The first loss of period 32, if present, is at depth at least
\(B+1\), and each further loss is at least 48 depths later.
Periodicity through \(j+1\) already holds at \(H\). Starting at
depth zero and advancing one depth at a time costs at most \(P\)
ticks per reset. In the zero case the new bit is invertible, so
it already follows its eventual period when its inputs settle.
Allowing \(P\) ticks per depth ensures all needed sites are present.

If \(b-a\ge S\) and \(r>b-j\), agreement forces depths
\([j,j+2P+2]\) at age \(b\) to vanish, as the matching earlier
depths are negative. A white interval \([u,v]\) in moving
coordinates forces the preceding depths \([u-2,v-2]\) to be
constant by (3), solving from the right. If this constant is zero,
the OR of the two remaining bits at \(v-1,v\) must be zero too.
Hence the preceding white interval extends from \(u-2\) through
\(v\). Within \(\lceil j/2\rceil\) steps this must instead give
a black predecessor, since \(D_0=1\). All updates are available
because \(b-\lceil j/2\rceil\ge H+2P^2>j+2P+2\).
We have found an age \(s\ge H+2P^2\) with the interval
\([j,j+2P]\) black.

Starting with \(D_j,D_{j+1}\) from \(H\), each successive column
through \(j+2P\) acquires period \(P\) at cost at most \(P\) ticks:
the immediately preceding periodic column must reset, since it is
black at \(s\). Thus \(D_{j+2P}(s+P)=1\). Yet the black interval
becomes white on deleting its first two sites and advancing one
tick, then stays white on successive such deletions. This gives
\(D_{j+2P}(s+P)=0\), proving the first assertion of (4).

For the second assertion use the [two-length overlap argument](rule30-clock-gaps.md).
Neither observation can be eventually periodic by \(b\ge r\),
so its complexity increases by at least one per length. Otherwise
each word has a unique successor. If \(p(n)<r+j\), take repeated
words at lengths \(l=n,n-j\) with starts \(a_l<b_l\) satisfying
\[
 r+l-n\le b_l\le r+l-n+j-1
\]
by pigeonholing and the left edge. Both lags are less than \(S\)
by the first assertion. The intervals \([a_l,b_l+l)\) have these
lags as periods and both contain \([r+j,2r-2j)\), since \(n\ge r\).
This overlap is longer than the sum of the periods. The period of
the shorter word's interval extends across the union: translate
any pair separated by that period in the other interval by a
multiple of its own period into the overlap. Pairs crossing the
overlap are covered by one of the two intervals. This yields a
length-\(n\) repeat at \(b_{n-j}<r\), a contradiction.

The SHA-256 of the recorded standard output is
`76b2538bcd3ae4747d0a3fab7819981786983d1b46d3732301038d219f765648`.
