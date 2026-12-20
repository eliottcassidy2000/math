# A clean wall with full rank before ternary cancellation

**PROVED for synthetic positive half-gaps.** There are arbitrarily long
first failures of type \(6\to4\to3\to2\) at entrance date \(u=2\)
with all the following properties simultaneously.

* Every earlier left entry is binary. The last three rows are
  \((1,1,3),(0,2),(2)\). The last earlier wall one is at \(s=N-2\).
* All increasing odd labels avoid the primes through seven. The
  terminal strip condition alone has a **unique** orientation
  reconstruction on its ordered \(6k\pm1\) bins.
* On many disjoint cones, the actual absolute rows have the
  [independence property](gilbreath-folded-cone-rank.md) over the
  reals and modulo two, simultaneously at every date in a growing
  range. The signed predictions and their net errors have full
  rank modulo three even when the comparison instructions have
  a common bounded spatial period. The actual folded words on
  these cones are nevertheless all constant modulo three after
  the first step.

The examples are **not prime blocks**. The explicit labels begin
\(17,19,23,31\), skipping 29. They also do not have a growing
entrance date. A finite-state variant below avoids eleven as well.
This combines the free routes of the
[interior example](gilbreath-terminal-parity-spread.md#one-reconstruction-with-arbitrarily-many-free-threes)
with a clean wall. The [long-plateau construction](gilbreath-six-pascal-entrance.md)
instead lets \(u\) grow but uses a strip with just one exceptional
four.

## The wall leaves exactly two columns to work with

Write \(A_t=D^t g\) for adjacent absolute differences of the
positive half-gaps, \(W_t=A_t(0)\). Suppose \(W_N=2\) is the
first nonbinary wall entry, with last earlier one at \(s\) and
\(p=N-s\). If the strip at entrance \(u\) holds, then on every
row from \(u\) through \(s\) all sites from column \(p\)
onward are multiples of three.

Consequently no \(p\) consecutive zeros of the wall occur in
\([u,s]\). Otherwise the first \(p\) entries of the starting
row of those zeros are themselves zero, by the triangular
recursion. With a zero prefix, the next extreme passes through
the folds unchanged. The entire row would be divisible by three,
contrary to \(W_s=1\). In particular if \(p=1\), all wall
entries from \(u\) through \(s\) are one. The neighbor of each
of these ones before \(s\) is zero, since a positive multiple
of three makes the next wall entry at least two. Thus on row
\(u\) columns \(1,\ldots,s-u\) vanish, forcing columns
\(1,\ldots,s-u+1\) of row \(u-1\) to be constant. Only the
last strip entry can differ. This obstructs the rank construction
at \(p=1\).

At \(p=2\), let \(C_t=A_t(1)\). The choice \(C_t\in\{1,2\}\)
survives against inputs 0 and 3. It switches precisely at a 3.
Two equal successive values of \(C_t\) take a wall one back
to a wall one without ever leaving \(\{0,1\}\). This gives room
for many independent changes.

## A pair of loops

Use the following lists of half-gaps, with indices starting at zero.
The first list ends at index 14.

~~~text
prefix  1 2 4 5 6 7 8 9 10 11 10 9 8 7 6

marked  2 6 7 8 7 8 9 10 11 10 11 10 11 12 13 14
       13 12 11 12 13 12 11 10 11 10 11 10 9 8 7 6

plain   5 4 3 2 1 2 3 4 5 6 7 8 7 6 5 4
        5 6 7 8 9 10 11 10 11 10 11 10 9 8 7 6

end     2 3
~~~

Choose a power of two \(M\). Append \(M\) loops of length
\(C=32\), the first marked, all others arbitrary, then the end.
Write \(a_i\) for the marker bits of these loops,
\(0\le i<M\), and set \(a_M=1\) for the end.
There are \(N+1\) gaps with \(N=CM+16\).

Starting at label 17 and adding twice each gap, all labels are
coprime to 210. To check, divide the labels by two modulo 105.
The prefix starts at residue 61 and ends at 59. The two loop sums
are 315 and 210. Starting each loop and the end at 59, every
partial sum is a unit modulo 105, by the displayed lists.
Both loops end in 6. From the preceding 6 the plain loop produces
only ones on row one. The marked loop produces two fours and
then only ones. The end produces four and one.

## The exact wall calculation

In fact the calculation works for any such loop length \(C\)
a power of two at least 16. Put \(R=CM/2+7\), so
\(s=2R=N-2\) is the proposed last one. We have
\[
                  A_1=(1,2,1+3b),
\]
where \(b\) is binary of length \(2R\). Its entries come in
equal pairs \((b_{2j},b_{2j+1})=(v_j,v_j)\) except for the last
pair \((1,0)\). Here
\[
              v_{6+Ci/2}=a_i\quad(0\le i\le M),
              \qquad v_j=0\text{ elsewhere}.
\]
Let \(\Delta=1+S\) over the binary field, \(S\) forward shift,
and \(d_j=(\Delta^j b)_0\). For \(2\le t\le s\) the row suffix
from column two is exactly \(3\Delta^{t-1}b\).
By \(\Delta^2=1+S^2\),
\[
 d_{2j}=(\Delta^j v)_0,\qquad
 d_{2j+1}=0\ (0\le j<R-1),\qquad d_{2R-1}=1 .
\]
Directly \(W_0=W_1=W_2=C_2=1\). Subsequently
\(C_{t+1}=|C_t-3d_{t-1}|\), so \(C_{2j}=C_{2j+1}\) for
\(1\le j<R\). Pairing the steps proves \(W_s=1\) and all
earlier wall entries binary. The number of switches up to
\(C_s\) has parity
\[
 \bigoplus_{j=0}^{R-1} d_{2j}
       =\bigoplus_{l=0}^{R-1}
           \left(\binom R{l+1}\bmod2\right)v_l .
\]
Here \(d_0=0\) and the sum uses the hockey-stick identity.
Since \(R=CM/2+7\), an address \(l+1=7+Ci/2\) can be a binary
submask of \(R\) only for \(i=0,M\). These markers are both one.
Thus \(C_s=1\). Together with \(d_{2R-1}=1\) this gives exactly
the three terminal rows claimed.

The winner at height three traces back through threes against
zeros until row two. Its parents are four and one. Every four
in the strip was made from 6 and 2, proving the required route.

## One orientation word

The terminal gaps start at index two. Write each odd label above
as \(6k_i-1+2z_i\), with \(z_i\) a bit. The first eight bin
increments on this suffix are
\[
                          1,2,2,2,3,3,3,4 .
\]
For increments \(d_i=k_{i+1}-k_i\) the gaps are
\(3d_i+z_{i+1}-z_i\). On these eight increments the condition
\(Dg\equiv1\pmod3\) leaves just the nine bits \(010010010\).
For a direct finite check start with all four bit pairs, append
each possible bit and retain precisely those words satisfying
the latest comparison. The numbers left are \(3,3,3,2,2,2,1\).
Each later bit is forced by the [two-sided decoder](gilbreath-six-collatz.md).
Changing the new bit by one gives neighboring integer apices,
which cannot both be one modulo three. The displayed labels
supply existence. Thus every marked core reconstructs the same
word in both directions.

## Full rank on the same cones at all dates

Fix \(0<\alpha<1\), positive integers \(K,D_0\), and take
\(m=\lfloor N^\alpha\rfloor\). For large enough \(M\), besides
the mandatory first mark choose just the \(K\) marked loops with
indices \(i_v=(v+1)m\) for \(0\le v<K\).
The first four of each pair occurs at \(j_v=14+Ci_v\)
on row one. Set \(x_v=j_v-3m-CvD_0\).
The intervals of \(8m\) top gaps at these starts are disjoint
and each lies inside the repeated loops with just one marked
loop in it. For \(0\le t<m\) read the words
\[
    (A_t(x_v+d+i))_{0\le i<6m},\qquad
                    0\le d<D_0,\quad 0\le v<K .
\]
All the following independence assertions include the all-ones
word. The same arguments work whenever the marks are isolated
in these intervals and have distinct relative endpoints for
the chosen shifts, with the packets in the middle of the words.

On row one the departure from the constant one has value 3
at \(j_v,j_v+1\). At later dates the entries are zero or three.
For every \(1\le t<m\) the rightmost departure from the
background is still at \(j_v+1\), with value 3 above background,
since its right neighbor always has background value.
The relative endpoints \(3m+CvD_0+1-d\) are distinct.
A common background column removes the intercept and then these
endpoints give triangular independence over every field of
characteristic different from three. In particular each cone
has an odd site at date \(m\) and a free three route back to
the marked loop. Modulo three, every folded word is constant
at all dates from one onward.

For the signed predictions, at each date replace the absolute fold
by the signed forward difference multiplied by any spatial sign
mask of fixed common period \(q\). Masks may vary by date and
cone. This includes ordinary signed differences. Starting from
the plain periodic background gives periodic outputs of period
dividing \(J=\operatorname{lcm}(C,q)\). The change at a marked
loop is a single translated copy of the marked list minus the
plain list. It is nonzero over **every** field, since its first
two values are \(-3,2\). In a given field let \(r\) denote the
rightmost nonzero offset in that difference. Each signed step
keeps the last changed position \(j_v+1+r\), multiplying its
coefficient by a unit. Its support grows only to the left, by
at most one per step. Work inside the displayed windows, whose
input cones do not meet any other mark or the prefix.

Apply \(S^J-1\) to the words. This kills every periodic background
and the intercept and leaves the same nonzero rightmost positions
in the shortened windows, since \(C,q\) are fixed and \(m\)
grows. The positions are distinct after the chosen shifts.
Triangularity again proves independence, now over every field
including characteristic three and at every date including zero.
This proves the input assertion for the actual words as well.

In particular, modulo three at each \(1\le t<m\), subtracting
the signed predictions from the constant actual words retains
full independence with the intercept. Thus even the
[net comparison errors](gilbreath-ternary-fold-corrections.md)
can have full ternary rank while the folded row is constant.
This does not meet the actual prime adjacency hypothesis of
the error theorem.

## A finite-state extension through eleven

**FINITE-EXACT input to the same construction.** Replace the
starting label by 1487, take modulus \(Q=1155\) for the labels
divided by two, and keep the same prefix and end. The initial
residue is 166 and the prefix ends at 269. The following finite
recursion gives both loops of length \(C=256\) with gaps at most
19. Its state \((x,a)\) records the last gap and current residue.
For a plain loop start at \((6,269)\). For a marked loop first
append \(2,6\) reaching \((6,277)\). Append pairs
\[
             y=x\pm1,\qquad t=y\pm1
\]
using both choices independently, with \(1\le y,t\le19\)
and \(a+y,a+y+t\) units modulo \(Q\). The new state is
\((t,a+y+t\bmod Q)\). At 128 pairs total, both searches reach
\((6,269)\). The checker retains one path per state per length,
then verifies all residues and differences anew on each returned
list. The plain and marked sums are respectively 2310 and 3465.
Thus every choice of these loops in the construction avoids all
primes through eleven, with the same wall, decoding and rank proofs.

## Replay

    python3 -B 04-computation/experiments/gilbreath_clean_wall_full_rank.py

**FINITE-EXACT.** The [checker](../04-computation/experiments/gilbreath_clean_wall_full_rank.py)
builds every integer triangle for \(M=1,2,4,8\) in the explicit
family, 139 cases, and the three triangles for \(M=1,2\) in
the extended family. It checks every earlier wall entry, the
larger-parent path, the residue wheel and the strip decoder.
For each family it separately evolves three disjoint cones with
two shifted words apiece, at \(m=256,1024\) respectively.
At dates \(0,1,2,3,m/2,m-1\) it eliminates the actual and
ordinary signed matrices modulo 2, 3 and 5, and the correction
matrices modulo three at positive dates. The ordinary signed
matrices are computed modulo 30. The all-date assertions above
are by the endpoint proof.
