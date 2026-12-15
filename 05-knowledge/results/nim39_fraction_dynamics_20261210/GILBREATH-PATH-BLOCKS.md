# Repeated direction words force losses on one Gilbreath path

**CONDITIONAL on an attained rightmost mod-four zero.** Follow any one
path to the wall at time $n$ on the consecutive odd primes. Fix
$0<a<b<1$. At $\gg\log n$ dyadic widths $B\in[n^a,n^b]$, one of
the following must occur on this path after time $B-1$.

* There are many different words of $B$ successive direction choices
  with their starting positions modulo $B$, even among blocks with
  no odd payment.
* There are many actual odd payments in different blocks.

In the second alternative the distinct residues can be required when
the number of different direction words with starting positions is
bounded **on all blocks**. The precise bound below also treats exceptional
blocks. Here “many” means any prescribed fixed number, with constants
and threshold allowed to depend on that number. All the widths work
simultaneously for all paths. The same date cannot be counted several
times at one width. No extra losses are counted on other branches.

In particular, a late first failure $W_n=2$ with a bounded number of
payments would require an unbounded number of distinct such words
on the actual winner to $X=3$. This excludes the Thue–Morse direction
sequence, with arbitrary shift, reflection, reversal and boundedly
many errors, even though it turns frequently. It still allows a path
with sufficiently many different words. The needed rank input is
[prime-sign rank in power bands](GILBREATH-RANK-BANDS.md).

## A deterministic rank bound

**PROVED for any binary labels.** Let $p_0=3,p_1=5,\ldots$ denote
the odd primes and $f_i=(p_i-1)/2\bmod2$. The proof only uses
that the input half-gaps have parity $\Delta f$, where $\Delta=1+S$
is the binary forward difference. Take the full triangle of $n+1$
gaps. Start at the wall $W_n$ and follow the chosen path backwards.
At step $j=n,\ldots,1$ the current gap interval is $[l_j,v_j]$
with $v_j-l_j=j$. Let $d_j=0$ if deleting the left end, $1$ if
deleting the right. Put $d_{n+1}=0$. Then
$v_j-v_{j-1}=d_j$. Write $p'_j$ for the parity of the skipped
parent, $h_j$ for the parity of the current cell and
$t_j=d_j+d_{j+1}$ for the binary turn indicator. Thus
$h_{j-1}=h_j+p'_j$.

Use the [one-step delayed interpolation](GILBREATH-TURN-RANK.md)
on $0\le i\le n$, with $P_j(z)=\binom zj\bmod2$ extended
periodically to integer arguments by any dyadic period above $j$.
It gives
$$
   f_i=a_0+\sum_{j=1}^n a_j P_j(v_j-i),\qquad
   a_j=p'_j+t_j h_j.                                            \tag{1}
$$
Indeed the read uses the skipped parent for a straight step and
the retained one for a turn. The same formula works if $d_n=1$,
using the virtual earlier direction $d_{n+1}=0$ in the duality
proof there. The term of order $n+1$ vanishes on this domain.

Fix a dyadic $B$. Consider any whole rows $i=yB+z$ with $0\le z<B$
and both $i,i+B$ in $[0,n]$. Denote by $\rho_B$ the binary rank
of the adjacent XORs $f_i+f_{i+B}$ in this rectangle. In (1) the
orders below $B$ vanish on taking this XOR. Split the remaining
dates into full blocks $qB,\ldots,qB+B-1$, $q\ge1$, and at most
one partial block. Record on a full block
$$
          \mathcal D_q=
          \big(v_{qB}\bmod B,\ d_{qB},\ldots,d_{qB+B}\big).
$$
The extra direction at the end determines the final turn.

**Each fixed record and fixed length-$B$ coefficient word**
$(a_{qB+r})_{0\le r<B}$ **cost at most three units of rank across
all their occurrences.** More generally if the coefficient words for
one record span dimension $L$, their total rank cost is at most $3L$.
Indeed write $v_{qB}=w_q B+\theta$ and
$c_r=\sum_{j=1}^r d_{qB+j}$ using integer addition. By Lucas,
$$
 P_{qB+r}(v_{qB+r}-i)
   =P_r(\theta+c_r-z)\, P_q(w_q-y+\sigma),\qquad
   \sigma=\left\lfloor\frac{\theta+c_r-z}{B}\right\rfloor
        \in\{-1,0,1\}.
$$
For each basis word and each $\sigma$, sum its low factors over
$r$ at each column $z$ with this carry. The resulting column pattern
is independent of $q$. Each occurrence contributes a multiple of it
in each row, including after taking adjacent row XORs. This proves
the rank cost. One arbitrary partial block costs at most three by
the same splitting, retaining just its available terms.

For the block ending at $e=qB+B-1$ the coefficient vector is
$$
 a_{qB+r}=h_e t_{qB+r}+
 \sum_{0\le \ell<B}p'_{qB+\ell}
   \big(1_{r=\ell}+1_{r<\ell}t_{qB+r}\big).                      \tag{2}
$$
Thus every clean block (no odd sibling) with one record uses
only one basis word, however many turns it contains. If $C$ is
the number of distinct records on clean blocks and $P$ the number
of full blocks with any odd sibling, then
$$
                       \rho_B\le3(1+C+P).                       \tag{3}
$$
Clean straight blocks can be omitted from $C$, since $t=0$ there.

## Distinct dates and residues on the same path

Choose any dictionary of $K$ records, possibly after seeing the path.
Let $U$ count the full blocks outside the dictionary. On the remaining
blocks draw an edge from $q$ to $\ell$ when $p'_{qB+\ell}=1$.
Let $\nu$ be the size of any maximal matching. Then
$$
                   \rho_B\le3\big(1+U+K+(K+1)\nu\big).           \tag{4}
$$
In fact the matched vertices cover every edge. Charge a single word
for each of the $\nu$ matched blocks. In every other dictionary
block only the $\nu$ matched residues can occur in (2). This costs
at most $1+\nu$ basis words per record. The unmatched records
outside the dictionary cost at most one word per block, proving (4).
Ordering the matched dates and keeping alternate ones retains at
least $\nu/2$ with distances at least $B$ and distinct residues.

By the [rank theorem](GILBREATH-RANK-BANDS.md), if the supremum of
real parts of nontrivial zeros of $L(z,\chi_4)$ is attained, $\rho_B$
exceeds any prescribed fixed threshold on a suitable rectangle at
$\gg\log n$ widths in the stated band. The rectangles fit in $[0,n]$
since $b<1$. Consequently (3) forces many distinct clean records or
many paid blocks. Under a bounded dictionary with bounded exceptions,
(4) forces the stronger matching of odd payments. On a positive
winner they are genuine losses, so each retained date consumes at
least one unit of the selected source's height.

## The even wall and policies that turn often

At a first failure $W_n=2$ let $s$ be the last earlier one and
$u=n-s$. By the [last-one identity](GILBREATH-FIRST-FAILURE.md)
the winner passes through $X=A(s,u)=3$, then pays one at $s+1$
and stays straight with no further payment. Thus if the number of
payments is bounded, the unbounded clean records in (3) must occur
on the route to $X$. In fact one may count only blocks with at
least one turn and odd active height, since others contribute zero.

Here is a useful class of excluded policies. Suppose a reference
direction word has at most $D$ distinct aligned length-$(B+1)$
words for each dyadic $B$, and its cumulative number of right
deletions through date $j$ differs from $\alpha j$ by at most $E$,
where $\alpha$ is rational with denominator $Q$. The record count
is at most $D Q(2\lceil E\rceil+2)$, since the unknown starting
column adds a single common translation and $\alpha qB\bmod B$
has at most $Q$ values. Changing $L$ letters spoils at most $2L$
blocks directly and increases the cumulative error by at most $L$.
These estimates also apply on a single interval of dates with
an extra common translation and at most two boundary blocks.

For example take $d_j=\operatorname{popcount}(j+t)\bmod2$ with
nonnegative indices. Every consecutive pair starting at an even
index is balanced, so any interval has discrepancy at most one
from half its length. On aligned dyadic blocks of the unshifted
word each block is one fixed word or its complement, by separation
of the high and low binary digits. At a common shift, a length-$(B+1)$
word uses at most two such blocks with the same offset, giving at
most four choices. Reversal and interchange of directions retain
these bounds. Hence a bounded number of such stretches plus a
bounded number of errors on the route to three cannot account for
the repeated clean turns required by (3). The straight final
stretch has constant phase in this example's wall application.

**OPEN.** An arbitrary sequence of unpaid turns may have many
different records. This theorem prices repeated direction words
on a single winner. It does not infer that all direction words
arising from consecutive primes must repeat.
