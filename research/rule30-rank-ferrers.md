# Center rank from sampled products of the right neighbor

**PROVED for the actual Rule 30 center.** Taking the product of two
successive readings of site one, then sampling every other tick,
creates a path of constraints controlled by center bits. This gives
linear rank lower bounds using the products alone. The bounds can
be much smaller than the actual center rank. Their divergence on
the single seed is **OPEN**.

For any list of start dates \(b\), use the center rows
\(C_b=(c_b,\ldots,c_{b+2h-1})\), \(c_t=x_t(0)\), and write \(R\)
for their binary rank. One can take the positive block starts
\(b=2hj\) as in [neighboring cuts](rule30-neighboring-cuts.md),
or any subset of the high addresses in a binary time cut. Let
\(r_t=x_t(1)\) and put
\[
        m_t=r_t r_{t+1},\qquad z_i(b)=m_{b+2i},\quad 0\le i<h.
\]
If \(r_t=1\), the next right bit is \(1-c_t\). Hence
\(m_t=(1-c_t)r_t\), exactly the visible right bit of
[the eastern channel](rule30-eastern-moments.md). More is true.
Once \(m_t=1\), the next right bit is 1. Its successor is then
\(1-c_{t+1}\), giving
\[
 z_i z_{i+1}=z_i(1-c_{b+2i+1})(1-c_{b+2i+2}).                       \tag{1}
\]
This two-step implication uses no assumption about site two.

## Powers of two versus the Fibonacci count

Let \(H_j(Z)\) be the binary rank of evaluating all squarefree
monomials of degree at most \(j\) on the rows \(z(b)\), including
the constant. For \(0\le j\le h\),
\[
 H_j(Z)\le
 \min\left\{\sum_{k=0}^j\binom hk,\quad
     2^R\sum_{k=0}^j\binom{h-k+1}k\right\}.                         \tag{2}
\]
Fixing one center row, (1) eliminates the later factor of any
adjacent pair, possibly killing the monomial. Repeat until the
support has no adjacent indices. The \(k\)-subsets with this property
have the second indicated count, by subtracting \(0,1,\ldots,k-1\)
from the ordered indices. There are at most \(2^R\) center rows
and rank is subadditive under stacking.

At \(j=h\), \(H_h(Z)\) counts distinct product words by the existence
of point indicators. The two monomial counts are \(2^h\) and
\(F_{h+2}\), with \(F_0=0,F_1=1\). In particular
\[
               R\ge\log_2|\{z(b)\}|-\log_2 F_{h+2}.
\]
This is the path independence polynomial of
[THM-485, hard-core transfer](../01-canon/theorems/THM-485-two-temperatures-viswanath.md)
at activity one. The no-adjacency family here indexes **monomials**.
The physical time addresses still use ordinary binary digits. For
the danger of identifying the two Pascal matrices see the
[Zeckendorf versus binary comparison](../05-knowledge/results/littlewood_zeckendorf_gilbreath_pascal_two_tiling_nonautomatic_20261212.md).

## A sharper test on selected rows

Join two product words if at some index they both have 1 and
their successors differ. By (1) their center rows must be distinct.
Thus any induced subgraph on observed words with chromatic number
\(K\) gives \(R\ge\lceil\log_2 K\rceil\).

On the whole binary cube the clique and chromatic numbers both
equal \(F_{h+1}\). Words beginning with 1 and containing no 00 form
a clique. At the first differing digit, the preceding common digit
must be 1. For a matching coloring use \(h-1\) bits, taking bit
\(i\) to be \(z_{i+1}\) when \(z_i=1\), and 1 otherwise. Two
adjacent vertices have different colors, and the color never
contains 00. In particular one can use just the observed members
of the displayed clique.

There is also a direct linear test requiring few rows. Let \(I\)
be a set of indices in \(1,\ldots,h-1\) for which a word with the
single zero at \(i\) occurs, for every \(i\in I\). Then **\(R\ge|I|\)**.
In the witnessing row for \(i\), the center pair at positions
\(2i-1,2i\) is nonzero by (1). All such pairs at earlier positive
indices vanish. Selecting one nonzero coordinate per diagonal
pair gives a triangular minor. It suffices to observe the prefix
\(1^i0\) at each chosen length, allowing arbitrary later digits.

## The Ferrers diagram behind the bound

For a prescribed center word allow the bit \(x_t(2)\) to be chosen
independently at every tick. This relaxation is exact for the single
equation at site one. The only forbidden transition of \(r_t,r_{t+1}\)
is \((1,c_t)\). Equivalently, switching \(r_t\) by the XOR of the
earlier center bits makes it nondecreasing where that XOR is zero
and nonincreasing where it is one. On every center-zero run the
visible word \(m\) is a suffix of ones. Chosen suffix lengths are
ordered along a chain, giving a triangular Ferrers incidence matrix.
Across one intervening center one, any nonempty left suffix forbids
the right suffix from occupying its first site. No other restriction
on these lengths is needed in this relaxation. Indeed an active
suffix forces entry into the intervening ones with \(r=1\), followed
by 0. Once at zero, the next bit is free. For an inactive suffix one
may enter with zero, and any additional intervening ones allow a
free final choice by retaining zeros until the last step.

For the fixed alternating center \(0101\ldots\), all no-11 product
words \(z\) occur in the relaxation. Set \(r_{2i}=r_{2i+1}=z_i\).
The next even bit must vanish when \(z_i=1\), and is free otherwise.
On this family the no-adjacency monomials up through degree \(j\)
are independent, since their evaluation on supports of size at most
\(j\) is the triangular subset-containment matrix with diagonal ones.
Thus the **single-fiber** count in (2) is sharp at every degree.
Even the ordinary product rank can be \(h\) by the unit vectors,
with one fixed center row. A transfer of high product rank alone
would need information beyond the one-site update. These arbitrary
site-two choices are not asserted realizable by a Rule 30 trajectory.

## Exact checks

Run the [checker](../04-computation/experiments/eight_rule30_ferrers.py).

    python3 04-computation/experiments/eight_rule30_ferrers.py
    python3 -O 04-computation/experiments/eight_rule30_ferrers.py

**FINITE-EXACT.** The 510 center words of lengths 1 through 8 are
checked against direct enumeration of the right-trace transition
rule, including (2) per fiber and equality on alternating centers.
Clique and coloring controls run through \(h=10\).
The actual single-seed calculation takes every positive block start
\(b=2hj\) with \(b+2h\le2^{17}\). It computes one extra tick for
the product check. The last column uses one center row, the last
observed, for each distinct product word.

| \(h\) | Product words | Displayed clique observed | Single zero witnesses | Center rank on representatives |
|---:|---:|---:|---:|---:|
| 5 | 32 | 5 | 4 | 10 |
| 6 | 64 | 8 | 5 | 12 |
| 7 | 127 | 12 | 5 | 14 |
| 8 | 242 | 13 | 2 | 16 |
| 10 | 677 | 4 | 1 | 20 |
| 12 | 1384 | 2 | 0 | 24 |
| 16 | 2725 | 0 | 0 | 32 |

A size bound for the whole compatible family does not guarantee
that the actual trajectory visits a growing clique or enough
independent thresholds.

## A triangular test with gaps

With both sampling phases available there is a stronger way to
extract individual entries. At every age \(t\)
\[
                m_t=1\quad\Longrightarrow\quad c_{t+1}=1-m_{t+1}.
\]
Indeed \(r_{t+1}=1\) at such a date. Take any distinct indices
\(i_1,\ldots,i_s<h\), in any order. Suppose there are starts
\(b_1,\ldots,b_s\) where the two-bit sample of \(m\) at
\(b_j+2i_k,b_j+2i_k+1\) is 11 for \(k<j\) and 10 for \(k=j\).
Then the rows at the chosen starts and columns \(2i_k+1\) of the
center have an upper triangular minor with diagonal ones. **No
conditions are imposed on dates in the gaps.** In particular neither
a run of \(s\) consecutive marks nor a full collection of all
patterns is necessary. This transfer uses two successive products
of site-one bits, in contrast with the separate
[moving spatial product](rule30-rank-five.md).

**FINITE-EXACT.** Use all positive multiples of width \(w\) with the
block ending by date \(2^{17}-1\). Choose a pair index allowing
at least one 10 on the remaining starts and maximizing the number of
11 continuations. Break ties by least index. Use the first 10 as
the witness and keep all 11 starts. The code constructs the minor
from the product sequence, then checks it directly in the center.

| Width | Allowed indices | Chosen indices in pivot order | Rank at least |
|---:|---|---|---:|
| 64 | Powers of two | 1, 2, 16, 4 | 4 |
| 256 | Positive Fibonacci numbers | 55, 8, 1, 13, 3 | 5 |
| 2048 | All | 183, 128, 100, 763, 1, 2, 26 | 7 |

For example the five Fibonacci witnesses start at 2048, 4352,
37888, 83712 and 52992. These restricted finite tests do not assert
a necessary criterion on the chosen indices.
