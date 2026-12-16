# Eight perspectives on one Rule 30 rank limit

**PROVED reductions, FINITE-EXACT examples, OPEN seed limit.**
The key reduction uses a staircase of **first different digits**.
An arbitrarily sparse increasing sequence of digit pairs suffices.
For example it is enough to prove an upper bound on a signed
four-point average at digit levels \(1,2,4,8,\ldots\) alone.
At a successful level, just one of four possible ways to split
a rectangle gives a contraction. A second result identifies a
different sufficient and necessary test at each **fixed** depth of
the eight-way Collatz construction. Neither requires assuming a rate
of growth of the effective rank.

## 1. The actual center and its binary matrix

Take \(x_0(i)=[i=0]\) and
\[
 x_{t+1}(i)=x_t(i-1)\oplus(x_t(i)\lor x_t(i+1)),\qquad c_t=x_t(0).
\]
For each binary length \(m\) set \(k+\ell=m-1\),
\(S=2^k,\ Q=2^\ell,\ L=SQ\). Use \(k,\ell\to\infty\), for example
\(k=\lfloor(m-1)/2\rfloor\). Define
\[
 A_{xy}=(-1)^{c_{L+x+Sy}},\quad 0\le x<S,\quad 0\le y<Q,\qquad
 P=\frac{\|AA^\top\|_F^2}{L^2},\qquad D=1/P.
\]
Here \(D\) is the participation ratio of the squared singular
values. For independent uniform \(x,x',y,y'\),
\[
              P=E A_{xy}A_{x'y}A_{xy'}A_{x'y'}.                 \tag{1}
\]
Thus \(P=1-2\Pr(\text{odd rectangle XOR})\) with repeated indices
allowed. Real fourth moments control this question. Binary rank
by itself can be large with very little effect on (1). For example
the binary identity has full rank while its sign matrix differs
from the all-positive matrix in a vanishing fraction of entries.

## 2. A staircase contraction

For \(0\le i\le k,\ 0\le j\le\ell\) let \(p_{ij}\) be the expectation
in (1) conditional on \(x\equiv x'\pmod {2^i}\) and
\(y\equiv y'\pmod {2^j}\). This is the mean purity of the submatrices
at the specified low prefixes. At interior indices let \(K_{ij}\)
instead condition on **exactly** \(i,j\) common low bits, so the next
bits differ on both axes. With \(v_2(0)=\infty\), the conditions are
\[
                     v_2(x-x')=i,\qquad v_2(y-y')=j.
\]
Each rectangle then has four distinct times. An exact check at a
negative value of \(K_{ij}\) is possible because this conditional
expectation is signed.

Splitting the rows of any submatrix into even and odd children
after deleting the common prefix gives
\[
                 p_{ij}\le p_{i+1,j}\le2p_{ij}                   \tag{2}
\]
and likewise on columns. Indeed form the two positive semidefinite
column Gram matrices by averaging outer products of unit-normalized
rows within each child. The parent purity is the squared Frobenius
norm of their mean, the child average is the mean squared norm.
Use convexity for the first inequality and their nonnegative inner
product for the second. At the top boundary with one row or column
the purity is one.

Write \(a=p_{ij}, b=p_{i+1,j}, c=p_{i,j+1}, d=p_{i+1,j+1}\).
Conditionally on the common prefixes, each next digit pair agrees
with probability one half. Inclusion-exclusion gives
\[
 K_{ij}=4a-2b-2c+d,\qquad
             \boxed{a\le \tfrac14 K_{ij}+\tfrac34 d}.            \tag{3}
\]
This uses \(b,c\le d\). The coefficient is sharp for the one-step
inequality. The two-by-two Hadamard matrix has
\((a,b,c,d,K)=(1/2,1,1,1,-1)\). Further
\[
                  |K_{ij}|\le d\le2^{i+j+2}P.                   \tag{4}
\]
For the first bound, fix the prefix pair. The conditional product
is the trace of the four quadrant matrices taken cyclically, with
two transposed and each normalized by the square root of its number
of entries. Its absolute value is bounded by the geometric mean of
their purities. Indeed split the trace into two products and apply
Frobenius Cauchy–Schwarz. For each product use
\(\|UV^\top\|_F^2=\langle U^\top U,V^\top V\rangle_F\).
Apply the arithmetic mean bound and average over prefixes.

For **any** list of \(h\) interior pairs \((i_s,j_s)\) strictly
increasing in both coordinates, monotonicity bridges the gaps in
(3). Therefore
\[
 P\le (3/4)^h+\frac14\sum_{s=0}^{h-1}(3/4)^s K_{i_s,j_s}.        \tag{5}
\]
In particular, a chain with all entries at most \(\epsilon\)
gives \(P\le\epsilon+(1-\epsilon)(3/4)^h\).
The chain need not be preselected. For each \(0<\epsilon<1\)
mark the entries at most \(\epsilon\). Then
\[
 D_m\to\infty
 \quad\Longleftrightarrow\quad
 \text{for every such }\epsilon,\text{ the longest marked chain
 tends to infinity}.                                           \tag{6}
\]
Necessity follows because by (4) each fixed finite square eventually
becomes marked. This ordered grid tests digit agreement, distinct
from a Hamiltonian-path tiling of a tournament.

## 3. Doubling the levels

Fix any infinite strictly increasing chain of nonnegative digit pairs,
independent of \(m\). Each fixed pair exists on all sufficiently
large cuts. The strongest convenient quantifier is
\[
 \boxed{\displaystyle
 D_m\to\infty\quad\Longleftrightarrow\quad
 \liminf_{s\to\infty}\ \limsup_{m\to\infty}K^{(m)}_{i_s,j_s}\le0.}   \tag{7}
\]
For the forward implication use (4). Conversely, for any
\(\epsilon>0\) select arbitrarily many fixed pairs with inner
limsup less than \(\epsilon\). They are simultaneously marked for
all sufficiently large \(m\). Apply (5). In particular one may
take \(i_s=j_s=2^s\), or \(i_s=j_s=8^s\), or skip arbitrarily
many levels. No exchange of limits is made. A single favorable
level moving with \(m\) does not give a long chain.

Equivalently, if \(P\ge\delta>0\) on a subsequence, then in each
of those matrices **every** chain has at most
\(\log(\delta/2)/\log(3/4)\) entries with \(K_{ij}\le\delta/2\),
by applying (5) to just those entries. Thus on a bad subsequence
there must be a systematic preference for even parity throughout
almost every level of any long increasing chain.

## 4. Rule 90 in physical space

The difference of the two times on a row edge is \(2^i\) times an
odd number. It need not be a power of two. If \(F\) is the Rule 30
map and \(R\) is Rule 90, then \(Fx=Rx\oplus J(x)\) with
\(J(x)_a=x_a(1-x_{a+1})\). This gives an exact expression for
each row-edge sign as a free Rule 90 term times the accumulated
corrections, given in the [short-current analysis](rule30-rank-current.md).
At an arbitrary lag \(q\), the free term at the center uses the
\(2^{\operatorname{popcount}(q)}\) submask sites. Their number
drops to two at a dyadic lag. A typical lag in (7) retains many
other sites and the nonlinear corrections.

There is a different way to exploit the free term. The
[triangular restart proof](rule30-rank-wedge.md) assigns a distinct
restart time \(S2^d\) to each selected row. The outermost live cell
contributes the fresh high digit \(d\). Thus these initial signs
are exactly independent on the real single-seed cut. The obstruction
is that the correction signs can remember these same digits.
A constant output is the extreme counterexample to inferring
cancellation from the uniform free signs alone.

## 5. Collatz preimages at fixed depth

Use the [eight-way inverse construction](rule30-rank-mergers.md)
at **fixed** depth \(r\), on each axis. It has \(M=8^r\) leaves
of width \(d_r=14r-3\). Distinct leaves have common Collatz
endpoints and equal odd counts. Hence the meeting survives
arbitrary common high extensions. Let \(w_r(i)\) be the proportion
of ordered distinct leaf pairs whose difference has valuation \(i\).
It is supported on \(0\le i<d_r\). Define
\[
                        Z_{m,r}=\sum_{i,j}w_r(i)w_r(j)K^{(m)}_{ij}. \tag{8}
\]
With the full unit mixtures of that construction this is the
four-read mean conditional on distinct leaves on both sides.
Indeed the parity and Pascal maps preserve the first differing
bit. Multiplication by a uniform polynomial with constant one
maps such a difference to a uniform mask at that valuation, by
triangular substitution. Uniform XOR origins then give exactly
the conditional law defining \(K_{ij}\).

Coincident pairs have sign one. The full mean therefore equals
\[
 R_{m,r}=\frac2M-\frac1{M^2}+(1-1/M)^2 Z_{m,r}
                  \ \ge\ P_m.                                  \tag{9}
\]
The inequality is Jensen over translated submatrices, or (3) of
the [mask proof](rule30-rank-mergers.md). Combining (4) and (9)
gives a second fixed-level equivalence
\[
 \begin{aligned}
 D_m\to\infty
 &\iff \text{for every fixed }r,\quad Z_{m,r}\to0\\
 &\iff \liminf_{r\to\infty}\limsup_{m\to\infty} Z_{m,r}\le0 .
 \end{aligned}                                                  \tag{10}
\]
This uses all units at each fixed depth. It is distinct from the
sparse list construction at growing depth.

## 6. Staircase Young diagrams and metagraph classes

The [tournament lift](rule30-rank-tiling.md) takes a square dyadic
sign matrix of order \(d\) to an unmarked tournament on \(4d\)
vertices, put in path order by switching. Each nonconsecutive
pair is one binary tile of the staircase \(\delta_{4d-2}\).
The converse-merged class remembers the diamond count \(J\).
The matrix purity is exactly
\[
            \frac83-\frac1d-\frac{2}{3d^2}-\frac{J}{d^4}.
\]
In particular the mean of this expression on the translated
\(8^r\)-by-\(8^r\) submatrices equals (9). One must keep sampling
multiplicities. Merely counting different classes loses the mean.
A direct tournament orientation on the row and column sets without
doubling can lose even the matrix rank, as the four-vertex
counterexample in the lift shows.

## 7. Exact checks through the 23-digit shell

At \(k=\ell=11\), the [integer computation](../04-computation/experiments/eight_rule30_strata.cpp)
gives the complete table of conditional sums for (1). A
[second checker](../04-computation/experiments/eight_rule30_strata.py)
checks the identities and inequalities at **every** position and
the predicted weights of every unit-scrambled displacement. For
depth one the counts \(56w_1(i)\) at levels zero through five are
\(24,10,10,8,2,2\). Averaging over all \(2^{20}\) pairs of units
and \(2^{22}\) pairs of origins by these exact weights gives
\[
     Z_{23,1}=-11772521/26938034880512,\qquad
     R_{23,1}=8246325435799/35184372088832.
\]
The fraction of odd nondegenerate rectangles is about
**50.00002185%**. The identity unit alone gives the different
[49.999637%](rule30-rank-mergers.md#every-translated-eight-by-eight-tile-at-23-digits).
Neither estimate treats overlapping rectangles as independent.

| Information used | Certified lower bound on \(D\), rounded down |
|---|---:|
| (5) with levels \(0,3,6,9\) | 3.16 |
| (5) with levels \(0,1,2,4,8\) | 4.21 |
| (5) with all eleven diagonal levels | 23.68 |
| Full table and (1) | 1024.45 |

To reproduce after generating [the center bytes](rule30-eight-center.md#reproduction),
run the following with the same temporary directory.

    c++ -std=c++17 -O3 04-computation/experiments/eight_rule30_strata.cpp -o "$d/grid"
    "$d/grid" "$d/bits" > "$d/table"
    python3 -B 04-computation/experiments/eight_rule30_strata.py "$d/table"

For each row pair the C++ loop starts with the products at every
column. It sums them up the tree of low-bit prefixes. Multiplying
the two child sums counts precisely pairs separating at that bit.
It compares to direct four-index enumeration through five digits
per side, tests Walsh and constant controls, and checks the full
Gram moment against the independent packed count. The input is
the same SHA-256-checked file as in the merger checker. Run that
checker too when verifying a new file.

## 8. What would prove each prize?

* **Nonperiodicity.** Even unbounded \(D_m\) suffices. For example,
  it would suffice to exhibit an unbounded sequence of individual
  shells with marked chain lengths tending to infinity and thresholds
  tending to zero. In any periodic tail of period \(p\) every late
  matrix has at most \(p\) different rows.
* **Balance.** Either (7) or (10) implies uniform Fourier cancellation
  on prefixes by the [shell estimate](rule30-rank-wedge.md#separating-periodic-components).
  Zero frequency gives limiting density one half.
* **Computational effort.** The [crossing argument](rule30-crossing-moments.md)
  converts small \(P\) to lower bounds on the one-tape model.
  Even maximal rank at every cut is compatible with a paired-digit
  function computable in quadratic time in the number of digits.
  That hostile example passes both (7) and (10). A proof of
  [Prize 3](https://github.com/WolframInstitute/Rule30PrizeKit#problem-3)
  needs more information about the actual computation.

The remaining seed-specific question in (7) is whether the parity
preference can stay uniformly positive at all but boundedly many
levels. The checks at 23 digits cannot decide that question. A
near-doubling of the measured ranks across a finite run of scales
is insufficient to iterate a lower bound.

The methods used here follow the repository's
[analogy and implication checks](../00-navigation/META-PATTERNS.md#type-every-analogy-and-every-implication).
In particular the Collatz map transports an exact address relation.
The free Rule 90 evolution needs its nonlinear correction, and the
metagraph quotient needs the lifted comparisons. The new restriction
to matched digit levels is a consequence of positivity of the
real Gram matrices, independent of the arithmetic of the addresses.
