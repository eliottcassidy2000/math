# How much does the rest of a prime block determine?

**PROVED using the cited classical theorems.** Choose a block of
\(m\) consecutive primes uniformly among the blocks contained in
\([X,2X]\). Hide one prime in the interior, or several primes, and
retain all relative positions of the others. Even retaining every
comparison sign, all the Rule 90 parities, and the named carry chamber
at **each prime**, one can quantify how much of the missing integer
information remains. For fixed block size and fixed residue modulus,
the conditional entropy per missing prime, in bits, is
\[
                 (\log_2\log X-K)_+ + O(1).
\]
This is an empirical statement about actual consecutive primes.
It uses neither a random model for the primes nor a prime tuple
asymptotic. The probability space is the choice of starting index.

The same law holds for the apex when a single position in a
power-of-two size block is hidden, including a middle position.
The relevant fact about Rule 90 here is the rank of a matrix of
coefficients. Merely reading the parity values would miss it.

## 1. A precise experiment

Write \(L=\log X,\ U=\log L\) with natural logs, and let
\[
 p_0<\cdots<p_{m-1},\qquad h_j=p_j-p_0,\qquad
 T^0_j=p_j,\quad T^{a+1}_j=|T^a_{j+1}-T^a_j|.
\]
Use the [marked carry partition](zeckendorf-ferrers-typical-chambers-and-gilbreath-color-transfer.md)
on the phase circle of length one. Here
\(\alpha=(\sqrt5-1)/2,\ E(p)=\lfloor\alpha(p+1)\rfloor-\alpha p\).
The level \(K\) label names the interval containing \(E(p)\) after
cutting at \((\alpha-j)/2^i\bmod1\) for \(0\le i\le K\).
There are \(2^{K+1}-1\) intervals, each of width at most \(2^{-K}\).
These two bounds are all that is needed. Positive integers never
land on a cut, by irrationality.

Fix \(0<\delta<1\), a finite set \(S\) of primes containing 2 and
a constant \(C\). Assume \(2\le m\le U,\ 0\le K\le B\),
\(2^B\le X^{1-\delta}\). Choose a modulus \(4\mid W\le L^C\)
supported on \(S\). Fix a nonempty set \(F\subseteq\{1,\ldots,m-1\}\)
of \(r\) holes. Reveal the following data \(Y\).

* Give all offsets \(h_j\) for \(j\notin F\). In particular both
  sides of an interior hole are available.
* Give the level \(B\) label of \(p_0\), and the level \(K\)
  labels of **all** \(p_j\), holes included.
* Give every \(p_j\bmod W\), including those hidden. Thus the
  unscaled parity of every halved positive-depth cell is available.
* Give all comparison signs, with ties distinguished, in the whole
  triangle. No restriction is imposed on where ties occur.

Do not give \(p_0\) itself. Exact knowledge of even one absolute
prime and its index in the block trivially specifies all the others
by consecutivity. This experiment measures relative information.

With entropy in nats put
\(D=(\log L-K\log 2-\log W)_+\). Then
\[
 \boxed{\quad
 rD-O_{\delta,S,C}(rm\log(2m/r))
 \le H(h_F\mid Y)
 \le rD+O_{S,C,\eta}(r\log(2m))+r\eta U
 \quad}                                                       \tag{1}
\]
for every fixed \(\eta>0\). With fixed \(W\) the last term can be
dropped, allowing the constant to depend on \(W\).
In particular for \(m\log(2m/r)=o(U)\) the error is \(o(rU)\).
If \(W2^K\ge L^{1+\epsilon}\) the offsets can be recovered
simultaneously with probability tending to one, for any fixed
\(\epsilon>0\). In the opposite range \(W2^K\le L^{1-\epsilon}\)
and \(m\log(2m/r)=o(U)\), every rule using \(Y\) to output at most
\(\exp(rD-\epsilon r U/2)\) candidate vectors has success
probability tending to zero. This includes rules fitted to the
entire finite population of blocks.

The collective distinction is strongest when the number of holes
grows as a positive fraction of the block. Then any \(m=o(U)\)
is allowed in the asymptotic conclusion. With a single hole
the condition is \(m\log(2m)=o(U)\).

The result is averaged over the revealed labels. It need not hold
at each label or at the special starting prime 2.

## 2. Why the primes jointly supply the information

We give details of a uniform upper sieve. This also explains how to
avoid a growing loss from unusually many collided residue classes.
For distinct offsets \(h\) of length \(m\) define
\[
 Z(h)=\sum_{i<j}\ \sum_{\substack{q>2m\ {\rm prime}\\q\mid h_j-h_i}}1/q .
\]
For one prescribed level \(B\) label of the start and one prescribed
class of the start modulo \(W\), the number of translates with
all labels \(p+h_j\) prime in \([X,2X]\) is at most
\[
 \frac{X}{2^B W L^m}\exp\{O_{\delta,S,C}(m\log(2m))+Z(h)\}.
                                                               \tag{2}
\]
Adjacency may be dropped for this bound.

Here is the square-weight argument, in the spirit of the
[Selberg upper sieve](https://people.math.harvard.edu/~landesman/assets/analytic-number-theory-notes.pdf#page=111).
Put \(R=X^{\delta/12}\), \(z=R^{1/(10m)}\), and use primes
\(\max(2m,\max S)<q\le z\). Write \(\nu_q\) for the number of
occupied offset classes and \(g_q=\nu_q/q,\ b_q=g_q/(1-g_q)\).
Define a function of the translating integer, equal to \(-1\)
in the \(\nu_q\) forbidden classes and \(b_q\) elsewhere.
It has mean zero and second moment \(b_q\) modulo \(q\), and
absolute value at most one. Let \(f_d\) and \(b_d\) be the products
over \(q\mid d\) for squarefree \(d\) supported on these primes.
Include the empty product. For \(G=\sum_{d\le R} b_d\),
\[
                  \left(G^{-1}\sum_{d\le R} f_d\right)^2
\]
majorizes the survivor indicator. Its mean in independent uniform
residue classes is \(1/G\) by orthogonality.

On integers restricted to an interval in \([X,2X]\), a single
class modulo \(t\) and a phase arc of length \(\ell\), the count
equals the interval length times \(\ell/t\), up to \(O(t\log X)\).
Indeed the rotation on the progression has step \(t\alpha\) up
to sign. Pull back the arc to \(t\) arcs for the rotation by
\(\alpha\). Each has discrepancy \(O(\log X)\) in counting units.
For this last fact a block of Fibonacci denominator length \(v\)
lies within \(1/v\) of a translated grid of mesh \(1/v\), by
the convergents of \(\alpha\). Greedy Fibonacci decomposition
uses \(O(\log X)\) such blocks.

For each pair \(d,e\), sum this error over at most \([d,e]\)
classes modulo \(W[d,e]\) after fixing the start class.
The total error even before division by \(G^2\) is
\(O(WR^6\log X)\). The main term is at most \(X/(2^B WG)\).
The error is negligible even against \(X/(2^B W L^m)\).

Under weights proportional to \(b_d\) without truncation,
the expected \(\log d\) is
\(\sum g_q\log q\le m(\log z+O(1))<(\log R)/2\)
by [Mertens' estimates](https://doi.org/10.1515/crll.1874.78.46).
So \(G\ge\tfrac12\prod_q(1-g_q)^{-1}\).
Also \(m-\nu_q\) is at most the number of pairs colliding
modulo \(q\). Consequently
\[
 \log G\ge\sum_q g_q-O(1)
          \ge m\log L-O_{\delta,S}(m\log(2m))-Z(h).
\]
This proves (2). The same proof at \(m=2,W=1,B=0\) gives
the unmarked bound \(O(X L^{-2}e^{z_2(u)})\) for a prime pair
at distance \(u>0\), where \(z_a(u)=\sum_{q>2a,\ q\mid u}1/q\)
and \(q\) always denotes a prime.

**Paying for all collisions on the actual distribution.**
By the prime number theorem there are
\(N\sim X/L\) possible starting indices. The actual mean of
\(h_j-h_i\) is \(O(m L)\) since every interprime gap occurs
at most \(m\) times for a fixed pair of indices. For \(T\ge1\),
\[
 \mathbb E\left[e^{m z_m(h_j-h_i)}[h_j-h_i\le T]\right]
 \ll L^{-1}\sum_{u\le T}\exp(z_2(u)+m z_m(u))\ll T/L .         \tag{3}
\]
For the first inequality any prime pair at those fixed indices
belongs to at most one start. For the second expand the positive
divisor product with local increment
\(\exp(([q>4]+m[q>2m])/q)-1\).
Averaging over \(u\le T\) costs at most the product of one plus
each increment divided by \(q\). Its log is bounded by a constant
times \(\sum_{q>4}q^{-2}+m\sum_{q>2m}q^{-2}=O(1)\).

Put \(T=mL e^{v/2}\) in (3). The probability that
\(m z_m(h_j-h_i)>v\) is \(O((m+1)e^{-v/2})\) by the mean
span and Markov's inequality on both parts. Integrating its
minimum with 1 gives
\[
                    \mathbb E Z(h)=O(m\log(2m)).
\]
This step uses the whole set of relations between primes.
Charging the worst possible singular factor to every block
would not give this constant error at fixed \(m\).

## 3. Counting everything the observer sees

Let \(A\) be the level \(B\) start label and \(p_0\bmod W\).
Divide (2) by \(N\), take minus the logarithm of the atom
probability and average. We obtain
\[
 H(h,A)\ge(m-1)\log L+\log(2^B W)-O_{\delta,S,C}(m\log(2m)).
                                                               \tag{4}
\]
No uniform lower bound for the number of primes in a named
chamber is used here.

A nonnegative integer with mean \(\mu\) has entropy at most
\(\log(e(1+\mu))\) by comparison with a geometric law.
Thus the \(m-1-r\) nontrivial visible offsets cost at most
\((m-1-r)(\log L+O(\log(2m)))\).
Given these offsets and the start residue, all visible
residues are determined. Count the start label and visible labels
**jointly**. They arise by translating the same one-dimensional
phase, so their common refinement has at most \(m2^{B+1}\)
pieces by counting all cuts on the whole circle. Thus the cost
of \(A\) and all visible marks together is at most
\(\log(2^B W)+O(\log(2m))\). Each hidden label and residue
costs at most \(K\log2+\log W+\log 2\).

For the signs, after fixing the visible offsets, regard the
\(r\) holes as real variables. On each existing convex region
all current entries are affine up to the common translation
at row zero. At the next row at most \(m\) hyperplanes cut
each region into at most \(\sum_{i=0}^r 2^i\binom mi\)
sign patterns including equalities. This follows inductively
by adding a hyperplane and counting both the split regions
and new faces on its trace. Identical or empty cuts reduce
the count. Indeed the recursion for the maximum number is bounded
by the old count plus twice the maximum count on a space of one
smaller dimension. The displayed sum is at most
\((m/r)^r(1+2r/m)^m\le(e^2m/r)^r\), by weighting the \(i\)-th
summand by \((r/m)^i\). Over all rows the log of the number of
sign records is \(O(rm\log(2m/r))\). This absorbs \(O(m\log(2m))\)
since \(r\log(2m/r)\gg\log(2m)\). Since \(A\) is part of \(Y\),
\(H(h_F\mid Y)=H(h,Y)-H(Y)\ge H(h,A)-H(Y)\).
Subtracting the displayed costs and using nonnegativity
proves the lower bound of (1).

## 4. When the extra information really recovers the integers

Fix the observed start and hidden labels and residues. Two
possible offsets for the same hole that differ by \(d>0\)
satisfy
\[
                  W\mid d,\qquad \|\alpha d\|\le2^{1-K}.
\]
Indeed the hidden phases differ by at most \(2^{-K}\) and
the unknown starts by at most \(2^{-B}\) on the circle.

For fixed \(W\) it suffices that \(\|\alpha d\|\ge1/(3d)\),
by the quadratic norm of \(d\alpha\) minus its nearest integer.
For growing \(W\) and any fixed \(\xi>0\),
\[
       \|\alpha d\|\gg_{S,\xi} d^{-1-\xi}
                             \prod_{q\in S} q^{v_q(d)} .
                                                               \tag{5}
\]
This is the two-dimensional
[S-adic Subspace Theorem, Theorem 1.1](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf).
Use \((d,b)\) with \(b\) nearest to \(\alpha d\), real forms
\(x,\alpha x-y\) and finite-place forms \(x,y\).
If (5) failed with constant 1 for infinitely many \(d\), the
product would be at most \(d^{-\xi}\). Divide the vector by
its gcd before applying the theorem. The product cannot increase,
since the product of the absolute values of an integer over
these places is at least one, and the norm cannot increase.
This is impossible on finitely many rational lines since
\(b/d\) tends to \(\alpha\).
Allowing a constant absorbs the finitely many exceptions.

The spacing of possible offsets is therefore at least
\(s=c_{S,\xi}(W2^K)^{1/(1+\xi)}\), and at least \(2^K/6\)
in the elementary fixed-modulus argument. Number the possible
nonnegative offsets in increasing order, starting at index zero.
The true index is at most \(h_j/s\). Its entropy, hence also its
entropy conditional on \(Y\), is at most
\(\log(e(1+O(mL/s)))\). This proves the upper bound of (1) by
taking \(\xi\) sufficiently small compared with \(\eta\).
In fact, if \(W2^K\ge L^{1+\epsilon}\), one can choose \(\xi\)
so that \(s\ge L^{1+c(\epsilon)}\) for large \(X\). With
probability \(1-O(mL/s)\) the entire span is less than \(s\)
and all holes have index zero. One can enumerate using only the
phase difference intervals and the residues.

### Quantitative list bound

For \(0<t\le rD\), any rule using \(Y\) to name at most
\(\exp(rD-t)\) possible vectors has success probability
\[
 \ll m^3 e^{-t/(4m)}
       +\exp\{-t/2+O_{\delta,S,C}(rm\log(2m/r))\}.              \tag{6}
\]
This uses no Diophantine approximation theorem. Discard spans
larger than \(mL e^{t/(4m)}\) by Markov's inequality. Discard
\(Z(h)>t/4\) by the pair tail following (3), since one pair
would have \(m z_m>t/(2m)\). These exceptions give the first
term. For each remaining joint atom \((h,A)\), apply (2)
divided by \(N\), with collision cost at most \(t/4\) in
the log. The count of visible offset vectors is at most
\((1+mL e^{t/(4m)})^{m-1-r}\), costing at most another \(t/4\)
beyond \((m-1-r)\log L+O(m\log(2m))\) in the log.
Multiply by the counts of phase and residue labels and signs
from §3, and by the list length. Each combination fixes an
atom \((h,A)\), possibly an impossible one. Since \(t>0\)
implies \(D=\log L-\log(2^K W)>0\), cancellation gives the
second term. Taking \(t=\epsilon rU/2\) proves the assertion
in §1. Independent randomization can be conditioned on first.

## 5. Which Gilbreath heights retain that uncertainty?

With the signs given, every positive-depth cell is an integer
linear form in the offsets. Assign either direction at a tie,
using a fixed convention throughout. Reduction modulo two gives
the [Rule 90](https://mathworld.wolfram.com/Rule90.html) stencil
on the staggered lattice
\[
             M_{(a,j),s}=\binom{a}{s-j}\pmod2
\]
with zero entries out of range. Thus a bank of cells whose
restriction to the hidden columns has rank \(r\) modulo two
determines every missing offset given \(Y\). An odd minor is
nonzero over the rationals. Conversely \(Y,h_F\) determine
all these heights. Their conditional entropy is **exactly**
\(H(h_F\mid Y)\), and a list for them gives a list for the
holes of no larger size. This also works after dividing the
positive-depth cells by two. Rank over the rationals suffices
when available. Modular rank loss alone does not prove that
the integer map is singular.

Three consequences distinguish signs, parities and heights.

1. At \(m=2^b\), the apex sees every single hole, since
   \((1+x)^{m-1}=\sum_{j=0}^{m-1}x^j\) over \(\mathbb F_2\).
   This gives the formula in the introduction even with all other
   relative positions revealed. For arbitrary \(m\) the last
   position still has coefficient of magnitude one.
2. For \(r\) final holes the last \(r\) cells of **any** positive
   row \(a\le m-r\) give a triangular minor with diagonal one.
   Even a run of \(r\) exact heights from \(\{0,d\}\), with
   \(d\) chosen after seeing the block, is unlikely in this
   regime. For example if \(r\ge2\), \(W\) is fixed and
   \(K=0\), truncate the span at \(L^{5/4}\) at cost
   \(O(m L^{-1/4})\). There are at most \(2^r(1+L^{5/4})\)
   such vectors, covered by the list bound with
   \(\epsilon=1/2\) when \(m\log(2m/r)=o(U)\).
3. At width five the middle apex coefficient can vanish even
   when every comparison is strict. There are genuine prime
   examples with this cancellation in §7. In the other direction
   the strictly increasing gap list \(2,4,8,16\) has ordinary
   positive forward differences throughout, so the middle
   coefficient at depth four is 6. Both reduce to zero modulo
   two. The latter control is an integer example.

There is a complementary [long-block uniqueness theorem](gilbreath-rough-affine-obstruction.md#rigidity-from-just-the-signed-second-row).
At sufficiently large widths on the scale of the prime ceiling,
even the signed second row up to scale determines all the primes.
Here the blocks are short and the observations withhold that
row's exact relative magnitudes. The two regimes answer different
questions.

The depth range here is smaller than in some fixed-palette
sieves. The distinction is conditioning on both sides, all
signs and actual phase marks, and allowing an arbitrary decoder.
For comparison see the [fixed-depth joint entropy result](weil_gilbreath_actual_fixed_depth_joint_shannon_renyi_entropy_20261214.md)
and the [growing empirical entropy result](cauchy_gilbreath_actual_prime_shallow_row_empirical_entropy_floor_20261214.md).

## The same information law for the named star bits

Now replace every chamber by just its string of carry parities
\[
       b_i(p)=\lfloor\alpha-2^i E(p)\rfloor\bmod2,\quad 1\le i\le k
\]
using \(k=B\) at the start and \(k=K\) elsewhere. Denote the
new record by \(Y'\). For each successive triple, orient the
three arcs from a named root to three named leaves according to
the three bits, keeping leaf arcs fixed. Keep any final one or
two bits separately. This [rooted \(K_4\) encoding](zeckendorf-ferrers-typical-chambers-and-gilbreath-color-transfer.md)
is invertible. The alternate floor convention reverses the bits
off the cuts, leaving the same named changes. Unlabelled graph
isomorphism classes need not recover them.

**PROVED.** The entropy estimate (1) and list bound (6) still hold
with \(Y'\), with an extra \(O_\delta(r+1)\) allowed in the upper
entropy bound. In particular, the leading entropy threshold survives
this loss of phase information. The exact high-resolution decoding
claim in §1 was for full chambers.

Indeed at level \(k\) let \(c_w\) be the number of chambers with
parity word \(w\). The [parity geometry](nemenyi-ferrers-carry-parity-growing-sieve-rule90-tiling.md)
gives phase length \(2^{-k}\) for each word. Equivalently, on the
phase circle the two inverse branches of doubling distinguished by
the first bit each scale length by one half. Iterating proves the
claim. We have \(\sum_w c_w=2^{k+1}-1\) and \(c_w\le k+2\)
since each inverse branch introduces at most one new cut in an
injective composition, followed by the cut opening the circle.

Apply the one-offset proof of (2) with no residue condition to
the union of these \(c_w\) arcs. Its main term is \(O_\delta(X2^{-k}/L)\)
and its error is \(O_\delta((k+2)X^{\delta/2}L)\), negligible
since \(2^k\le X^{1-\delta}\). At **any fixed index** within
the random prime block a prime occurs at most once. Consequently
\[
 \Pr(w)\ll_\delta 2^{-k},\qquad
 \mathbb E c_w\ll_\delta 1,\qquad
 H(\text{chamber}\mid w)\le \mathbb E\log c_w=O_\delta(1).
\]
The last bound uses the average multiplicity of the fragments,
even though a single word can have many. To repeat the spaced
index upper bound, supply full chambers only at the anchor and
the holes, at cost \(O_\delta(r+1)\). No visible nonanchor
chambers are needed there. The entropy lower bound and list
estimate pass directly to the coarser record. This proves the
claim. The binary difference across **carry levels** here is
separate from the binary difference across **prime positions**
used by the Pascal minor in §5.

## 6. What remains for Gilbreath

The [consecutive rough construction](euler-gilbreath-rough-adjacency-in-every-carry-chamber.md)
can realize every fixed shape up to a common odd dilation.
Here neither dilation nor a model for replacement primes enters.
A full-rank minor preserves the actual missing positions,
while the signs themselves cost few bits compared with these
positions for slowly growing blocks. This explains exactly what
an integer side condition can add to the marks.

The deterministic criterion of [Chase, Hunter and Tao, Theorem 1.6](https://arxiv.org/pdf/2607.08712#page=7)
involves long zero runs and two-valued runs as well as a bound on
the input sizes. The present estimate concerns the fraction of
starting indices. It cannot exclude a single exceptional run,
control every depth in that criterion or evaluate the left edge
from 2. The conjecture remains **OPEN**.


## 7. Finite checks and two different middle positions

Run the [checker](../04-computation/experiments/gilbreath_relative_prime_information.py)
with standard Python 3.10 or later.

    python3 -B 04-computation/experiments/gilbreath_relative_prime_information.py
    python3 -OB 04-computation/experiments/gilbreath_relative_prime_information.py

**FINITE-EXACT.** Enumerate the 70,435 primes in
\([10^6,2\cdot10^6]\) by Eratosthenes. Use every contained block
of four primes, hide \(h_2\), take \(W=4,\ B=K\), and group by
the entire record \(Y\). A record is ambiguous if at least two
different hidden offsets occur. Counts are of distinct records,
not of starting positions.

| \(K\) | records | ambiguous | largest number of offsets |
|---:|---:|---:|---:|
| 0 | 8,028 | 2,203 | 6 |
| 1 | 32,643 | 1,311 | 4 |
| 2 | 44,571 | 521 | 3 |
| 4 | 60,555 | 17 | 2 |
| 11 | 70,285 | 0 | 1 |

Here the largest span is 184. The elementary separation bound
already guarantees uniqueness at depth 11, while at depth 10
its sufficient span cutoff \(2^{10}/6\) falls short of 184.

At \(K=B=1\) these two four-prime blocks have identical records
and no ties.

| first prime | gap list | \(h_2\) | apex |
|---:|---|---:|---:|
| 1,000,723 | 40, 14, 16 | 54 | 24 |
| 1,013,431 | 40, 6, 24 | 46 | 16 |

The visible offsets are \(0,40,70\). The common signed formula
for the apex has slope one in \(h_2\). At width five, these
two blocks again have identical records within their pair and
no ties, but the slope is zero.

| first prime | gap list | \(h_2\) | apex |
|---:|---|---:|---:|
| 1,192,039 | 30, 4, 24, 2 | 34 | 4 |
| 1,283,479 | 30, 12, 16, 2 | 42 | 4 |

The checker computes chamber labels with integer square roots,
verifies the signed coefficient against Pascal parity through
width ten on the first 100 odd-prime starts, and checks the
orthogonality calculation over one product of three small primes.

On these same 70,435 primes the checker sees all \(2^K\) parity
words and all \(2^{K+1}-1\) chambers at \(K=3,6,9\). In each
of these three finite cases the largest observed number of
chambers belonging to one word is three. No uniform bound
of three is used.
