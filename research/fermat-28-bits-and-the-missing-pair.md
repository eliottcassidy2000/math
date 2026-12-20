# The 28 low bits, the missing pair, and how far Collatz can reach

**OPEN.** For every \(n\ge33\), must one of the two fixed
Pascal masks vanish? The new results localize the event and
exclude many ways to construct it. They do not settle its existence.

## The same question in four forms

Write \(k=2^n,\ P=2^k+1\). On \(1\le y<P/2\) mark a site
\(s=1,27\) if \(y^4=sy^2,\ y^2\ne0\bmod P\), and count these
starts by \(N_s\). Use the binary union word \(F\), extended by
zero. Let \(W(t)\) count the live cells after \(t\) staggered
Rule 90 steps on the line, and write
\[
 C=\sum_y F(y)F(y+1),\qquad
 B=\begin{cases}28& n=33,\\
 n+1-\lfloor\log_2(2n-4)\rfloor& n\ge34 .
 \end{cases}
\]
The number 28 here is the precision at the boundary. Keeping 28
bits forever is a different assertion.

**PROVED.** Each of the following is equivalent to compositeness
at these indices.

1. At least one of the [original masks](fermat-fixed-square-counts.md)
   at precision \(B\) vanishes. In fact the mask at 1 alone
   vanishes, equivalently at least one of digits \(2,\dots,B-1\)
   of \(N_1\) is set, by the [growing bound](fermat-mask-at-one.md).
2. There is an adjacent pair in \(F\). Every pair is at site 1.
   The exact count is \(C=2^{\omega(P)-1}-1\).
   A [fold at the Collatz preimage of a power of two](fermat-adjacent-marks.md#exactly-one-contribution-inside-the-first-third)
   counts each pair once using only starts through
   \(\lfloor(P+2-\sqrt{2P})/3\rfloor\).
3. Bit 1 of \(W(3)\) is one. Indeed
   \(W(3)=4(N_1+N_{27})-6C\) by the
   [exact Pascal weights](fermat-adjacent-marks.md#exact-nim-weights-across-the-bands).
   A lone start emits four cells. Two adjacent starts emit just
   the two endpoints. No other starts can interfere at this time.
4. For \(M=2^{k/2}\) there is a [two-digit number](fermat-chord-pairs.md)
   \(AM+c=A^2+c^2\), \(1\le A<M,\ 0\le c<M\), with
   \((2c-1,2A-M)=1\) and \(A+c=1\bmod3\). Exactly one of the
   two exchanged leading digits qualifies per pair.
   The [two lattice counts](fermat-two-norm-masks.md) also realize
   \(N_1,N_{27}\) on the conics \(u(P-u)=v^2,3v^2\), respectively,
   with an explicit weight for repeated factors.

The first two reduce a precision problem to one quadratic correlation.
The third reads the parity of that correlation. The fourth is a
bijection retaining individual witnesses. The numeral 28 in the
[28-term lower bound](fermat-zero-product-compression.md#effective-numbers-from-the-original-records)
comes from a separate determinant estimate.

## A uniform exclusion for the entire early Collatz tree

**PROVED.** For \(n\ge5\) set \(b_4=\lfloor k/6\rfloor-1\),
\(b_2=\lfloor k/3\rfloor\). For any integer \(t\), a representation
\(h=a2^t\bmod P\) requires
\[
  \begin{array}{ll}
     |a|\ge2^{b_4} &\text{for every marked start }h\ne1,\\
     |a|\ge2^{b_2} &\text{for either member of an adjacent pair}.
  \end{array}                                                     \tag{1}
\]
Thus the full signed doubling orbit of each extra mark misses
an initial interval, unconditionally. These exponents improve
the single-block instance of the simultaneous bound.

For a pair member \(h\), \(h(h+\sigma)=0\bmod P\)
for \(\sigma=1\) or \(-1\). Reduce \(t\) modulo \(k\), absorbing
a sign into \(a\), to get \(u\in[0,k)\).
Then both integers
\[
                 a(a2^u+\sigma),\qquad
                 a(-a+\sigma2^{k-u})
\]
are multiples of \(P\). Neither vanishes, since \(h\ne0,\pm1\).
If \(|a|<2^{b_2}\) and \(u\le b_2\), the first has magnitude
at most \(2^{3b_2}+2^{b_2}<P\), since \(3\nmid k\).
If \(u>b_2\), the second is at most \(2^{2b_2}+2^{k-1}<P\).
This proves the pair bound.

For a general start reduce \(2t=jk+u\) with \(0\le u<k\)
and put \(\eta=(-1)^j,\ s\in\{1,27\}\) its site. Now both
\[
             a^2(\eta a^2 2^u-s),\qquad
             a^2(-\eta a^2-s2^{k-u})
\]
are multiples of \(P\). Equality to zero in the integers would
require \(s=1\) by the valuation at 3, and \(|a|\) a power of
two. Then \(h^2=1\) on the doubling orbit forces \(h=\pm1\),
impossible at an extra half-start. For \(|a|<2^{b_4}\) use the
first integer if \(u<k-4b_4\). Its magnitude is bounded by
\(2^{k-1}+27\cdot2^{2b_4}<P\). Otherwise the second is bounded
by \(2^{4b_4}+27\cdot2^{6b_4}<P\). This proves (1).

### Two different ways of measuring a branch

From either 1 or 27 take **any** \(i\) steps with the modular maps
\(x/2,(3x+1)/2\), with no constraint on the sequence of choices.
Then rotate the result by any signed power of two. Before that
rotation its numerator over \(2^i\) is positive and at most
\(28\cdot3^i-2^i\), by induction. Therefore an extra mark or a
pair member, respectively, is impossible throughout
\[
                         0\le i\le\lfloor 5(b_j-5)/8\rfloor
                  \qquad(j=4,2)
\]
whenever the bound is nonnegative, since \(3^5<2^8\).
For \(n=33\) the two inclusive cutoffs are **894,784,849** and
**1,789,569,703**. The argument permits all choices, including
the affine branch \(28(3/2)^i-1\) from 27.

Alternatively, allow arbitrary dyadic shifts between applications
of \(x\mapsto3x+1\), with no bound on total halvings. After \(j\)
applications the result is a sum of \(j+1\) dyadic terms with total
absolute coefficient at most \(27\cdot3^j+(3^j-1)/2\).
By the [joint block bound](fermat-nim-blocks.md) at every \(n\ge33\),
**seven** triplings still cannot reach an extra start, and
**twelve** cannot reach either member of an adjacent pair.
Use \((d,s,J)=(4,8,49)\) or \((2,13,24)\) at index 33, with
\(s\) here the number of shifts. The two checks are
\(28\cdot3^7+6<2^{49}\) and \(28\cdot3^{12}+1<2^{24}\).
Both budgets only increase at larger indices.

The ordinary integer orbit from 27 is even more restricted.
It reaches 1 after 111 unshortened steps, with maximum 9232.
Thus even arbitrary rotations of every integer on that orbit miss
all extra starts for \(n\ge33\), including after its return.
This uses no assertion about the return of general seeds.

## What a proof still has to supply

The [zero-product argument](fermat-zero-product-compression.md)
forces both members of a pair to require
\(\gg_\epsilon(n/\log(2n))^2\) blocks of up to \(2^{(1-\epsilon)n}\)
bits each, for fixed \(0<\epsilon<1\). The
[quartic extension](fermat-quartic-block-growth.md) gives a
superlinear bound for all extra marks and every distance above one.
Consequently the Rule 90 weights are explicit on a growing family
of times even with the positions of all the blocks free.
The singleton word satisfies all these weight formulas. To get
a contradiction from such a time, one needs an independent
calculation of the actual output, sensitive to the adjacent pair.

There is a second, multiplicative way of selecting times.
The [clock from 27](fermat-collatz-clock.md) and
[tripling count at 19](fermat-tripling-at-19.md) compare the cosets
of 1 and \(513=27\cdot19\) for the displacement \(x_i+1\).
At index 33 the candidate times agree modulo 4096 and differ by
4096 modulo 8192. The merged character proves this even at
composites. It supplies no forced failure of coset membership.
The displacement, the original mark \(h\), and the count \(N_s\)
are three different observables.

## Predictions and what survived

The forecasts were fixed before updating from 5611078f4a. Incoming
[Gilbreath work on the order of raw correlations](littlewood-gilbreath-pascal-toll-exact-correlation-order.md)
suggested examining which positions interact before summing them.
The transfer here is the question about correlation order. Its
answer comes from the quartic equations, with no statistical model
of primes or assumption of independent signs.

| Forecast | Outcome |
|---|---|
| An involution localizes the first discrepancy to an initial fraction | Proved for a pair or its reflected even root in the shortened first third. |
| An overlap of intervals in the near-doubling map isolates an extra event | Partial. The pair is a one-step overlap of **marked sets**. The early branches themselves are excluded by (1). |
| Six index classes distinguish the exit at 19 | The merged tripling count has six classes. The exit remains undecided. |
| A short bank of Collatz shifts detects hidden coordinates | Early direct searches miss all extra marks. The exceptional adjacent correlation does detect them. |
| A small ternary statistic at 1 can replace the counter | A filtered chord count modulo nine works. On the actual binary word an order-two correlation already works. Neither gives a cheaper enumeration of all starts. |
| A permutation defect survives the full dyadic product | The moving fold gives prescribed tests with a discrepancy conditional on compositeness. No unconditional defect was obtained. |
| A second Euclidean shape preserves the defect | Both weighted norm models and the reversible correspondence (2)–(5) in the digit note are exact. |

## FINITE-EXACT controls

Run `python3 -B 04-computation/experiments/fermat_rotated_starts.py`.
On \(F_5,\ldots,F_9\) this compares (1) with every rotation of
every extra mark using the complete known components. It checks
the two index-33 cutoffs and the seven- and twelve-tripling budgets
in integer arithmetic and follows the ordinary seeds to 1.
No large Fermat count has been evaluated here.

SHA-256 of checker and standard output, respectively

    fc9c8861dd1dbf5cd56d7c8bfd965e26ddd265e3ba19f7475ff0023cd99db9de
    8714e93e530e94482abd935014fd82f5e30f4acc3ea595d1379770aaeeb50577
