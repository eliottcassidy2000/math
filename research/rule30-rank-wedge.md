# Binary cuts of the Rule 30 center from independent left-edge readings

**PROVED.** On a fixed binary cut of the actual seed we can choose
a different restart time for each of several low rows. The linear
parts of the restarts give independent fair signs as the high digits
vary. This holds for the one actual initial condition. The averaging
is over the high digits of time.

**CONDITIONAL.** To force divergent effective rank, it suffices that
the initial signs retain small mean squared pair correlations after
grouping high inputs by their nonlinear corrections. For the weaker
goal of excluding periodicity it suffices that just one correction
count deviate by an unbounded additive amount from its uniform
prediction along cuts with an increasing number of low digits.
Neither growth hypothesis is established here.

## A triangular change of the high digits

Let \(x_t(i)\) be the single-seed Rule 30 field, \(c_t=x_t(0)\).
Take \(S=2^h, Q=2^D, N=SQ\) and form the signed cut
\[
 A_s(u)=(-1)^{c_{N+Su+s}},\qquad 0\le s<S,\quad 0\le u<Q.
\]
Choose \(2\le R\le\min(S,D)\) distinct rows, ordered as
\(s_0,\ldots,s_{R-1}\). For row \(s_d\) make the restart
\[
                 t_d=S2^d,\qquad k_d(u)=N+Su+s_d-t_d.
\]
Time \(t_d\) depends on the row's assigned digit, and the advance
\(k_d(u)\) is nonnegative. In the following formulas write
\(t=t_d, k=k_d(u)\), and let \(j\subseteq l\) mean every one bit of
\(j\) is a one bit of \(l\).

Over \(\mathbb F_2\), split the rule into the Pascal update and
the residual bit \(m_t(i)=(1-x_t(i))x_t(i+1)\). Then
\[
\begin{aligned}
 B_d(u)&=(-1)^{\bigoplus_{j\subseteq k}x_t(-j)},\\
 C_d(u)&=(-1)^{\bigoplus_{v=0}^{k-1}
                 \bigoplus_{j\subseteq k-1-v}m_{t+v}(-j)},\\
 A_{s_d}(u)&=B_d(u)C_d(u).
\end{aligned}                                                     \tag{1}
\]
Indeed \(x_{t+1}(i)=x_t(i)\oplus x_t(i-1)\oplus m_t(i)\).
Iteration and \((1+X)^l=\prod_{b:\,l_b=1}(1+X^{2^b})\) give (1).
This is Rule 60, or Rule 90 on one parity class after a shear.
For a related three-term expansion see
[THM-3468, radial Green fold](../01-canon/theorems/THM-3468-rule30-radial-green-fold-innovation-discrepancy-and-fixed-seed-carrier-boundaries.md).

The west edge at time \(t\) is a one at \(-t\), followed farther
west by zeros. Since \(t\) is a power of two, the contribution of
\(j=t\) to \(B_d\)'s exponent is exactly digit \(h+d\) of \(k\).
All other nonzero contributions depend only on lower digits. Thus
\[
                    B_d(u)=(-1)^{u_d\oplus 1\oplus
                                     f_d(u_0,\ldots,u_{d-1})}.     \tag{2}
\]
In fact subtracting \(t\) flips digit \(h+d\), while \(N\) is a
multiple of \(2t\). Consequently \((B_0,\ldots,B_{R-1})\) is a
bijection of \(u\bmod 2^R\) onto all sign vectors. It is uniform
even after any fixed choice of the unused high digits. No assumptions
on the other cells inside the spatial cone have entered this proof.

## A count test for every proposed period

For a sign vector \(y\), let \(F_y\) be the high inputs with
\(C(u)=y\), and \(n_y=|F_y|\). If the center has period \(2^a q\)
from \(T\), with \(q\) odd, then whenever \(N\ge T\) and \(h\ge a\),
\[
   q\left\lfloor\frac{2^{D-R}}q\right\rfloor\le n_y\le
   q\left\lceil\frac{2^{D-R}}q\right\rceil.                     \tag{3}
\]
Within any class \(u\bmod q\) the selected center signs are fixed.
Hence (1) and (2) prescribe exactly one value of \(u\bmod 2^R\)
for each \(y\). Coprimality gives one residue modulo \(q2^R\).
Counting in \([0,Q)\) and summing over all \(q\) classes gives (3).
In particular \(|n_y-2^{D-R}|<q\), even when the period and onset
are unknown. Divergence of this deviation along \(h\to\infty\)
would answer [Prize 1](https://rule30prize.org/).

There is a useful distinction here. If the center were constant on
the shell, then \(C\) would be perfectly uniform by (2). Even all
unconditional correlations of nonempty products of distinct \(C_d\)
would vanish. The next test keeps the grouping by \(C\).

## Rank through correlations within the groups

Use the participation ratio
\[
 r(A)=\frac{(SQ)^2}{\|AA^\top\|_F^2}.
\]
Take a family of ordered row selections in which each unordered pair
of distinct rows occurs equally often and at least once. All
\(R\)-subsets in any ordering work. Let \(E\) be the average over
selections and unordered pairs \(d<e\) within a selection of
\[
 \frac1Q\sum_{y:n_y>0}
             \frac{1}{n_y}\left(\sum_{u\in F_y} B_d(u)B_e(u)\right)^2 .
                                                                    \tag{4}
\]
The selection determines its own restarts and groups. Then
\[
                  r(A)\ge \frac{S}{1+(S-1)E}.                    \tag{5}
\]
Indeed the normalized dot product of the two center rows is the
average of the conditional correlations of \(B_d,B_e\), weighted
by \(n_y/Q\) and signed by \(y_d y_e\). Cauchy–Schwarz bounds its
square by (4). Equal coverage averages this bound over all pairs.
Adding the \(S\) diagonal contributions proves (5).

If \(S\to\infty\), then \(E=o(1)\) gives divergent effective rank,
and \(E=O(1/S)\) gives rank at least a fixed fraction of \(S\).
For a period as in (3), each group uses at most \(q\) distinct
initial sign vectors. Its normalized \(R\)-by-\(R\) second moment
has trace \(R\) and rank at most \(q\). Thus (4), after averaging
over pairs, is at least \((R/q-1)/(R-1)\) whenever \(q<R\).
A constant output gives \(E=1\), as it must. At the other extreme,
if \(R=D\) and \(C\) is a bijection, every group is a singleton
and the same value \(E=1\) results regardless of center rank.
Spare digits can therefore help when using this sufficient test.

## FINITE-EXACT check at 23 digits

Take \(h=6,D=16,R=8\). Identify the low rows with
\(\mathbb F_8^2\) using \(X^3+X+1\) and take all 72 affine lines,
ordering by increasing first coordinate except on vertical lines,
which use the second. Each pair belongs to exactly one line, checked
independently by counting. The groups have target count 256 under
perfect uniformity. Their actual counts range from 194 to 321.
The smallest odd \(q\) compatible with both extrema in (3) is 161.
This only constrains periods with onset at most \(2^{22}\) and
2-adic valuation at most six.

The rational bound (5) gives \(r(A)\ge51.420477\) out of 64,
rounding down. The direct Gram moment is 275,152,693,280. These
finite numbers do not imply a limiting bound. In particular the
large calculation recovers \(C=A B\) entrywise using the known
center bytes. It does not accelerate the computation of the center.
The [checker](../04-computation/experiments/eight_rule30_rank_wedge.py)
also verifies the independent mask formula on actual signed-site
triangles for all six power-of-two launches through 32 and advances
zero through 40. It uses integer sums and rational arithmetic.

Run after producing [the center bytes](rule30-eight-center.md#reproduction).

    python3 04-computation/experiments/eight_rule30_rank_wedge.py "$d/bits"
    python3 -O 04-computation/experiments/eight_rule30_rank_wedge.py "$d/bits"


## Separating periodic components

For any coefficient \(\theta\in\mathbb R\), throughout the shell
\(N\le X\le2N\),
\[
 \frac1N\left|\sum_{N\le n<X}(-1)^{c_n}e^{2\pi i\theta n}\right|
 \le r(A)^{-1/4}+1/Q .                                           \tag{6}
\]
On the complete high columns of the interval the phase splits into
a row factor \(e^{2\pi i\theta s}\) and a column factor
\(e^{2\pi i\theta(N+Su)}\). Their Euclidean norms are at most
\(\sqrt S,\sqrt Q\). Use
\(\|A\|_{\rm op}^4\le\|AA^\top\|_F^2\) and allow fewer than \(S\)
unpaired terms.

If (4) tends to zero along one choice of cut and row family for
**every** sufficiently large binary shell with \(S\to\infty\),
then (5) forces \(r(A)\to\infty\) and hence \(Q\to\infty\).
Summing (6) over the completed shells and the last partial shell
gives \(o(X)\) for the sum on \([0,X)\), uniformly in the frequency.
Indeed the finitely many initial shells contribute a bounded sum
and later shell lengths sum to at most \(2X\). The zero frequency
gives limiting balance. The Fourier expansion of each fixed
periodic word gives zero limiting correlation against it, ruling
out eventual periodicity as well. The decay premise is open.
