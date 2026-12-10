# Optimal 56- and 60-chart erasure banks for the ternary quadratic detector

For the rank-ten ternary Hodge detector there are 55 independent coefficients. The **minimum number of distinct projective charts** is 56 to recover after any one known erasure, and **60** after any two known erasures or any one arbitrary error. Below are explicit banks attaining both. This is a finite design result for the detector code, not a statement that arbitrary Hodge defect data can be prescribed on a surface.

The full-bank erasure threshold and [finite random sampling bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1796937344990039) answer different questions. Here very short deterministic banks meet their own adversarial thresholds.

## 1. The detector is quadratic interpolation

Put \(R=\mathbf F_3[x_1,\ldots,x_{10}]/(x_i^3)\). The top pairing identifies \(R_{18}\) with the dual of \(R_2\), of dimension 55. The detector for a projective split line \(\langle v\rangle\) pairs with \(v^2\): make \(v\) a basis variable and multiply by its square to recover the top coefficient on the remaining nine variables. The top monomial is invariant since the top action is the square of the determinant, which is one over \(\mathbf F_3\). Expansion of \(v^2\) identifies the readings with evaluations of every homogeneous quadratic in the coordinates of \(v\) (the off-diagonal coefficient factor 2 is a unit). This is the [projective detector interpretation](https://app.slack.com/archives/C0CR5PHT4LR/p1796937129863699); it lets us work directly with chart points.

Use the following 55 interpolation charts:
\[
       e_i\ (1\le i\le10),\qquad e_i+s_{ij}e_j\ (1\le i<j\le10),\quad
                          s_{ij}\in\{1,-1\}.
\]
They give all diagonals and then all off-diagonal coefficients, for any choice of signs. Suppose the extra charts are \(v_1,\ldots,v_h\), and \(C\) is their interpolation matrix on these 55 coordinates. For an extra chart \(v\) its row in \(C\) is
\[
 C_{ij}(v)=s_{ij}v_iv_j,\qquad
 C_i(v)=v_i^2-\sum_{j\ne i}s_{\min(i,j),\max(i,j)}v_iv_j .
 \tag{1}
\]
The parity-check matrix for the resulting \([55+h,55]\) evaluation code is \([-C\mid I_h]\). Recovering after any \(t\) known erasures is exactly the condition that every set of at most \(t\) parity columns is independent; one unknown error is correctable exactly when the minimum distance is at least three.

## 2. One and two erasures, at minimum size

For one erasure a bank needs at least 56 charts by dimension. Take all \(s_{ij}=+1\) and add \(v=(1,1,1,1,1,-1,-1,-1,-1,-1)\). The coordinate sum is zero. The entries \(C_{ij}\) are all nonzero and \(C_i=2v_i^2=2\), so every parity column is nonzero. The same construction with a sign vector of coordinate sum zero gives \(\binom{r+1}{2}+1\) as the exact one-erasure minimum in every ternary quadratic projective dimension with \(r\ge2\) variables.

For two erasures let \(h=n-55\) for a bank of size \(n\). Its \(n\) parity columns must be nonzero and pairwise nonproportional in \(\mathbf F_3^h\), so \(55+h\le(3^h-1)/2\). This fails for \(h\le4\). At \(h=5\) use the five extra charts given by the rows
\[
\begin{pmatrix}
0&0&1&1&1&1&1&1&1&1\\
1&1&0&0&1&2&1&2&1&1\\
1&1&1&2&0&0&1&1&1&2\\
1&2&1&1&1&2&0&0&1&2\\
1&2&1&2&1&1&1&2&0&0
\end{pmatrix}
\]
and use \(s_{ij}=-1\) at precisely the pairs
\[
\begin{gathered}
12,13,15,16,17;\quad23,24,25,27;\quad35,37,39;\quad
45,47,48,4\,10;\\
56,57,58,59,5\,10;\quad67,69 .
\end{gathered}
\]
All other signs are positive; the pair notation is by coordinate indices. Formula (1) gives 60 distinct nonzero projective parity columns; the [exact replay](../../04-computation/experiments/hodge_ternary_short_robust_chart_banks_20261210/replay.js) verifies both that claim and every interpolation relation. It also finds the dependent triple of parity columns \(1,6,26\), indexing the axis charts first, then the pair charts in lexicographic order. Thus the 60-bank has distance exactly three, correcting two known erasures or one unknown error, not three known erasures. Given one erroneous value, the syndrome is a nonzero scalar multiple of its unique parity column and supplies its position and magnitude.

The construction separates two tasks. Pair the ten variables by their common missing extra row. For two variables from different pairs, the pointwise products of their extra columns use the same three active coordinates for that pair of holes. The four products exhaust the four nonzero-sign projective patterns on those three coordinates. The ratios of columns within each pair define a matching of the four nonhole rows; the matchings are chosen so that on deleting the two holes, the two ratios are projectively independent. Products within the same pair have different missing coordinates, so all 45 off-diagonal signatures are separated. Changing an interpolation sign changes only the projective representative of an off-diagonal signature while changing the two corresponding diagonal signatures in (1). The signs above finish the diagonal separation without disturbing the 45 off-diagonal classes.

The [simplex–cuboid inversion archive](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf) suggested exploiting the systematic basis instead of choosing all charts together; [S269's center and switches](../../00-navigation/S269.md) suggested adjusting the diagonal readouts without changing the protected carriers; the [finite-support extremizer census](https://github.com/eliottcassidy2000/math/commit/95489cf68556b9b788eb7ff2d22e4177a701ebac) suggested certifying every labeled parity column rather than only a numerical rank. The complete projective Reed–Muller weight hierarchy concerns the **full** chart family and does not by itself give this short-bank design.
