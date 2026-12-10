# Exact read-before-refresh advantage for the Boolean staircase

**Proved for every integer alphabet size \(Q\ge2\).** On \([Q]^2\) let the score be the Boolean staircase \(f(i,j)={\bf1}_{i+j\le Q+1}\). At most one coordinate is refreshed with an independent uniform symbol; the attempt direction may depend on both old coordinates, and both tile marginals must be uniform. At full attempt budget the greatest covariance loss is
\[
 L_Q^*=
 \begin{cases}
   (5Q^2-5)/(24Q^2),&Q\ {\rm odd},\\
   (5Q^2-8)/(24Q^2),&Q\ {\rm even}.
 \end{cases}
\]
For reversible (equivalently unread, in this two-coordinate fresh model) policies the optimum is \((Q^2-1)/(6Q^2)\). Thus the ternary \(5/27\) versus \(4/27\) separation of the [seminar's assignment theorem](slack_seminar_ferrers_fresh_assignment_and_one_hot_tariff_20261210.md) is the first odd-size case of a persistent **exact factor \(5/4\)**. For even sizes the same factor is approached, with the gap zero at \(Q=2\). This is a finite Boolean family with many competing marks on each line, not the random Ferrers rank-deficiency process of the octave theorem.

## 1. The antisymmetric circulation and its potential

The assignment theorem permits saturation without decreasing the objective. If \(h\) is the horizontal attempt probability, \(1-h\) is the vertical probability and all row and column sums of \(h\) must equal a common value. The row-one and column-one counts are both \(r_i=Q+1-i\). The difference of the squared jump sums on a row and a column is
\[
 H_{ij}-V_{ij}=(r_i-r_j)(1-2f_{ij})=(j-i)+2W_{ij},
 \qquad W_{ij}=(i-j)f_{ij}.
\]
The additive term sums to zero against a constant-degree \(h\). The constant part of the covariance loss (everything if always refreshing vertically) is \(\sum_i r_i(Q-r_i)/Q^3=(Q^2-1)/(6Q^2)\); the gain is \(Q^{-3}\sum h_{ij}W_{ij}\).

The cost \(W\) is antisymmetric. Replacing \(h\) by the average of \(h\) and \(1-h^T\) preserves the gain and feasibility. Consequently we can insist \(h=(1+g)/2\) with \(g^T=-g,\ \sum_j g_{ij}=0,\ |g_{ij}|\le1\). For any real potential \(p\), the gain is at most
\[
                   Q^{-3}\sum_{i<j}|W_{ij}-p_i+p_j|.
\]
Equality is achieved if one can put \(g_{ij}=\operatorname{sgn}(W_{ij}-p_i+p_j)\) on each nonzero residual and fill the residual-zero edges to get zero row sums. This is the precise signed-cycle sidecar missed by a per-fiber occupancy statistic: it retains direction and the global divergence constraint.

## 2. A single fold gives both the dual and the optimizer

Put \(m=\lfloor Q/2\rfloor,\ c=m+1,\ p_i=\min(i,c)\). Separate the low indices \(i\le m\), the fold index \(c\), and the high indices \(i>c\). The only nonzero residuals are low-to-high (and their reverses). For low \(i\) and high \(j\) the residual is \(c-j<0\) on marks and \(c-i>0\) off marks. Use its sign. Complete with \(\operatorname{sgn}(j-i)\) on low--low edges and \(\operatorname{sgn}(i-j)\) on high--high. At even \(Q\) put zero on fold edges. At odd \(Q\) set low-to-fold to \(+1\) and high-to-fold to \(-1\). Fill the reverses by antisymmetry and the diagonal by zero.

For \(Q=2m\), the low row \(i\) has \(m-i\) marked and \(i-1\) unmarked high partners. Its cross-row sum \(2i-m-1\) cancels the internal sum \(m+1-2i\). The high row \(j\) has cross sum \(3m+2-2j\) and internal sum \(2j-3m-2\), so it balances too. For \(Q=2m+1\), each low row gains one marked high partner compared with even, leaving residual row sum \(-1\); each high row has cross sum \(3m+4-2j\) and internal sum \(2j-3m-3\), leaving \(+1\). The fold edges cancel these residuals and balance the fold because the two groups have the same size. This gives a feasible fresh policy, not just an abstract swap coupling.

Sum the absolute residual in a high column \(j=c+k\). For even size it is \((m-k)k+k(k+1)/2\) with \(1\le k\le m-1\); for odd size it is \((m+1-k)k+k(k-1)/2\) with \(1\le k\le m\). The sums are \(m(m^2-1)/3\) and \(m(m+1)(2m+1)/6\), respectively. Dividing by \(Q^3\) and adding the constant part proves the formulas. The reversible optimum is the constant part since saturated unread rules mix a single global horizontal rate with its vertical complement, and the two axes have the same variance. Reversibility forces unread rates along a line because that line is uniquely identified by any distinct pair it joins.

The [replay](../../04-computation/experiments/ferrers_boolean_staircase_refresh_20261210.js) verifies the exact primal and dual equality for every \(Q\) through 256. The ternary example is the complementary reflected staircase: complementing the Boolean score changes no squared jump. The continuum fold is at one half; the parity correction is an exact discrete flow through the fold, not a limiting discrepancy.
