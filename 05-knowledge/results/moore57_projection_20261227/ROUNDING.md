# From a real projection to binary matchings by a uniform gap

**PROVED.** Fix any legal four-branch chart $(D,N)$ with 2,968 exterior rows as in [the projector reduction](../moore57_six_20261227/PROJECTOR.md). Let $P=I_{53}\otimes J_{56}$. For an exterior matrix $L$ set
$$
 \nu(L)=\max_x\sum_y\max(0,-L_{xy}).
$$
There is a Moore completion of this chart **if and only if** there exists a symmetric real $L$ with zero diagonal blocks, off-diagonal block row sums one, and
$$
 LN+ND+N=J,\qquad
 \|L^2+L-(56I+J-P-NN^t)\|_{\max}\le1/100,\qquad
 \nu(L)\le3/10 . \tag{1}
$$
The matrix error is the largest absolute entry. Select the largest entry in each off-diagonal block row. The selected entries exceed $0.912$ and every unselected entry is below $0.44$. This gives an **exact graph** with the original $D,N$. It need not identify the input real matrix with its rounding.

In particular if one keeps the exact rank-1,452 projection and zero diagonal blocks, the minimum possible negative mass is either **zero or strictly greater than $3/10$**, taking the infimum of an empty feasible set as infinity. The feasible projection set is compact. Section 3 gives a version with just four steps of the $3/14$ contraction. Neither version assumes integrality, a denominator bound or a group type.

## 1. Why the shared four contacts matter

The forward direction is immediate. For the converse fix an exterior row $x$. In each of its 52 other branches $j$, choose one largest entry $a_j$, positive by the block sum. Let $n_j$ be the absolute mass of its negative entries and $p_j$ the sum of all **other** positive entries. Write $u=\sum n_j\le0.30$ and $p=\sum p_j$. Thus $a_j=1+n_j-p_j$. The diagonal of (1) gives
$$
 52-0.01\le\|L_{x,*}\|^2
 \le \sum_j\big[(1+n_j)a_j+n_j^2\big]
 \le 52+2u+2u^2-p .
$$
In particular $p\le0.79<1$.

The target $(J-ND-N)_{x,*}$ consists of precisely 52 ones in each selected branch. The direct contact and the three routes through other selected branches are distinct by legality. Each chosen exterior slot contributes to four contacts. **Every target one must be hit by a chosen slot**, since otherwise the sum there is at most $p<1$. The $52\cdot4$ chosen incidences therefore hit all $52\cdot4$ ones exactly once and hit no zero.

Two different exterior slots can share at most one contact. Different slots in the same branch share none. Both facts follow from the prescribed matchings and the six pair projections. Consequently if $a_j<1$, its four deficits must be supplied by disjoint sets of unchosen positive entries, all outside $j$. If $a_j>1$, the analogous statement holds for negative entries. In either case
$$
 4(1-a_j)\le p-p_j,\qquad 4(a_j-1)\le u-n_j .
$$
Hence
$$
 5p_j\le p+4n_j,\qquad 1-p/5\le a_j\le1+u/5. \tag{2}
$$

Use the row norm once more, separating the maximum:
$$
 \begin{aligned}
 52-0.01
 &\le\sum_j(a_j^2+p_j^2+n_j^2)\\
 &=52+2(u-p)+2\sum_j\big[p_j(p_j-n_j)+n_j^2\big]\\
 &\le52+2(u-p)+2p^2/5+2u^2.
 \end{aligned}
$$
Here $p_j-n_j\le p/5$ by (2). Thus $p-p^2/5\le0.395$. The function increases up to $5/2$ and its value at $0.44$ exceeds $0.395$. This proves $p<0.44$. Now (2) gives $0.912<a_j\le1.06$. All other positive entries are at most $p$. Since $L$ is symmetric, thresholding at $1/2$ gives reciprocal permutations.

## 2. No repeated route survives rounding

Call the rounded exterior matrix $M$. We already proved $MN=J-ND-N$. For two slots $x,y$ in different exterior branches the target for $L^2+L$ is either zero or one. A rounded direct or two-step route contributes more than $0.912^2$ to $(L^2+L)_{xy}$. The total magnitude of negative contributions is at most
$$
 2(0.30)(1.06)=0.636 .
$$
Indeed a negative product charges a negative entry of one row against a positive entry of the other. If $L_{xy}<0$ the direct term can be charged inside the same bound, because the products through $x$ and $y$ vanish.

A single route therefore gives more than $0.01$, and two give more than $1.01$. By (1) no target zero has a route and no target one has two. Between two fixed exterior branches there are 52 exterior routes from each source, one direct and 51 through other exterior branches. There are exactly 52 targets equal to one, after excluding the four distinct contacts via the selected branches. Hence every one is attained. Within one branch the equation follows from the permutations. This proves the theorem.

The argument also applies to a self-adjoint operator $0\le Q\le\Pi$ on the free space of the projector reduction, with $L=R+15Q$ and the diagonal blocks imposed. The residual in (1) is $-225(Q-Q^2)$, negative semidefinite. It suffices to check just the **diagonal** errors in this case, since every off-diagonal absolute error is bounded by the geometric mean of two diagonal magnitudes. The lower bounds on row norms remain nonlinear.

## 3. The fixed term, 88 and four steps

Let $\Pi$ be the projection onto the free space $Z$ as in the [previous proof](../moore57_six_20261227/PROJECTOR.md). Extend its subprojection $Q$ by zero off $Z$. Put $H=(8I+D)^{-1}$ on all 224 slots. Then the fixed part is exactly
$$
 L=R+15Q,\qquad R=-8I+\frac{P}{8}+\frac J{88}+NHN^t . \tag{3}
$$
On contrasts this follows by cancelling $7I-D$ in $(7I-D)(8I+D)=56I-D-D^2$. On branch constants the term $NHN^t$ gives $4J/(56\cdot11)$ because equal contact means have $D$-eigenvalue 3. Restoring the prescribed action leaves $1/56-4/(56\cdot11)=1/88$. Thus the 88 is forced by the number of contacts and the negative spectral root.

Set $S=(D+D^2)/56$ and $H_j=(7I-D)\sum_{i=0}^{j-1}S^i/56$. Define $R_j$ by replacing $H$ in (3) by $H_j$, **without** centering $N$. Then $E_j=R-R_j=NHS^jN^t$. Absolute row sums of $H$ are at most $1/5$ by the geometric series for $(8I+D)^{-1}$. Its signed row sums are $1/11$. The matrix $S$ is nonnegative with row sums $3/14$. Since $N,N^t$ have row sums $4,53$, the negative and positive masses of any row of $E_j$ are at most, respectively,
$$
 e_j^\mp=106(1/5\mp1/11)(3/14)^j .
$$
In particular $e_4^-<0.025$ and $e_4^+<0.066$. This avoids multiplying a worst-entry error by 2,912.

**Four-step equivalent test.** Keep the exact projection conditions and the exact zero diagonal blocks in (3). Replace all remaining binary tests by
$$
                    \nu(R_4+15Q)\le 3/14 . \tag{4}
$$
For a completion the left side is at most $e_4^+$. Conversely (4) gives $\nu(L)\le3/14+e_4^-<0.30$. The resulting graph is read by thresholding even the truncated matrix on the off-diagonal blocks, since $0.44+e_4^-<1/2<0.912-e_4^+$. The choice of $3/14$ in (4) is convenient. Every threshold in $[e_4^+,0.30-e_4^-]$ gives the equivalence. It is the contraction **rate** that is intrinsic. It supplies no bound on $Q$ by itself.

The same test works with the positive contraction in Section 2 and diagonal error at most $1/100$. Thus the unknown on $Z$ can even range over symmetric positive contractions of trace 1,452, subject to the exact zero blocks, the row-mass inequalities and
$$
              (Q-Q^2)_{xx}\le 1/22500\quad\text{for every exterior slot }x .
$$
The converse uses the exact graph projector. It does not require the approximate point to have the same range.

## 4. The sign of a legal entry and the cost of changing it

For a binary completion, a possible exterior edge $xy$ requires disjoint contact sets $u=N^te_x,v=N^te_y$ with $u^tDv=0$. A common contact would give a triangle, and adjacent contacts would give a quadrilateral. Each of $Du,Dv$ is binary of weight 12 since two contacts of one exterior vertex cannot have a common neighbor. The identity $H=I/8-D/64+DHD/64$ gives
$$
 R_{xy}=1/88+(Du)^t H(Dv)/64 .
$$
The spectrum of $H$ is in $[1/11,1/5]$. Subtracting its interval midpoint leaves norm at most $3/55$, and $(Du)^t(Dv)\ge0$. Therefore
$$
 0<1/88-36/(55\cdot64)\le R_{xy}\le1/88+12/(5\cdot64)<1/20 .
$$
On these pairs alone the sign of the **exact binary completion's** $Q_{xy}$ is positive for edges, negative for nonedges. Thresholding at zero is not justified on an arbitrary real relaxation.

For two completions of a fixed chart, if one row changes then its two neighbor sets outside their intersection cover the same contacts and branch names. Every lost neighbor must be replaced at its four contacts and in its own branch by **five different** new neighbors. Thus at least five blocks change in that row. Equivalently the two projection rows have Euclidean distance at least $\sqrt{10}/15$. At equality the five old and five new slots meet in a $5\times5$ array of shared labels, one of each of the four contacts' branch types and the exterior class in each row and column. This is a Latin square of order five. Realizability would require simultaneous such arrays at the opposite endpoints.

The methodological comparison with Jaswal, *The Mandelbrot set is locally connected*, supplied manuscript dated 2026-12-21, Proposition 4.3 and the finite choice of disks in the proof of Proposition 5.4, concerns uniform separation versus convergence along a fixed choice. Here disjoint contact supplies give a uniform error margin and the branch labels keep the choices consistent. No complex-dynamical assertion is used or certified. The file SHA-256 is `96e28e9171933ce47965346e875ab0ab43d496b01b063132baa0a7338bdc078e`.

Run `python3 -B check_gap.py` for [exact constants and a matrix control](check_gap.out).

On the [alternating](../moore57_six_20261227/SIX.md) and [symmetric](../moore57_six_20261227/SYMMETRIC.md) charts the checker computed the four-term offset separately for all eligible unordered pairs. There are respectively 3,179,351 and 3,178,802 such pairs, with 200 and 195 distinct truncated offsets. All are in $(0,1/20)$. By the previous supply exclusions, **every** projection on either chart satisfying the diagonal-block constraints must have $\nu(L)>3/10$, and even $\nu(R_4+15Q)>3/10-e_4^-$. The same exclusion applies to the relaxed positive contractions with the stated diagonal error. The offset by itself passes the sign sanity check even on these impossible charts.
