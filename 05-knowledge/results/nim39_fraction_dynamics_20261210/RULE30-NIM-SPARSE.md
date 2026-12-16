# Sparse levels can test a shrinking part of each Rule 30 cut

**PROVED sharp universal threshold.** Start with the [signed binary cut and first differing digit theorem](../../../research/rule30-rank-staircase.md). One can leave arbitrarily long gaps between levels. At each retained level one can also throw out almost all ways of differing, keeping just **two prescribed children per axis** in each prefix block. The cost is the mass of the smallest of the four chosen quadrants. Infinite total mass suffices. Finite total mass can fail even with every tested mean zero. This includes binary and Fibonacci refinements of the **same** matrix.

The matrix entries here are individual center signs. No mask transform is required. Proving the necessary cancellations on the infinite seed remains **OPEN**.

## Four reads on a sparse sequence of rectangles

Let $A$ be a sign matrix with independent probability measures on rows and columns. Define purity $P$ as the expected product of four entries on a rectangle with two independent rows and two independent columns. Equivalently it is the sum of fourth powers of singular values after multiplying entries by the square roots of their row and column masses. Its reciprocal is effective rank.

A stage starts with a rectangular grid of parent blocks, and refines each axis. In each parent choose **two distinct** row children, with conditional masses $p_0,p_1>0$, and two distinct column children, masses $q_0,q_1>0$. There may be many unchosen children. Let
$$
 \mu_s\le\min(p_0,p_1)\min(q_0,q_1)
$$
be a positive lower bound in every parent at stage $s$. Sample a parent by its original mass and independently one point in each of its four selected **axis** children, using conditional probabilities. Let $K_s$ be the mean product of the four corner signs. In particular a rare parent is weighted once. Sampling two full rows and conditioning on a prefix collision would generally give different weights.

Use successive stages with the next parent grid refining the previous child grid, allowing any intervening refinements. Write $A_h=\sum_{s\le h}\mu_s$. Then
$$
 \boxed{\displaystyle
 P\ \le\ \frac{\sum_{s\le h}\mu_s K_s}{A_h}
                  +\frac{1}{\sqrt{A_h}}+\frac{1}{A_h}.}              \tag{1}
$$
The estimate is finite and applies even to stages or children chosen after inspecting the matrix.

### Proof

First consider a single parent with purity $a$. Let $D_{ij}$ be the purity of child block $(i,j)$ using its conditional laws and set $X_{ij}=\sqrt{D_{ij}}$. Average over **all** child blocks by masses $p_iq_j$. Write $d=\mathbb E D$, $\Delta=d-a$.

Purity is convex separately in the row and column laws. For fixed columns it is the squared Frobenius norm of the average of the outer products of the weighted rows. The column version follows by transposition. Consequently $\Delta\ge0$.

In fact $\operatorname{Var}(X)\le\Delta$. For a rectangle with row classes $i,i'$ and column classes $j,j'$ its conditional mean product has absolute value at most
$$
 (D_{ij}D_{ij'}D_{i'j}D_{i'j'})^{1/4}.
$$
This follows by applying Frobenius Cauchy to the trace of the four weighted matrices cyclically multiplied, with two transposes, then to each pair of Gram matrices. Bound the right hand side by the average of the two opposite-corner products of $X$. Averaging over the independent classes gives $a\le(\mathbb EX)^2$.

Let $\bar D$ denote the unweighted mean of the four selected purities and $K$ the four-child product average in this parent. Since every selected block has mass at least $\mu_s$, the mean squared discrepancy of its four $X$ values from $\mathbb EX$ is at most $\Delta/(4\mu_s)$. Expanding the square and using $\mathbb EX\le1$ yields
$$
                       \bar D\ge a-\sqrt{\Delta/\mu_s}.             \tag{2}
$$

To retain a term of order $\mu_s$, separate an equal mixture of the two selected row laws with total mass $2\min(p_0,p_1)$, leaving the residual mass as a mixture of original children. Do likewise on the column axis. The product of the two equal mixtures has weight at least $4\mu_s$. Refining that product to the four children increases purity by at least $(\bar D-K)/4$. Indeed with independent fair choices on each axis the probability both child pairs differ is $1/4$. In each of the three remaining cases the mean is at most $\bar D$ by the four-matrix inequality and arithmetic mean. Also $K\le\bar D$. All other intermediate increases are nonnegative by separate convexity, even when a distribution was split probabilistically. The final weighted purity is still $d$. Hence
$$
                      \Delta\ge\mu_s(\bar D-K).
$$

Combine with (2) and average over parents. If $\Delta_s$ is the increase in mean purity at this stage, then $P\le K_s+\sqrt{\Delta_s/\mu_s}+\Delta_s/\mu_s$. The mean purity before each stage is at least the original $P$. The ordered refinements give $\sum_s\Delta_s\le1-P$. Multiplying by $\mu_s$, summing and applying Cauchy proves (1).

## Binary and Fibonacci levels

Use a sequence of matrices with growing dimensions. For each fixed stage suppose the numbers of children and parents are bounded and their positive masses stay bounded below. If $A_h\to\infty$, then
$$
 P_m\to0\quad\Longleftrightarrow\quad
 \liminf_{h\to\infty}\limsup_{m\to\infty}
        \frac{\sum_{s\le h}\mu_s K_s^{(m)}}{A_h}\le0.               \tag{3}
$$
Here $m$ indexes matrices and one may use limiting masses in defining $\mu_s$ when they converge for fixed stages. Apply (1) at fixed $h$, then pass to the outer limit. In the other direction each positive-mass submatrix of mass $b$ has purity at most $P_m/b^2$. Deleting rows or columns before renormalizing cannot increase the fourth power sum, by Gram matrix order. Thus the four-matrix inequality makes every fixed test tend to zero. No interchange of limits is used.

For Rule 30 take $A(x,y)=(-1)^{c_{L+x+2^k y}}$ with $0\le x<2^k$, $0\le y<2^\ell$, $L=2^{k+\ell}$. Use $k,\ell\to\infty$. Both of the following procedures test exactly this same purity.

* Split each axis into equal halves by successive digits. At stage $s\ge1$ use parent depth $2^s$. Prescribe only the all-zero and all-one continuations of length $t_s=\lceil\log_4(s+1)\rceil$ on each axis. The mass is $4^{-t_s}\ge1/(4(s+1))$.
* Alternatively split each interval recursively into proportions $\varphi^{-1},\varphi^{-2}$, rounding the first size down. Each fixed-depth law converges to these proportions as the matrix grows. These are exactly the limiting probabilities of the tiles $0$ and $10$ on a long uniform Zeckendorf word, since the first choice leaves one fewer digit and the second leaves two fewer. This counts **tiles**, skipping the forced zero. The [simplex sums](RULE30-NIM-MASKS.md) give the two completion counts. At depth $2^s$ tiles use only the all-short and all-long continuations of length $t_s=\lceil\log_{\varphi^4}(s+1)\rceil$. The limiting smallest mass is $\varphi^{-4t_s}\ge1/(\varphi^4(s+1))$. This partitions the time indices by their order, without assuming the original binary digits are independent Fibonacci digits.

In either case one may start later or move the depths arbitrarily far apart, keeping disjoint refinement bands. The [time-cut Fourier estimate](../../../research/rule30-rank-wedge.md#separating-periodic-components) sends cancellation at all sufficiently large shell widths in (3) to center balance and nonperiodicity. A subsequence with $P_m\to0$ would suffice just for nonperiodicity, since eventual periodicity bounds the number of distinct rows of all late cuts. The divergent mass condition does not supply the sign estimate.

## Sharp failure with finite mass

Take disjoint blocks of independent fair bits on each axis, with an additional private row bit after each block. Use the same two designated continuations at every parent of a stage, of lengths $t_s$ on both axes. Choose one of them as the rare row event $E_s$ and one as the rare column event $G_s$, both of mass $2^{-t_s}$. Let $b_s$ be the private row bit and use as entries the products over the available stages of
$$
                     (-1)^{[E_s]b_s[G_s]} .
$$
Earlier factors disappear from the selected rectangle because those prefixes are shared. At stage $s$ exactly one corner uses the private bit, which is still fair. Later factors are independent. Thus every tested $K_s$ is **exactly zero**.

For an unrestricted rectangle the factor has mean $1-8u_s(1-u_s)v_s(1-v_s)$ where $u_s=2^{-t_s-1}$ and $v_s=2^{-t_s}$. Indeed its sign is negative only when both row indicators and both column indicators differ. These means are at least $1/2$ and multiply. If $\sum_s4^{-t_s}<\infty$, their infinite product is positive. The example works on actual binary time cuts of an abstract word by filling each disjoint leading-one shell with the indicated matrix. No claim of Rule 30 realizability is made.

For Fibonacci proportions take the all-long events on both axes and one extra independent tile on the row axis. Even without a fair private bit the stage's chosen product can be made negative by simply omitting that extra bit and using $(-1)^{[E_s][G_s]}$. Its selected mean is minus the product of the later unrestricted means. Its unrestricted purity stays positive if $\sum_s\varphi^{-4t_s}<\infty$. These limiting examples can be implemented on rounded intervals by taking the number of completed stages to grow sufficiently slowly. For each finite depth there are finitely many conditional laws, all converging to the product laws, so choose successive size thresholds giving error at most the reciprocal of the depth in every displayed mean. This is sharpness for a universal implication over sign matrices.

The concurrent [Fibonacci test on padded intervals](../../../research/rule30-rank-fibonacci.md) keeps the actual free decisions of a Zeckendorf expansion. Its one-step test uses both children. Formula (1) also applies to those padded matrices because its proof needs only entries of absolute value at most one. In particular take the two specified length-$t_s$ continuations among all the descendants at a free decision. Their fixed-depth masses tend to the golden proportions above. Keep the original padding factor when translating purity back to the unpadded time cut.
