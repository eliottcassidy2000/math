# A sign matrix with nearly orthogonal columns

**PROVED.** For [the integer peak test](../cassidy_peaks_20261230/INTEGER.md) the sign columns for **all squarefree labels at once** are nearly orthogonal. This gives cancellation of the signed bias between disjoint lists throughout every sufficiently long interval of rows. It also removes the loss in the raw $6.3348$ moment of the weighted comparison score. Neither bound excludes an individual peak.

## Statements

Fix an integer $j\ge1$, $j^7/16\le H\le2j^{11}$ and put
$$
 X=j^{11}/H,\qquad X_h=j^{11}/h,\qquad T=\sqrt{jH}.
$$
Use any interval $I$ of integer rows in $[H,2H)$, of cardinality $N$. For a vector $a$ supported on squarefree integers in $(X/2,2X]$ write
$$
 L_a(h)=\sum_{X_h<m\le2X_h}a_m b(jhm),\qquad
 b(k)=\operatorname{sgn}\cos(2\pi\sqrt k).
$$
The labels need not be sums of two squares. One may instead use a fixed interval of labels in $(X/2,2X]$. Put $n_I(m)=\#\{h\in I:X_h<m\le2X_h\}$, or $N$ for a fixed active label. Then
$$
 \frac1H\sum_{h\in I}L_a(h)\overline{L_c(h)}
 =\sum_m\frac{n_I(m)}{H}a_m\overline{c_m}
   +O_\epsilon(X^{-1/12+\epsilon}\|a\|_2\|c\|_2).                    \tag{1}
$$
Thus at a fixed window on a full block the Gram matrix, divided by the number of rows, differs from the identity by $O_\epsilon(X^{-1/12+\epsilon})$ in operator norm. For sparse lists there is a stronger **local** conclusion. If $|\operatorname{supp} a|,|\operatorname{supp} c|\ll\sqrt X$, the absolute error in (1) is at most
$$
 C_\epsilon X^\epsilon
 \left(\frac NH X^{-1/6}+X^{-3/8}\right)\|a\|_2\|c\|_2.              \tag{2}
$$
For the [unweighted lists](../cassidy_peaks_20261230/UNWEIGHTED.md) this proves, for every pair of distinct colors, uniformly over every interval of admissible rows,
$$
 \boxed{\quad
 \left|\sum_{h\in I} D_i(h)D_{i'}(h)\right|
 \ll_\epsilon X^{1/2+\epsilon}\big(N X^{-1/6}+H X^{-3/8}\big).
 \quad}                                                              \tag{3}
$$
Indeed at most $O(\sqrt X)$ labels are active anywhere in $I$. The windows from the two extreme rows overlap or meet and cover the union. Equation (3) is an estimate for the **signed sum**, and is independent of how the lists were chosen. For $N\ge H X^{-3/8+\eta}$ at any fixed $\eta>0$ the average is power-saving over $\sqrt X$. A run with $D_i(h)D_{i'}(h)\ge\lambda\sqrt X$ throughout, for $\lambda\ge1$, has length $O_\epsilon(HX^{-3/8+\epsilon}/\lambda)$ for large $X$.

The known [alignment mechanism](../cassidy_peaks_20261230/UNWEIGHTED.md#the-question-in-integers) therefore coexists with quantitative orthogonality. A peak only forces a common row somewhere in each of many tables. Extending its influence to (3)'s interval length, or controlling the opposite signs there, is **OPEN**.

## Phase estimates

It suffices to treat $X$ large. Since $X\le16 j^4$,
$$
  T=j^6/\sqrt X\gg X,\qquad H\gg X^{7/4},\qquad
  T\sqrt X/H\ll X^{-1/4}.
$$
For $\alpha\ne0$ put $F=T|\alpha|$. On any contiguous subinterval of $I$,
$$
 \frac1H\left|\sum_h e(\alpha\sqrt{jh})\right|\ll
 \begin{cases}
  1/F,&F\le c_0H,\\
  (N/H)\sqrt F/H+1/\sqrt F,&F>c_0H,
 \end{cases}                                                        \tag{4}
$$
where $e(x)=\exp(2\pi i x)$ and $c_0>0$ is a sufficiently small absolute constant. In the first case successive increments have monotone absolute values comparable to $F/H$ below $1/2$, so telescoping with the reciprocal of $e(\Delta)-1$ gives the claim by summation by parts. In the other case the second derivative has absolute value comparable to $F/H^2$. For clarity set $u=\sqrt F/H$. If $u$ is bounded below use the trivial estimate. Otherwise the derivative crosses $O(1+Nu^2)$ integer neighborhoods of radius $u$. Each preimage has length $O(1/u)$. On each complementary interval the same telescoping estimate costs $O(1/u)$ after discarding at most two endpoint integers. This proves (4).

For two harmonics the parameters are $\alpha=k\sqrt m-l\sqrt n$ with nonzero signed integers $k,l$. Off the diagonal $m=n$, squarefreeness makes every such $\alpha$ nonzero. At $|k|,|l|\le B$ the distinct frequencies are spaced by $\gg1/(B\sqrt X)$, by taking differences of integer squares of frequencies with equal sign. With squarefree labels each signed frequency occurs once. Consequently the first line of (4), summed in absolute value along any one row or column of the matrix indexed by $(k,m),(l,n)$, costs
$$
                       O(B\sqrt X\log(2BX)/T).                     \tag{5}
$$
This uses only the pairs in the first case. The same estimate for dyadic blocks $|k|\asymp B_1$, $|l|\asymp B_2$ uses $B=\max(B_1,B_2)$. All active-window intersections are intervals, so the bounds apply to the moving windows.

## Sparse pairs

Take $U=X^{2/3}$ and smooth the periodic sign $\operatorname{sgn}\cos(2\pi x)$ with a nonnegative smooth probability bump of radius $1/U$, obtaining $P(x)$. It has zero mean, absolute value at most 1 and Fourier coefficients
$$
                 |\widehat P(k)|\ll_A |k|^{-1}(1+|k|/U)^{-A}
                     \quad (k\ne0).
$$
The pointwise error is bounded by a smooth majorant $J(x)$ of height $O(1)$ supported within $2/U$ of the two jumps, with $|\widehat J(k)|\ll_A U^{-1}(1+|k|/U)^{-A}$ for all $k$. In these estimates frequencies above $X^2$ may be dropped at any desired inverse power of $X$ by taking $A$ large.

For a single $m$ apply (4) to $J(\sqrt{jhm})$. The normalized sum on any subinterval of $I$ is
$$
 \ll \frac N{HU}
   +\frac{\log(2U)}{UT\sqrt X}
   +\frac NH\frac{\sqrt{UT\sqrt X}}H+H^{-1/2}.
$$
Indeed the second term uses the low case in (4), the others use the mean and the high case. Since $\sqrt{UT\sqrt X}/H=\sqrt U X/j^8\ll X^{-2/3}$, the whole estimate is $O((N/H)X^{-2/3}+X^{-7/8})$. The same last two high-case costs up to logarithms apply to the product of smoothed signs on each pair of labels, by summing the absolute Fourier bounds with $F\ll (|k|+|l|)T\sqrt X$. Thus replacing the signs by $P$ in the off-diagonal sum and treating all high-case pairs costs the right side of (2) by $\|a\|_1\|c\|_1\ll X^{1/2}\|a\|_2\|c\|_2$. The exact diagonal already has the stated value.

For the low case sum by dyadic harmonics. At comparable scales $B_1,B_2$, (5) and Cauchy–Schwarz cost
$$
   \ll \frac{B\sqrt X\log X}{T}
               B_1^{-1/2} B_2^{-1/2}\|a\|_2\|c\|_2
   \ll X^{-1/2}\log X\|a\|_2\|c\|_2 .
$$
Here the harmonic coefficient vectors have norms $O(B_i^{-1/2})$ times the corresponding label norms. Noncomparable scales with ratio greater than 8 have $|\alpha|\gg B\sqrt X$, so using the $\ell^1$ bounds gives $O((BT)^{-1}\|a\|_2\|c\|_2)$ per block. Summation proves (2).

## All squarefree labels simultaneously

For (1) use $U=X^{7/12}$ instead and take low harmonics $0<|k|\le B=c_1 X^{1/4}$, where $c_1$ is small enough to put every difference of two low harmonics in the first case of (4). Replace the sign by this low part of $P$. On different frequencies (5) gives operator cost $O(X^{-1/4}\log X)$. On equal frequencies, Parseval gives $\sum_{0<|k|\le B}|\widehat P(k)|^2=1+O(1/B)$, since smoothing changes the squared norm by $O(1/U)$. Hence the low matrix satisfies (1) with better error, and maps $\ell^2$ of labels to normalized $L^2$ of rows with bounded norm.

Here is the necessary bound on the discarded harmonics. At $|k|\asymp B'\ge B$, take coefficients $c_k$ bounded by $C_A (B')^{-1}(1+B'/U)^{-A}$. The squared norm of the resulting vector of sums in $H^{-1}\sum_{h\in I}|\cdot|^2$ is
$$
 \ll_{\epsilon,A} X^\epsilon
    (1+B'/U)^{-2A}
    \frac{(1+B'\sqrt X/T)(1+B'T\sqrt X/H)}{B'}\,
                 \|a\|_2^2.                                      \tag{6}
$$
To see this, first fix the label interval. In the continuous variable $s\asymp T$, integrate the squared modulus against a smooth nonnegative majorant of the interval with argument $s/T$. After division by $T$, the absolute Fourier row sums are $O(1+B'\sqrt X/T)$ by frequency spacing and rapid decay. The squared coefficient norm is $O_A((1+B'/U)^{-2A}(B')^{-1}\|a\|_2^2)$. The corresponding derivative estimate has an extra factor $O((B')^2 X)$. Sample at $s_h=\sqrt{jh}$ with spacing $\gg T/H$. Use disjoint intervals of length $cT/H$ about the sample points. On each interval the value of $|S|^2$ at the sample is bounded by its local mean plus $2\int |SS'|$. Summing and applying Cauchy–Schwarz gives the second parenthesis in (6). For moving windows decompose each label interval into $O(\log X)$ dyadic pieces. By Cauchy–Schwarz, followed by summing the fixed-interval bounds over all possible pieces, the additional cost is $O(\log^2 X)$ since each label belongs to one interval per level.

For $B'\ge B$ the fraction in (6) is
$$
   \ll (B')^{-1}+X^{-1/2}+X^{-1/4}+ B'X^{-3/4}
   \ll X^{-1/6}(1+B'/U).
$$
Summing the square roots of (6) gives an error of $O_\epsilon(X^{-1/12+\epsilon}\|a\|_2)$. For the smoothing error use the same estimate on $J$ with the coefficients $|a_m|$. Its nonzero harmonics below $B$ have total block norm $O(\sqrt B/U)$ times $\|a\|_2$ by (6) with the additional factor $B'/U$ in the coefficient estimate for each block and logarithmic losses. Its constant term costs $O(\sqrt X/U)=O(X^{-1/12})$ times $\|a\|_2$. This proves the stated error in norm. Applying Cauchy–Schwarz to the two sums proves (1).

## The weighted score without trimming

For the original [weighted score](../cassidy_peaks_20261230/INTEGER.md#the-finite-table) $Q(j,h)$, let $p=6.3348$. Then
$$
       \boxed{\quad
       \frac1H\sum_{H\le h<2H}|Q(j,h)|^{p/2}
                  \ll_\epsilon j^\epsilon X^{-1/2}.\quad}         \tag{7}
$$
Restrict the sum to admissible rows. This improves the raw exponent $-15837/36674$ in [the integer moment argument](../cassidy_peaks_20261230/MOMENT.md). Indeed the Möbius identity there gives $|Q|\le\sum_D |T_{f[D]}|^2$ with squarefree $D$. Apply (1) for each $D$ on the coefficients $a_m=f(m)[D\mid m]$ and use $X_h^{-3/2}\ll X^{-3/2}$. Since $\sum_D\sum_{X/2<m\le2X}|f(m)|^2[D\mid m]\ll_\epsilon X^{1+\epsilon}$ by the divisor bound, the mean of $|Q|$ is $O_\epsilon(X^{-1/2+\epsilon})$. Below $\sqrt{|Q|}\le2C_0$ use this first moment. Above that threshold apply the proven $p$-moment of $(\sqrt{|Q|}-C_0)_+$ from the same argument. This proves (7).

**Boundary of the argument.** The exact diagonal above uses distinct squarefree labels. Labels $m,9m$ would have a common harmonic since $3\sqrt m=\sqrt{9m}$. The sparse conclusion requires only the support bound and disjointness after removing this obstruction. The signed covariance gives no upper bound on the sum of absolute individual biases at exceptional rows.
