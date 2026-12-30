# Eighty separated pairs and a unique integer at every pair

**PROVED reduction at every fixed even order $p=2q\ge8$.** The signed near-zero sum can be tested on configurations with one positive and one negative label in each of $q$ widely separated intervals. All $p$ square classes are independent. At the original order $160$ this replaces a $160$-label sum by a signed sum in which *any* of eighty chosen integer coordinates is forced by the other $159$. The required cancellation in the sum after reconstruction remains **OPEN**.

Write $e(u)=\exp(2\pi i u)$ and take the [band notation](../cassidy_same_shells_20261229/BANDS.md). In particular
$$
 a_m=\phi(m/M)r_2(m)m^{-3/4},\quad S(t)=\sum_m a_m e(t\sqrt m),\quad
 Y_p(R,M)=\sqrt M\int w(t/R)|S(t)|^p\,dt.
$$
Fix $0<\eta<1$, and let $M\le R^{1-\eta}$ be dyadic. This includes the entire unresolved range at order $160$ on choosing $\eta=2\delta_0/77$, with $0<\delta_0<\delta$. Constants can depend on $p,\eta$ and the smooth weights.

## The signed statistic

Choose an integer $K=\lceil\exp(\sqrt{\log R})\rceil$. Start with $[M/2,2M]$ of scale $M$. If $M<K^4$, take this root as a terminal node and put $Z_p(R,M)=0$. Otherwise, for a node of scale $H>M^{3/4}$ split its weights by a smooth partition of unity
$$
                  \sum_{b\in\mathbb Z}\psi(m/L-b)=1,\qquad L=H/K,
$$
where $\psi$ is fixed, nonnegative and supported in $(-1,1)$. For example, divide a bump strictly positive on $[-2/3,2/3]$ by the sum of its integer translates. Each child has scale $L$, multiplying all inherited weights by its factor. Keep only children whose support meets the parent. Stop at scale $\le M^{3/4}$. There are $O(\sqrt{\log R})$ levels and $O(K)$ children per node.

At **every** split take all unordered sets of $q$ children whose indices $b$ differ pairwise by at least three. For each such set, in increasing order, take two labels $m_i,n_i$ from each child. Write $a_{i,m}$ for the inherited child weights, and put
$$
 d_i=m_i-n_i,\qquad
 \Lambda=\sum_{i=1}^q(\sqrt{n_i+d_i}-\sqrt{n_i}).
$$
Keep exactly the tuples satisfying
$$
 \begin{aligned}
  &|d_i|> M^{3/2}/L &&(1\le i\le q),\\
  &|\Lambda|\le R^{-1+\eta/2},\\
  &\text{no nonempty subset of the labels has square product.}
 \end{aligned}                                                       \tag{1}
$$
Define $Z_p(R,M)$ by summing
$$
       R\sqrt M\,\Re\widehat w(-R\Lambda)
                          \prod_{i=1}^q a_{i,m_i}a_{i,n_i}            \tag{2}
$$
over the retained tuples and all specified children and splits. Use the negative Fourier sign. Across children every label separation is at least $L$. Within a child the diameter is at most $2L$, so only splits with $L>M^{3/4}/\sqrt2$ can contribute. In particular the separation within a pair is always greater than $\sqrt M$ for large $R$. The previous [arbitrary forbidden pairs](../cassidy_same_shells_20261229/SQUARES.md) bound at order $160$ permitted a separation $M^{79/160}$.

For **any** subcollection of the indicated dyadic bands, suppress $M$ to indicate the sum over that subcollection. With a fixed smooth wider weight $w_*$ supported in $(1/4,4)$ and sufficiently large on $[1/3,7/2]$, write $Y_p^*$ for the same statistic as $Y_p$ with $w_*$.
For every $\epsilon>0$,
$$
 \boxed{\quad
 Y_p(R)\ll_{p,\epsilon}R^\epsilon(R+[Z_p(R)]_+),\qquad
 |Z_p(R)|\ll_{p,\epsilon}R^\epsilon(R+Y_p^*(R)).
 \quad}                                                            \tag{3}
$$
Thus the reduction preserves power exponents above one. The arbitrarily small power loss matters for an *exact* endpoint. An estimate with any fixed spare exponent under $1+2\delta$ suffices in the forward direction. For the full dyadic-band bound the wider weight is harmless on summing a fixed number of neighboring radius blocks, since $M\le R^{1-\eta}$. Under Hardy the right side in (3) is $O_{p,\epsilon}(R^{1+\epsilon})$ with adjusted losses.

## Recovery of an omitted integer

Choose any $i$ and retain all $d_j$ and all $n_j$ except $n_i$. Put
$$
             s=-\sum_{j\ne i}(\sqrt{n_j+d_j}-\sqrt{n_j}).
$$
On any surviving tuple $s$ has the sign of $d_i$, $|s|\asymp |d_i|/\sqrt M$ and
$$
           n_i=\operatorname{nearest\ integer}
                   \left(\frac{(d_i-s^2)^2}{4s^2}\right).           \tag{4}
$$
Indeed $x\mapsto\sqrt{x+d_i}-\sqrt{x}$ has derivative in absolute value comparable to $|d_i|M^{-3/2}>1/L$ up to a fixed constant on the allowed range, and the same estimate holds on enlarging the squared-radius interval to $[M/4,4M]$. The exact real root is the argument in (4), since squaring gives $d_i=2s\sqrt x+s^2$. Its distance to $n_i$ is
$$
             O(M^{3/2}|d_i|^{-1}R^{-1+\eta/2})
                        =O(LR^{-1+\eta/2})=o(1).
$$
This follows also by differentiating the inverse near the given value. The reconstruction must still be tested against all the conditions and support constraints. A choice with $s=0$ is impossible. Each choice of omitted index gives an equivalent test. The other $q-1$ integers are still summed.

## Why only separated children are needed

For complex child sums $z_b$ put
$$
       B=\sum_{b_1<\cdots<b_q,\ b_{i+1}-b_i\ge3}\prod_i|z_{b_i}|^2.
$$
Then
$$
      \left|\sum_b z_b\right|^{2q}
          \le C_q\sum_b |z_b|^{2q}+C_q K^{2q}B .                    \tag{5}
$$
Choose the largest remaining modulus, delete its index and all indices within two, then repeat. If fewer than $q$ choices occur, at most $5(q-1)$ terms contribute. Otherwise the first $q-1$ deletions cost at most $5(q-1)\max|z_b|$ in absolute sum. The remainder costs at most $O(K)$ times the $q$-th selected modulus, whose $2q$-th power is bounded by $B$.

For each node $I$ let $S_I$ denote its weighted band. Let $A$ be the sum over all nodes and chosen bands of $\int |S_I|^p\,d\mu$, where $d\mu=\sqrt M w(t/R)\,dt$. Let $P$ be the sum of $\int B\,d\mu$ at all splits with child values $z_b=S_b(t)$. Since each split has at most $2K+3$ children, the sum of node scales is at most $M(2+3/K)^j=MR^{o(1)}$ at level $j$. On terminal nodes of scale $L\le M^{3/4}$ or at a terminal root with $M<K^4$, the absolute value bound is $O_\epsilon(R^\epsilon)$ and by frequency spacing the second moment is $O_\epsilon(R^{1+\epsilon}L/M)$. For the latter, integrate the expanded square and use rapid Fourier decay since the spacing is $\gg M^{-1/2}$. Therefore terminal nodes cost $O_{p,\epsilon}(R^{1+\epsilon})$. Iterating (5) costs at most the depth times $C_q$ to the power of the depth and **one** factor $K^{2q}$. The reverse bound follows by weighted arithmetic-geometric mean on each product. Thus
$$
              Y_p\le A\ll R^\epsilon(R+P),\qquad P\ll R^\epsilon A.   \tag{6}
$$

To see $A\ll R^\epsilon Y_p^*+O(1)$, fix one band and one noninitial level. In the positive frequency variable $\xi$ each node is a multiplier
$$
             \chi(\xi/\sqrt M)\prod_{j}\psi(\xi^2/L_j-b_j),
$$
with $\chi$ smooth, supported in $(1/2,2)$ and one on $[1/\sqrt2,\sqrt2]$. At the last scale $L$ it has support of length $O(L/\sqrt M)$ and derivatives of order $a$ bounded by $C_a(\sqrt M/L)^a$. This follows by the product rule and the geometric sum of $1/L_j$, since each undifferentiated factor is at most one. The convolution kernels are bounded by
$C_j(L/\sqrt M)(1+L|t|/\sqrt M)^{-j}$ for any $j$. In particular their integrals in absolute value are uniformly bounded by $C$. Replacing the input $S$ by its restriction to $[R/3,7R/2]$ costs an arbitrarily small inverse power of $R$ on the support of $w(t/R)$. Here all noninitial scales satisfy $L>M^{3/4}/K$, and so $L/\sqrt M\ge1/K$.

For this level, the sum of the squared multipliers at each frequency is bounded by one, since their nonnegative products before $\chi$ sum to at most one and $0\le\chi\le1$. For input $f$ and outputs $T_I f$, Plancherel gives $\sum_I\|T_I f\|_2^2\le\|f\|_2^2$. In the distribution function above $v>0$ drop the part $|f|\le v/(2C)$ at a cost of halving $v$. Thus
$$
         \sum_I |\{t:|T_I f(t)|>v\}|\le
                  4v^{-2}\int_{|f|>v/(2C)} |f|^2.
$$
Integrating against $p v^{p-1}$ gives $\sum_I\|T_I f\|_p^p\ll_p\|f\|_p^p$ for $p>2$. The number of levels and bands costs at most $R^{o(1)}$, proving the stated bound for $A$.

## Deleting short differences while retaining the signs

For a child $I$ of scale $L$ put $D=M^{3/2}/L$ and $a'_m=a_{I,m}$. Its short-difference sum is
$$
 Q_I(t)=\sum_{|m-n|\le D}a'_m a'_n e(t(\sqrt m-\sqrt n)).
$$
There are $O(L)$ indices and each coefficient is $O_\epsilon(M^{-3/4}R^\epsilon)$. Therefore $\|Q_I\|_\infty\ll R^\epsilon$ by the choice of $D$. For each fixed $m$, the $n$ frequencies are separated by $\gg M^{-1/2}$. Use the second moment on the inner sum, then the triangle inequality on $m$, to get
$$
        \int |Q_I|^2\,d\mu
            \ll R^{1+\epsilon}\sqrt M L^2 D M^{-3}
            = R^{1+\epsilon} L/M .
$$
Since $q\ge2$, also $\int |Q_I|^q d\mu\ll R^{1+\epsilon} L/M$. This use of signed cancellation in $Q_I$ pays for deleting all the short pairs, even when no untouched factor remains.

Now expand $\prod_i |S_{I_i}|^2$ and apply inclusion-exclusion for the forbidden short pairs and square products. In an intersection, let $j$ be the number of involved slots. For the slots in square relations use the [prescribed square-class bound](../cassidy_same_shells_20261229/SQUARES.md#the-cost-of-prescribing-one-square-class) successively. If $l\ge1$ slots occur in these relations their total absolute mass costs $O_\epsilon(R^\epsilon M^{-l/4})$. A short pair attached to such a slot can bring in at most one more slot, with cost at most $O_\epsilon(R^\epsilon)$ by counting at most $O(L)$ choices when $L\le M^{3/4}$ and $O(D)$ choices otherwise. Thus this entire group of $l'\ge l$ slots has $p/l'$-power integral
$$
          \ll R^{1+\epsilon}\sqrt M M^{-pl/(4l')}.
$$
For $p\ge8$ and $l'\le2l$ this is $O(R^{1+\epsilon}L/M)$ since $L\ge M^{3/4}/K\ge M^{1/2}$.

Other short pairs consist of disjoint whole children, so each can be retained as $Q_I$. The untouched slots sum to factors $S_I$ or their conjugates. Apply Hölder in $t$ with exponent $p$ divided by the size of each group. Then apply the same Hölder inequality to the sum over all band, node and child choices. Each child appears $O_q(K^q)$ times per split, and the scale sum bound above gives
$$
         |P-Z_p|\ll_{p,\epsilon}
                 \sum_{j=1}^p R^{j/p+\epsilon} A^{1-j/p}+O(1).       \tag{7}
$$
Here we have also truncated the surviving phases as in (1). The Fourier weight is rapidly decreasing beyond the cutoff, and all coefficients and index counts together cost only a fixed polynomial in $R$. Finally (6) and (7) give (3) by Young's inequality, taking the initial loss parameters sufficiently small depending on $p,\epsilon$.

The statistic retains the sign of the Fourier weight, including the sign changes around the positive central peak. Formula (4) shows that the remaining cancellation can be attacked through the fractional parts of a single explicitly specified real number in each chart. The restriction that this number be close to an integer by itself gives no estimate for the signed imbalance.

## An explicit quadratic phase with its zero mode removed

There is also a version with no nearest-integer discontinuity. Fix the other $q-1$ pairs and use $s$ from (4). For each allowed difference $d=d_i$ let $b_d(n)$ be the product of the two inherited weights at $n+d,n$, set to zero if the square-class test fails with the other pairs. In this paragraph drop the cutoff on $\Lambda$ in (1), at negligible total cost. Interpolate by
$$
 F_d(x)=\sum_n b_d(n)\rho(x-n),\qquad
 \rho\in C_c^\infty((-1/3,1/3)),\quad \rho(0)=1.
$$
Thus every fixed derivative of $F_d$ is $O_{j,\epsilon}(R^\epsilon M^{-3/2})$. Let $f_d(x)=\sqrt{x+d}-\sqrt x$ on the interval where $M/4<x,x+d<4M$, which contains this support for large $M$. Bounded $M$ can be handled separately, since at large $R$ the first split then gives no retained pair.

Put $B_d=R|d|/M^{3/2}$. With absolute constants $c,C>0$, the sum over the omitted integer in (2), before taking the real part and restoring the other factors, equals
$$
 \begin{aligned}
 &\sum_n b_d(n)\widehat w(-R(f_d(n)-s))\\
 &\quad=\sum_{cB_d\le -\operatorname{sgn}(d)\ell\le CB_d}
  \int \widehat w(-y)\,
   \frac{F_d(X_d(v))}{R|f_d'(X_d(v))|}
       e\!\left(-\ell\left[\frac{d^2}{4v^2}-\frac d2+\frac{v^2}4\right]\right)dy
     +O_A(R^{-A}),                                                  \tag{8}\\
 &\qquad v=s+y/R,\qquad X_d(v)=\frac{(d-v^2)^2}{4v^2}.
 \end{aligned}
$$
The integral runs over those $y$ for which $v$ belongs to the image of the indicated interval under $f_d$. The outer sum is over integers. In particular the zero mode is absent, since $B_d>R/L\gg R^\eta$.

To prove (8), periodize $F_d(x)e(tR(f_d(x)-s))$ and evaluate the Fourier series at zero, then integrate against $w(t)$. Its coefficient of index $\ell$ has phase derivative $tRf_d'(x)-\ell$. On the support of $w$, $t$ is positive and bounded above and away from zero. Outside the displayed range the derivative has modulus $\gg B_d+|\ell|$ since $f'_d$ has sign opposite to $d$. Further derivatives of $tRf_d$ of order $j\ge2$ are $O_j(B_d M^{1-j})$. Repeated integration by parts and the bounds on the derivatives of $F_d$ give arbitrary power decay after summing the discarded modes. In the remaining integrals perform the $t$ integration, then substitute $y=R(f_d(x)-s)$ to obtain (8). All other sums have fixed polynomial cost.

With $y$ and the other $79$ pairs fixed, the oscillation in (8) is quadratic in $d$. Moreover $s^2$ is irrational on the retained classes when $q\ge2$. Indeed the distinct square roots of the other labels are independent sign coordinates in their multiquadratic field. Flipping one sign preserves neither $s$ nor $-s$, by linear independence. Hence $s^2$ cannot be rational. This gives no quantitative distance from rational numbers with small denominator. Any argument using quadratic sum cancellation still has to handle the arithmetic weights $F_d(X_d(v))$ at the same quadratic locations.
