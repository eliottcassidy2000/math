# A stopping depth for the four Rule 30 reads

Use the single black seed and [the four-read test](RULE30-NIM-HESSIAN.md). Put $N=2^k$. The two disjoint groups of time digits $I,J$ have sizes $a,b\to\infty$. Interleaving and unused digits are allowed.

**PROVED for the actual seed.** At each step back along a characteristic compare two adjacent OR gates at two dates, averaging over one flipped digit. If the mean sign of the comparison is $h_r$, stop with probability $1-h_r^2$ at depth $r$. The probability of reaching the end without a stop tends to zero. In fact the accumulated sum of $1-|h_r|$ tends to infinity in probability. The proof uses the different times at which the two reads and the different digit choices enter the light cone.

**PROVED reduction, OPEN cancellation.** At that one random depth split the digit choices into two classes according to gate agreement. Let $m_+,m_-$ be the two means of the sign of the site comparison just west of the gates, and $d$ the pooled mean. The signed four-read statistic obeys

$$
 R_k=\mathbb E_{\rm stop}\big[d^2-m_+m_-\big]+o(1).                \tag{1}
$$

Thus a sufficient condition for cancellation is $m_+m_-\ge d^2-o(1)$ in probability at the stop. Only the positive part of the deficit needs to vanish. This would imply both nonperiodicity and balance, including the uniform Fourier conclusion of [the four-read theorem](RULE30-NIM-HESSIAN.md). The stopping theorem alone does not control the split.

## The two dates and the spatial cut

Write $x_t(y)$ for the cell at time $t$, site $y$, and take it to be zero at negative times. Choose $t$ uniformly in $[0,N)$ and a uniformly random unordered pair $i,i'\in I$ of **different** indices. For $j\in J$ set

$$
 T_j=t\oplus 2^i\oplus 2^j,\qquad T'_j=t\oplus2^{i'}\oplus2^j .
$$

All expectations over $j$ below are uniform on $J$ with the same $t,i,i'$ held fixed. For $0\le r\le N$ put

$$
 D_{rj}=(-1)^{x_{T_j-r}(-r)\oplus x_{T'_j-r}(-r)},\qquad
 d_r=\mathbb E_j D_{rj}.
$$

For $1\le r\le N$ put
$$
 G_r(T)=x_{T-r}(1-r)\vee x_{T-r}(2-r),\qquad
 H_{rj}=(-1)^{G_r(T_j)\oplus G_r(T'_j)\oplus\epsilon_{rj}},
 \qquad h_r=\mathbb E_j H_{rj},
$$
where $\epsilon_{rj}=[r=1][0\in\{T_j,T'_j\}]$. That bit inserts the seed when stepping from negative time to the origin. The update gives
$$
 D_{r-1,j}=D_{rj}H_{rj},\qquad d_N=1.                              \tag{2}
$$
Put $Z_k=\mathbb E_{t,i,i'}d_0^2$. Two independent choices of $j$ coincide with probability $1/b$. Otherwise moving the origin to the first chosen corner recovers the uniformly based four-read rectangle. Therefore
$$
 Z_k=\frac1b+(1-1/b)R_k.                                        \tag{3}
$$

In particular this argument needs no estimate on the sign of a four-point correlation at a fixed rectangle. It transports the square after one entire axis has been averaged.

## Why a stop occurs

### An edge observation for one date

At a large date $T$, start at $r_0=\lfloor T/2\rfloor$. Define the number of active gates in a window of $W$ ticks by
$$
 C_W(T)=\sum_{l=0}^{W-1}G_{r_0-l}(T)
$$
when $r_0\ge W+1$, and set it to zero otherwise. For every integer $M\ge1$,
$$
 \lim_{W\to\infty}\limsup_{k\to\infty}
     \Pr_{T<N}\{C_W(T)<M\}=0.                                  \tag{4}
$$

Here is a proof, using the settled left-edge law as in [the fixed-lag strip argument](RULE30-RETURN8.md). Write $L_s(u)=x_u(s-u)$ with zero exterior at $s<0$. Each fixed prefix eventually follows a cycle by the autonomous recurrence
$$
 L_{s+2}(u+1)=L_s(u)\oplus(L_{s+1}(u)\vee L_{s+2}(u)).
$$
Under a uniform late age the limiting prefix law is uniform on that cycle. These laws are consistent and define an invariant law on the infinite profile. It has no atoms. Otherwise the cycle lengths, whose reciprocals bound any atom's mass, would be bounded. A common period would then work for all the settled columns. Some two pairs of consecutive columns at distinct depths would repeat as temporal words. Solving the recurrence for $L_s$ propagates the repetition all the way back, copying the two exterior zeros to an adjacent pair ending at a nonnegative depth. Any such pair would force $L_0=0$ by backward propagation, whereas $L_0=1$.

Conditional on $e=T\bmod 2$, the ages $T-r_0$ run consecutively. In the limit they see that same law. At tick $l$ the two gate sites have left depths $e+2l+1,e+2l+2$. Suppose only finitely many of the gates are active. In the frame moving right one site per tick, the first two sites east of the chosen characteristic would then be zero forever from some tick onward. The update there is
$$
 v_{l+1}(q)=v_l(q)\oplus(v_l(q+1)\vee v_l(q+2)).
$$
A permanently zero site forces both sites immediately east to vanish on the same tail. Hence at that tick the entire row has finite support. The countable set of finite profiles has measure zero at every fixed tick. Taking a countable union rules out this event. Monotone convergence of the window counts proves (4). This uses no uniform settling rate in the depth.

### Turning single-date activity into comparison loss

Set $A_j=\max(T_j,T'_j)$ and $p=|T_j-T'_j|$. This lag is independent of $j$, since neither of the two changed row digits is in $J$. For fixed $W$, $p>2W+2$ with probability tending to one. In fact $p\ge2^{\max(i,i')-1}$, so a bounded lag requires both row digits in a fixed finite set.

Discard the bounded number of $j$ with $2^j\le2W+2$. The remaining $A_j$ are distinct, separated by more than $2W+2$. To see this, the later row choice is the same for all $j$ and each $A_j$ is its date with just digit $j$ flipped. Order these dates and keep the latest $\lfloor b/3\rfloor$. For large $b$ each has at least $b/2$ earlier dates within the separated set, counting all earlier dates even if they were not kept.

Take a kept date with $C_W(A_j)\ge M$. At each depth in its window,
$$
          2r\ge A_j-2W+1 .
$$
A gate at a date $T$ is blank if $T<2r-2$, by the light cone. Thus the other read in column $j$ is blank there, and both reads at every earlier separated date are blank. The seed exception cannot occur in this window. When the later gate is active, one $H_{rj}$ is negative and at least $b/2$ comparison signs are positive. Hence $1-|h_r|\ge2/b$. The windows of the kept dates are disjoint.

For each fixed $j,i,i'$, the law of $A_j$ has density at most two relative to uniform dates, since each of $T_j,T'_j$ is individually uniform. Write $\Delta=\Pr_{T<N}(C_W(T)<M)$. By Markov's inequality the chance that more than $b/12$ columns are bad is at most $24\Delta$. This bound is for all columns before selecting the latest dates. Except on that event and the small-lag event, at least $b/6$ kept columns are good for large $b$. Consequently
$$
 \Pr\left(\sum_{r=1}^N(1-|h_r|)<M/3\right)
 \le \Pr(p\le2W+2)+24\Delta .
$$
First let $k$ grow and then $W$ grow at fixed $M$. By (4), the sum tends to infinity in probability. For every fixed $0<\delta\le1$ this implies
$$
 \mathbb E\prod_{r=1}^N \big(1-\delta(1-h_r^2)\big)\longrightarrow0.        \tag{5}
$$
Indeed the product is bounded by the exponential of minus $\delta$ times the sum and lies in $[0,1]$.

### The contraction holds on one random tape at all large widths

There is a pathwise strengthening of (5). Couple the origins $t_k$ by truncating one infinite sequence of independent fair bits, low digit first. For almost every tape, (5) holds with the expectation over **only the row pair**, simultaneously for every choice of growing disjoint groups, even choices depending on that tape. This strengthening concerns contraction. The rectangle averaging in (3) still uses fixed groups independent of the origin.

Indeed $C_W(T)$ for fixed $W$ eventually depends only on finitely many low digits of $T$. Each required left prefix has a dyadic period by [THM-4047](../../../01-canon/theorems/THM-4047-rule30-left-front-affine-monodromy-clock.md), and the initial age is $\lceil T/2\rceil$. Let $C_W^*$ be the eventual value on the tape's truncations. These counts are nondecreasing in $W$, so (4) gives $C_W^*\to\infty$ almost surely. The tape also almost surely has infinitely many ones. Thus its truncations tend to infinity uniformly even after changing any two digits, since eventually at least three ones occur above each fixed threshold.

Fix such a tape and $M$. Choose $W$ with $C_W^*\ge M$ and exclude a fixed initial group of digits large enough both to determine $C_W^*$ and to ensure the required separations. For all sufficiently large $k$, every later date built by flipping only two unexcluded digits now has $C_W\ge M$. The fraction of row pairs touching an excluded digit goes to zero. In every other pair discard only the bounded number of excluded columns and run the disjoint-window count above. This proves the pathwise assertion.

## The signed cost at one stopping depth

Let $m_{r,+},m_{r,-}$ be the means of $D_{rj}$ over indices with $H_{rj}=+1,-1$ respectively, using zero for an empty class. Put $u=(1+h_r)/2$. By (2),
$$
 d_r=u m_{r,+}+(1-u)m_{r,-},\qquad
 d_{r-1}=u m_{r,+}-(1-u)m_{r,-}.
$$
Subtracting squares gives
$$
 d_{r-1}^2=d_r^2-(1-h_r^2)m_{r,+}m_{r,-}.                       \tag{6}
$$
For fixed $0<\delta\le1$, test depths $1,2,\ldots,N$ in order with independent stopping coins of probabilities $\delta(1-h_r^2)$ conditional on $t,i,i'$. Denote the first success by $S$, or set $S=\infty$ on survival. Rewriting (6) as a convex weighting of $d_r^2$ and the signed score below gives the exact finite identity
$$
 Z_k=\Pr(S=\infty)+
 \mathbb E\left[\mathbf1_{S<\infty}
       \left(d_S^2-\frac{m_{S,+}m_{S,-}}{\delta}\right)\right].          \tag{7}
$$
The score can have either sign. Empty classes never get sampled. Equations (3), (5), (7) give (1) at $\delta=1$, even conditioning on success. More generally **any fixed positive fraction** $\delta\le1$ works if
$$
          (\delta d_S^2-m_{S,+}m_{S,-})_+\longrightarrow0
          \quad\text{in probability given a stop}.                      \tag{8}
$$
Boundedness then gives $Z_k\to0$. Conversely if $R_k\ge\varepsilon>0$ along a subsequence, at every such $\delta$ for sufficiently large widths the conditional probability of a deficit at least $\delta\varepsilon/2$ is at least $\delta\varepsilon/8$, by (5), (7) and the upper bound two on the deficit. The threshold and probability here do not decrease with the width.

One can also test a determinant of the $2\times2$ table of $D,H$ signs at the stop. With cell proportions $p_{uv}$, set $e=4(p_{++}p_{--}-p_{+-}p_{-+})=\operatorname{Cov}_j(D,H)$. For a nonconstant gate
$$
 d^2-m_+m_-=\frac{2hde+e^2}{1-h^2}.
$$
This follows by substituting $d_{r-1}=h_rd_r+e$ in (6). A one-sided bound on the normalized determinant expression suffices. Small unnormalized covariance alone can hide a large effect when one class is rare. The corresponding one-site spatial method in [balance transport](../../../research/rule30-balance-transport.md) used unconditioned temporal covariances. Here the separation of the actual left edges proves (5) without a hypothesis on center changes.

**FINITE-EXACT.** From this directory run `python3 rule30_nim_gate.py`. The [checker](rule30_nim_gate.py) uses the actual seed at all widths 4 through 8, with $I$ the even and $J$ the odd positions starting at zero. For every origin and every distinct row pair it verifies the diagonal update including the seed exception and the stopped sum with exact fractions at $\delta=1$. It checks (3) against direct enumeration. At width 8 the survival probability is zero and $Z_8=31/128$. This illustrates why killing the terminal term alone does not settle the cancellation problem.
