# Removing every short direction from the native fourth correlation

Use $Q$ for the native Collatz parity map, $N=2^h$, $M=2^r$ and $K$ for its complete finite-edit kernel including $K(0,0)=1$. An ordered conserving quartet at width $h$ has both raw XOR and parity XOR zero. Give it the sign $\prod_{i=1}^4(-1)^{\operatorname{bit}_h(Q(x_i))}$ on raw canonical representatives. Let $R_{h,r}$ be the sum of those signs divided by $N^2$ over quartets whose four high raw blocks $\lfloor x_i/M\rfloor$ are pairwise distinct **and** whose four high output blocks $\lfloor Q_h(x_i)/M\rfloor$ are pairwise distinct.

**PROVED.** Fix $0<\eta<1/2$ and take $r=\lfloor(1/2-\eta)\log_2 h\rfloor$. Then for some $\delta(\eta)>0$,
$$
 E_{h+1}(Q)-E_h(Q)
  =3\sum_{0\le u<M}\sum_{s\ge0}K(u,s)^2+R_{h,r}+O_\eta(h^{-\delta(\eta)}).
$$
The sum includes every possible completed output for a short input. The error is an absolute error in a single energy increment and requires no bound on the global squared mass. Consequently, writing $S=\sum_{u,s>0}K(u,s)^2$, the $11/3$ conjecture is equivalent to $S<\infty$ and the Cesàro means of these fully separated signed correlations tending to $2/3-3S$. The earlier paired-cumulant theorem allows a larger linear frequency window, in which high input/output *pairs* are separated. This theorem resolves the strips where just one coordinate remains short. [Walsh packets and prediction](NATIVE-RESIDUAL.md) · [Three-direction lower bound supplying necessity of finiteness](NATIVE-SLOPE-KERNEL.md)

### The exact overlap estimate

Let $C_h(u,s)$ be the signed derivative coefficient from the Walsh packet, including the zero row and column. It is the difference of the two width-$(h+1)$ daughter masses above $(u,s)$ at width $h$, with the input-mask top bit fixed to zero. Its square counts signed quartets with a specified pairing, normalized by $N^2$. A direction of a conserving quartet is *short* when its ordinary raw mask or its ordinary output mask is below $M$. Thus
$$
 \left|E_{h+1}-E_h
       -3\sum_{u<M\ \mathrm{or}\ s<M}C_h(u,s)^2-R_{h,r}\right|
       \le12 M^2/N .
$$
Indeed the three pairings count each quartet as often as it has short directions, including degeneracies. When two specified directions are short, their common initial vertex has $N$ choices. Each neighbor then has at most $2M$ choices, by raw closeness or by output closeness and invertibility. The fourth vertex is forced by raw XOR. The overcount beyond one is bounded by the number of pairs of successful short directions, and there are three specified pairs. Absolute values remove their signs in this error estimate. The direction condition on the remaining quartets is exactly the two separate pairwise-distinctness conditions above.

### Short raw rows including all their late outputs

For fixed finite $u$, the width-$h$ signed row, extended by zero outside its width, differs in $\ell^1$ from the full row of $K$ by at most twice the probability that the full output edit has a set bit at position $h$ or later. Each full atom below $N$ contributes with positive sign in its own cell. The total remaining mass bounds all alias errors in absolute value. Pure atomicity holds for every finite native row by the cited Haar coalescence theorem. [Finite-mask laws](WAVELET-LIMIT.md)

For $u<M$, the two raw addresses $X$ and $X\oplus u$ differ by an ordinary integer $e$ of magnitude below $M$. At fixed $X$, varying all these masks gives different neighbors, and hence different $e$. Dropping the condition that $X+e$ lies in the chosen block gives, for every fixed $0<\theta<1$,
$$
 \sum_{u<M}\Pr(\text{full output edit extends beyond width }h)
 \le \sum_{|e|<M}\Pr(\tau(X,X+e)>h)
 \ll_\theta M^{1+\theta}/\sqrt h.
$$
Here equal arithmetic states by time $h$ imply identical parity tails. The zero-level translation estimate is uniform in the starting offset, $\Pr_{(0,e)}(\tau>h)\ll_\theta(1+|e|^\theta)/\sqrt h$. This is the explicit $Z(e)$ dependence of the zero-level excursion argument. [Uniform translation bound](AFFINE-MERGE-TIME.md#paying-for-all-excursions) Each entry of the signed row and of the atomic row has absolute value at most one. The same summed bound, up to a factor four, therefore holds for the difference of squared masses across all short raw rows and all output columns.

### A uniform bound on the inverse strip

Write $t=h-r$ and $J_r=\lceil\log_2(2\cdot3^r)\rceil$. For all $r\ge1$ and $t\ge1$,
$$
 \sum_{s<M}\sum_{M\le u<N} C_h(u,s)^2
 \ \le\ 2^r\max\left\{
  2^{-\max(0,t-2-\lfloor\log_2r\rfloor)/2},
  2^{-\lfloor(t-1)/J_r\rfloor}\right\}.
$$
In particular this whole squared mass decays like $O(2^{-c'\sqrt h})$ even for $r=\lfloor c\sqrt h\rfloor$ with $0<c<1/\sqrt{\log_2 3}$. The two-bit delay already places all *completed* native atoms with short output inside the short raw rows. This estimate also controls the unfinished reverse paths uniformly on that window.

To prove it, fix $s<M$ and condition on the two low parity words of the reverse pair. Their high parity tails agree. The two native arithmetic sections at the corresponding low raw addresses have the form $3^{g_i}z_i+b_i$ with $0\le b_i<3^{g_i}$. Thus their inverse high raw addresses are $Z,AZ+C$, with $Z$ Haar, $A=3^{g_1-g_2}$, $C=(b_1-b_2)/3^{g_2}$. If $A=1,C=0$ the high raw difference vanishes. Only the other components contribute to $u\ge M$. [Inverse affine pair construction](INVERSE-DERIVATIVES.md) · [Canonical endpoint bounds](EDIT-MASS.md)

For $A=3^j$, $0<|j|\le r$, prescribe a high raw XOR $m\bmod2^t$. In the equation $AZ+C=Z\oplus m\bmod2^t$, the independent bits $Z_i$ have coefficients $2^i(A-1+2m_i)$, since $Z\oplus m=Z+m-2(Z\mathbin{\&}m)$. Both valuations $v_2(A-1)$ and $v_2(A+1)$ are at most $d=2+\lfloor\log_2r\rfloor$. Among the first $t-d$ indices at least half have distinct coefficient valuations below $t$ after choosing one index per valuation: a valuation can come from at most two indices. Conditional on all unselected bits, each assignment to those selected has a different sum modulo $2^t$ by its first differing valuation. This proves the first bound in braces uniformly in $m,C$.

When $A=1$ and $C\ne0$, reduce $C=a/D$ with $D>1$ odd, $D\le3^r$ and $|a|<D$. Its binary expansion contains no run of $J_r$ equal bits. After removing the first $i$ bits the remaining numerator $(a-D(C\bmod2^i))/2^i$ is an integer strictly between $-D$ and $D$. Neither that numerator nor its sum with $D$ vanishes, and both have magnitude less than $2D$. A run of zeros or ones of length $J_r$ would respectively make one of them divisible by $2^{J_r}\ge2D$. In adding $C$ to $Z$, a run of zero XOR bits requires the corresponding digits of $C$ to be all zero or all one: the incoming carry is 0 or 1 and their block sum must be zero modulo the block length's power of two. Hence any feasible $m$ has at least $\lfloor(t-1)/J_r\rfloor$ ones among its first $t-1$ bits. The congruence $2(Z\mathbin{\&}m)=m-C\bmod2^t$ prescribes the independent input bit at each such marked position, giving the second bound. These component bounds also bound their probability mixture for every nonzero high mask. Since a full derivative column sums to one and $|C_h(u,s)|$ is bounded by its unsigned cell, the maximum cell times the column sum bounds the squared strip. Summing over $s$ proves the claim.

Finally choose $\theta>0$ small enough that $(1/2-\eta)(1+\theta)<1/2$. The short-row estimate, inverse-strip estimate and overlap error give the theorem. It localizes the remaining arithmetic question to quartets whose four endpoints are separated above the cutoff on both sides of the Collatz permutation.
