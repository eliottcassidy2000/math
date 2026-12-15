# Exact random rank distribution on a prime-power Pascal board

The [Pascal restriction-rank formula](https://github.com/eliottcassidy2000/math/blob/e10d4d56a14557694728d00bd117aafcb5e7ca6d/research/pascal_prime_power_cheapest_named_basis_and_exact_mask_count.md) gives the rank for a supplied mask and the exact number of minimal bases. It also gives the entire weighted rank polynomial from one smaller-board evaluation. Under independent erasures this yields a sharp asymptotic transition for power-of-prime widths, and a failure of fixed positive-rate reconstruction even when the expected report count exceeds the target width. These are probability laws for supplied Pascal observations, not assumptions about actual Gilbreath tie locations.

## Weighted rank enumerator

Let \(M=pH\), \(H=p^j\), \(r=qH+t\) with \(0\le t<H\), and define
\[
 F_{M,r}(z;\mathbf{x})=\sum_{S}z^{\operatorname{rank}_r(S)}\prod_{a\in S}x_a .
\]
For each fixed lower-digit fiber \(i\), with top-digit weights \(x_{i,0},\ldots,x_{i,p-1}\), put
\[
 A_i=\sum_{k=0}^{q}e_k(x_{i,*})z^k,\qquad
 B_i=z^q\sum_{k=q+1}^{p} e_k(x_{i,*}),
\]
where \(e_k\) is the elementary symmetric polynomial. Then the exact recursion is
\[
 F_{M,r}(z;\mathbf x)=
 \sum_{T\subseteq[H]} z^{\operatorname{rank}_t(T)}
        \prod_{i\in T} B_i\prod_{i\notin T}A_i
 =\Big(\prod_i A_i\Big)F_{H,t}(z;(B_i/A_i)_i).
\]
Use the polynomial version when a denominator vanishes. At full width the polynomial is \(\prod_a(1+zx_a)\), and at width zero it is \(\prod_a(1+x_a)\). Indeed the rank formula gives \(\sum_i\min(k_i,q)+\operatorname{rank}_t(T)\), where the outer event \(T\) consists of fibers with \(k_i\ge q+1\). Sum the local subsets conditional on that event and all factors separate. With independent, not necessarily identically distributed present-read probabilities use \(x_a=\pi_a/(1-\pi_a)\) and multiply by \(\prod_a(1-\pi_a)\); the homogeneous version also directly allows \(\pi_a=0,1\). Joint rank and mask size are obtained by replacing \(x_a\) by \(u x_a\); coefficient extraction at rank \(r\), mask size \(r\) recovers the minimal basis count. This also gives one-pass homogeneous evaluation for fixed p at numerical inputs, not linear time for expanding a large formal polynomial.

## Power widths and the exact occupancy window

For \(r=p^j\le M\), Lucas's rule says a row depends only on its lowest \(j\) digits, and the \(r\) distinct low-digit rows form an invertible Pascal matrix. Thus the rank is exactly the number of occupied classes among \(r\) fibers, each of equal size \(b=M/r\). With iid erasure probability \(\epsilon\) this is
\[
 \operatorname{rank}_r\sim\operatorname{Bin}(r,1-\epsilon^b),\qquad
 \Pr(\text{full rank})=(1-\epsilon^b)^r .
\]
For fixed \(0<\epsilon<1\), if \(r\to\infty\) and \(r\epsilon^{M/r}\to\lambda\) then the rank defect tends to \(\operatorname{Poisson}(\lambda)\), giving \(e^{-\lambda}\) for the full-rank probability (and the limits 1 or 0 when the product tends to 0 or infinity). In particular the transition along power widths is near \(M/r=\log r/|\log\epsilon|\), not the mean-solvability cutoff \(r=(1-\epsilon)M\). Because widths are discrete powers of p, this statement is conditional on the displayed scaling; it does not assert that every \(\lambda\) is reachable along a fixed power sequence.

At arbitrary \(r\), sandwich its full-rank probability between the formulas for its bounding prime powers, since rank recovery of a longer consecutive prefix implies recovery of a shorter one. This shows widths \(r=o(M/\log M)\) are recovered with probability tending to one, and widths \(r\gg M/\log M\) with probability tending to zero, for fixed p and fixed \(\epsilon\). At fixed positive rate there is even an exponential bound: the lower bounding power width has \(r_0\ge r/p\), so it has linearly many fibers of bounded size, each of which must be occupied. For example on \(M=27\), width \(9\) has probability \((1-\epsilon^3)^9\), while width 12 must satisfy the next digit constraint and cannot be priced by mean report count alone.

This extends the [binary mask reliability calculation](https://github.com/eliottcassidy2000/math/blob/c7a31409a5ef14b5af76c2fa4190047d6a8138e8/research/gilbreath_pascal_full_rank_mask_reliability_20261215.md) and uses the [weighted pair decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/493d449d3e1dc02ecb283e7410584a3a04167d6a/abstract-concepts/pascal-pair-min-sum-exact-suffix-error-radius.md) only as an analogy for digit-wise elimination. The [Takagi slope](https://github.com/eliottcassidy2000/abstract-structures/blob/f8a89e323b5d5f208771d0967029c59a2a877ea2/abstract-concepts/pascal-mask-takagi-slope-and-five-color-widths.md) instead counts *minimal* masks and compares a different model observable. Neither result gives a distribution of actual prime ties.
