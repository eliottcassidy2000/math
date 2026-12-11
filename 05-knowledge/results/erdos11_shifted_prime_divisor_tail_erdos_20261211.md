# Erdős #11: A shifted-prime saving in the certificate error term

**PROVED in the reusable-witness model; no pointwise claim.** The [explicit cyclotomic tail bound](erdos11_cyclotomic_order_tail_reuse_bound_erdos_20261211.md) gives useful numerical constants. For large cutoffs an independent saving comes from the sparsity of shifted primes with a divisor near the square-root scale. Combining the two counts *on each order band*, rather than counting all such bands as one, improves the error term in the [Erdős #11 finite-prefix certificate law](weil_erdos11_exponent_prefix_crt_witness_tax_20261211.md).

Write \(\delta=1-(1+\log\log 2)/\log 2\) and \(f(Y)=(\log Y)^{-\delta}(\log\log Y)^{-3/2}\) for large \(Y\). For any fixed integer \(a\ge2\), put \(d_p=\operatorname{ord}_p(a)\) for \(p\nmid a\). For every fixed \(0<s<2\),
\[
 \sum_{\substack{p>P\\p\nmid a}}\frac1{p\,d_p^{\,s}}
 \ \ll_{a,s}\ 
 \frac{f(P)^{1-s/2}}{P^{s/2}\log P}.
\tag{1}
\]
In particular with \(a=2,s=1\) the ordinary lifting tail saves a factor \((\log P)^{\delta/2}(\log\log P)^{3/4}\) over the earlier elementary asymptotic bound. The constants here are not used to change the separate certified decimal upper bound for the reusable fraction \(C\).

## Order-band counts

In the dyadic prime interval \((Y,2Y]\), let \(B_Y(D)\) count primes with \(D<d_p\le2D\). One always has
\[
 B_Y(D)\ll_a D^2/\log Y,\qquad B_Y(D)\ll Y/\log Y.
\]
For the first bound, primes of exact order \(d\) divide \(\Phi_d(a)\), whose logarithm is \(O_a(d)\) by the cyclotomic product formula. The product of the distinct primes of that order is an integer divisor of \(\Phi_d(a)\). Sum the resulting count over \(D<d\le2D\). The second is Chebyshev's estimate (or the dyadic binomial coefficient bound).

There is a third bound for \(Y^{1/3}\le D\le Y^{2/3}\):
\[
 B_Y(D)\ll \frac{Y}{\log Y}\, f(Y).
\tag{2}
\]
Indeed \(d_p\mid p-1\). Take \(x=2Y\). If \(D\le\sqrt x\), this puts a divisor of \(p-1\le x\) in \((D,2D]\). If \(D>\sqrt x\), use the complementary divisor \((p-1)/d_p\), which lies in \((Y/(3D),3Y/D]\) for all large \(Y\). Both intervals have fixed endpoint ratio, lower endpoint \(\le\sqrt x\), and endpoints of polynomial size in \(Y\). Apply [Ford, Theorem 6 and Corollary 2](https://annals.math.princeton.edu/2008/168-2/p01), with shift \(-1\). Theorem 6 bounds the shifted-prime count by the ordinary divisor-in-an-interval count divided by \(\log x\) in these fixed-ratio intervals. Corollary 2 bounds that ordinary count by \(O(Y f(Y))\). The complementary-divisor step is needed to apply the shifted-prime upper bound also above the square root.

## Weighted summation

Split orders into dyadic bands. For the middle bands, combining the exact-order count and (2) gives
\[
 \sum_{\substack{Y<p\le 2Y\\D<d_p\le2D}}\frac{1}{p\,d_p^s}
 \ll_a \frac{\min(D^{2-s},Yf(Y)D^{-s})}{Y\log Y}.
\]
The two geometric tails meet at \(D_*=\sqrt{Yf(Y)}\), which lies in the middle range for large \(Y\). Summing the minimum costs \(O_s(D_*^{2-s})\) in the numerator, with no factor for the number of bands: sum the increasing geometric progression up to \(D_*\) and the decreasing one after it. For \(D<Y^{1/3}\) the exact-order bound alone costs \(O_{a,s}(Y^{-(1+s)/3}/\log Y)\); for \(D>Y^{2/3}\) the total-prime bound costs \(O_s(Y^{-2s/3}/\log Y)\). Both are smaller in order than the asserted middle term when \(0<s<2\). This proves the estimate for one dyadic prime interval. Summing over \(Y=2^jP\) is geometric in \(Y^{-s/2}\), with the logarithmic factors nonincreasing, and proves (1).

## Certificate consequence

Use exactly the reusable-prime convention from the linked model: all lifting primes and the two specified unlifted primes are reusable; other primes can be assigned as single-use tags. Let \(C(P)\) be optimal periodic coverage through prime cutoff \(P\), \(C=\lim C(P)\), \(N_K\) the minimum number of witnesses through exponent \(K\), and \(Q_K\) the least modulus \(2\prod p^2\) of such a certificate.

Let
\[
 E_K=\frac{K}{\sqrt{\log K}\,(\log\log K)^{1+\delta/2}
                      (\log\log\log K)^{3/4}}.
\]
Then
\[
 N_K=(1-C)K+O(E_K),\qquad
 \log Q_K=2(1-C)K\log K+O(E_K\log K).
\]

Here is the truncation step to specify the quantifiers. The tail \(T(P)=\sum_{p>P,\ \rm lifting}1/(p\,d_p)\) bounds \(C-C(P)\); it also bounds excess reuse beyond one hit per outside witness by \(KT(P)\), since a period \(h\) gives at most \(1+K/h\) hits through \(K\). A bank confined to primes \(\le P\) has period \(L(P)\le\exp(O(P))\), because each period is at most \(p^2\) and \(\sum_{p\le P}\log p=O(P)\). Thus the small bank contributes at most \(KC(P)+L(P)\) hits, and an optimized choice contributes at least \(KC(P)-L(P)\). Filling the remaining holes with fresh one-use tags gives the reverse bound with overhead at most \(\pi(P)\) small witnesses. Choose \(P\) a sufficiently small constant times \(\log K\) so \(L(P)\le K^{1/2}\). Then (1) at \(s=1\) gives \(KT(P)=O(E_K)\), which dominates the finite overheads.

The least product of \(N_K\) distinct primes is at least \((N_K+1)!\). In the upper construction the tag primes may be taken among the first \(O(K)\) primes, so all have size \(O(K\log K)\), and the small-prime part costs \(O(P)\) in the logarithm. This incurs at most \(O(K\log\log K+E_K\log K)\) error, and the latter term dominates. These are approximations to certificate complexity, not to the magnitude or distribution of genuine exceptional odd integers. The original [Erdős #11](https://conjectures.io/problems/erdos11-erdos-11) remains open.
