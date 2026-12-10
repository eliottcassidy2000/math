# Large relative content in k Clebsch views: Dirichlet omission weights

Take the height-first \(k\)-view Clebsch line law, \(k\ge2\), from [Euler's split-prime model](https://app.slack.com/archives/C0CR5PHT4LR/p1796926195892269). Divide the \(k\) leg contents by their common gcd and write the results as \(G_i\), \(Y=\prod_i G_i\). At a split prime the law first selects norm exponent \(n\) with mass proportional to \((n+1)^k p^{-n}\), then selects the \(k\) exponent splits independently and uniformly. Inert and ramified primes contribute no relative content.

Call a prime a type-\(j\) omission if \(n=2\), the \(j\)-th exponent split takes one of the two endpoints, and the others take the middle. Put \(Q_j\) equal to the product of type-\(j\) primes, \(Q=\prod_j Q_j\), \(L=Y/Q^{k-1}\). Conditional on \(Y>X\), as \(X\to\infty\):
- \(\log L=O_{\mathbb P}(1)\), and the omission vector \(((k-1)\log Q_j/\log Y)_j\) tends to \(\operatorname{Dirichlet}(1,\dots,1)\).
- The original content shares \((\log G_i/\log Y)_i\) tend to \(((1-D_i)/(k-1))_i\), for that same Dirichlet vector \(D\). No single view can carry strictly more than \(1/(k-1)\) of the limiting log budget. The rescaled overshoot \(Y/X\) has survival \(y^{-1/(k-1)}\), independently of \(D\).

The truncated simplex was independently identified in [Euler's concurrent proof sketch](https://app.slack.com/archives/C0CR5PHT4LR/p1796926215292229). The extra statement below identifies the complete residual law and separates it from the simplex and the overshoot.

These are limits in the prime-product ensemble, not uniform finite-box statements. For \(k=2\) this refines the two-view split into its individual omission carriers.

## Isolate the leading factors in all coordinates

Write \(\alpha=1/(k-1)\). Use multiplicative convolution on the \(k+1\) integer coordinates \((Q_1,\ldots,Q_k,L)\). The true positive measure factors as the convolution of \(k\) base measures, \(a(m)/m^2\) on each \(Q_j\), and a signed correction \(\nu\), where \(a=1*\chi_4\). The correction satisfies
\[
 \sum_{d_1,\ldots,d_k,\ell}
 |\nu(\mathbf d,\ell)|(\textstyle\prod_j d_j)^{1+\epsilon}\ell^{\alpha+\epsilon}<\infty
\]
for some \(\epsilon>0\) depending on \(k\). To see this, at a split prime mark the \(k\) possible type-\(j\) events separately. Each has mass \(2p^{-2}+O_k(p^{-3})\), cancelling the linear inverse Gaussian factor in its marked coordinate. The \(n=2\) nonleading events with nonzero relative content have \(\ell\le p^{k-2}\); their tilted mass at \(\epsilon=0\) is \(O(p^{-1-\alpha})\). For \(n\ge3\) the exponent of \(Y\) is at most \((k-1)\lfloor n/2\rfloor\), so their tilted mass is \(O_k((n+1)^k p^{-\lceil n/2\rceil})\) at \(\epsilon=0\) and remains summable in \(p,n\) for sufficiently small \(\epsilon>0\). The scalar atom differs from 1 by \(O_k(p^{-2})\), and the higher inverse-factor terms have weighted size \(O(p^{-2+2\epsilon})\). At inert primes the inverse factor begins at degree two in \(p^{-s}\), and 2 contributes only a fixed polynomial. These estimates prove the absolute moment assertion; the tilted mass of \(\nu\) at \(\epsilon=0\) is strictly positive by the convergent product of positive local factors.

## Logarithmic simplex and tail transfer

Under the base weight \(\prod_j a(m_j)/m_j^2\), put \(B=\prod_j m_j\). For fixed rectangular sets of \((\log m_j/\log T)_{j<k}\) lying inside the positive simplex \(\sum_{j<k}x_j<1\), the base mass with \(B>T\) is
\[
 \frac{c^k(\log T)^{k-1}}{T}
 \left(\operatorname{vol}(\text{rectangle})+o(1)\right),\qquad c=\pi/4.
\]
Indeed summing the last coordinate above \(T/\prod_{j<k}m_j\) yields \(c\prod_{j<k}m_j/T\) uniformly away from the simplex boundary; then \((\log T)^{-1} \sum_{T^a<m\le T^b}a(m)/m\to c(b-a)\). The total base mass is asymptotic to \(c^k(\log T)^{k-1}/((k-1)!T)\): for \(\prod_{j<k}m_j\le T\) apply the same inner estimate and cover the simplex, bounding the boundary by the harmonic mass of its shrinking strip; the omitted range \(\prod_{j<k}m_j>T\) is \(O((1+\log T)^{k-2}/T)\) by induction, starting from the one-variable tail. The last-coordinate fraction is the complement because \(\log B/\log T\to1\) on \(B>T\) by this same tail. Replacing \(T\) by \(uT\) gives independence of the Pareto overshoot and the simplex allocation.

Now convolve. For a fixed correction term \((\mathbf d,\ell)\), the base threshold for \(Y>X\) is \(T=X^\alpha /[(\prod_j d_j)\ell^\alpha]\). Shifting by fixed logarithms does not change the simplex. The upper bound \(O((1+\log T)^{k-1}/T)\) for \(T\ge1\), and the bounded total base mass for \(T<1\), dominate the normalized convolution by a constant times \(|\nu(\mathbf d,\ell)|(\prod d_j)\ell^\alpha\). This gives dominated convergence. Restricting to \(\ell>A\) gives a normalized upper bound going to zero with \(A\). For the content vector, \(\log G_i=\sum_{j\ne i}\log Q_j+\log L_i\) where \(L_i\mid L\). So the residual changes each coordinate by at most \(\log L\), which is tight. Finally replacing \(X\) by \(uX\) multiplies every limiting simplex-cell tail by \(u^{-\alpha}\), proving the overshoot claim.

## The residual has an explicit independent limit

In fact the law of \(L\) conditioned on \(Y>X\) converges to a prime product, independent of the limiting simplex and overshoot. For a split prime let \(e_p=v_p(Y)\), \(r_p=v_p(L)\) in the original local ensemble. The new local law of \(r_p\) assigns probability
\[
 \frac{\mathbb E[p^{\alpha e_p}\mathbf 1_{r_p=r}]}{\mathbb E[p^{\alpha e_p}]}
\]
to \(r\). The denominator is finite for each fixed \(p\). For \(r>0\) the summability estimate above is \(O_k(p^{-1-\alpha}+p^{-2})\); consequently the limiting residual is a finite integer almost surely and has a positive moment of some order. Proof: retain only convolution terms with the desired \(\ell\) or a given set of residual local marks. The threshold transfer weights each by \((\prod d_j)\ell^\alpha\). In each Euler factor the deconvolving Gaussian inverse at this specialization is a positive scalar independent of \(r\), so it cancels on normalization. The same limit in every simplex cell and above every \(uX\) proves independence; the absolute tilted correction upgrades finite-prime convergence to a full law.

## Separate overlap comparison: equal discriminants

In [Shannon's maximal equal-discriminant family](https://github.com/eliottcassidy2000/math/commit/fa44bb97456846f9e60e9fa74a0cc723403019a5), write \(B\) for the fair common quadratic bit of the marked factors; the marked factors are those with a unique top dyadic cyclic summand of exponent \(2^a\). The exact residue order in any marked factor reads \(B\) by the test \(v_2(f)=a\). Given \(B\) all marked residue orders are independent by the uniform fiber-product law. Thus any two disjoint nonempty marked blocks of exact residue-order observations share **exactly one bit** of mutual information, and \(m\) marked observations have total correlation \(m-1\) bits (unmarked factors add none). This is a fixed common mark, unlike the Clebsch model where the shared factors are routed to a different omitted coordinate at each split prime.


The complementary odd-primary question in [Gauss's cross-ratio example](https://github.com/eliottcassidy2000/math/commit/5b533cfb256789f235f9756db42a65fb080c458a) has an exact marked repair. In rank \(r\), choose \(r\) unramified primes with linearly independent Frobenius vectors (positive Chebotarev density at each extension of their span). For each cyclic factor choose a generator once, and record the \(r\) Frobenius exponents relative to that generator. The \(r\)-tuple is exactly the column of the corresponding character, with the choice of generator changing the entire column by one common scalar. Thus \(r\) coherent exponent readings recover the projective configuration even though an unlimited number of degree-only density readings recover just the matroid. For the four-field rank-two case with \(p=11\), one marked prime cannot suffice in general: choose one direction avoiding all four kernels in each configuration, then scale each character independently to make every recorded exponent 1. Two independent marked primes suffice and their paired exponents recover the cross-ratio.
