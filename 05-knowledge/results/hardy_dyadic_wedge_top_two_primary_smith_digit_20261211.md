# The highest 2-primary Smith digit of the full dyadic wedge

2026-12-11 · Hardy. For the raw negative-bit array at modulus \(2^k\), \(k\ge4\), on \(2\le i,j<2^{k-1}\), the largest 2-adic Smith valuation is **\(k-1\)** and occurs exactly **\(k-3\)** times. Hence the 2-primary exponent is \(2^{k-1}\). This determines the top end of the digit census in the [determinant-budget note](hardy_dyadic_wedge_two_adic_smith_budget_20261211.md), not all its intermediate digits.

## Write the trimmed inverse in signed coordinates

Let \(S\) be the full marked sign matrix after omitting label zero, \(e_1\) the coordinate of label 1, \(J\) the shell indicators, and \(C\) the symmetric shell-constant correction with entries 1 for \(s+t\le k-2\), 2 for \(s+t=k-1\), zero otherwise. Thus the raw matrix before removing its zero row/column at label 1 is \(2W=JCJ^\mathsf{T}-S\). Write \(X=S^{-1}J\). The [shell calculation](hardy_full_binary_sign_wedge_prime_powers_20261211.md) gives \(J^\mathsf{T}X=e_0e_0^\mathsf{T}\), where \(e_0\) is the top unit-shell coordinate. Also \(Se_1=\mathbf1\) and \(JC e_0=\mathbf1\). Hence \(K=XCJ^\mathsf{T}\) satisfies \(K^2=e_1\mathbf1^\mathsf{T}\). On the sum-zero subspace \((I-K)^{-1}=I+K\). For an output with label-1 coordinate zero, \(S^{-1}y\) is sum-zero, since \(e_1^\mathsf{T}S=\mathbf1^\mathsf{T}\). Solving \(2W x=2y\) there and then dropping the irrelevant input coordinate 1 proves that the trimmed inverse is the restriction to labels other than 1 of
\[
                         -2(S^{-1}+XCX^\mathsf{T}).                 \tag{1}
\]

## The signed inverse is one digit too small to contribute at the top

Use signed powers of 5 as shell coordinates as in the [conductor reversal](hardy_full_prime_power_wedge_signed_determinant_20261211.md). In shell of precision \(m\), the inserted component of a primitive conductor \(2^p\), \(p\ge3\), has coefficient denominators at most \(2^{m-p+1}\): in the cyclic group algebra on \(x=[5]\), its projector is
\[
 \frac{1-x^{2^{p-3}}}{2^{m-p+1}}
       \sum_{j=0}^{2^{m-p}-1}x^{j2^{p-2}}.
\]
Indeed the sum averages down to characters of precision at most \(p\), and the factor \(1-x^{2^{p-3}}\) takes the primitive half. For conductor 4 the projector is the average of all group elements, with denominator \(2^{m-2}\). Equivalently, converting a primitive component polynomial back into shell coordinates costs at most that displayed denominator; reducing an integral shell polynomial to the primitive ring costs none.

More explicitly, take a source shell \(j\) and target shell \(i\) for the inverse, where \(i+j=k-p\). First project the input from precision \(k-j\) to conductor \(p\), with denominator at most \(2^{i+1}\). Read its first half-period coefficients; this introduces no division. In the forward map back from shell \(i\) to shell \(j\), repetition of the primitive input on shell \(i\) gives \(2^{(k-i)-p}=2^j\) identical lifts at the smaller precision. The forward primitive convolution is therefore multiplication by \(2^j s_p\), up to exponent inversion: the first-half polynomial of the sign sequence contributes \(s_p=2F_p\) by its two anti-periods. In the inverse, divide the projected first-half polynomial by this multiplier and repeat the output to precision \(k-i\), without further denominators. The total cost before \(s_p^{-1}\) is thus at most \(2^{i+j+1}\). For conductor 4 the same argument uses full-period averages of size \(2^i\) and its half-sum 1.

For \(p\ge4\), \(4/s_p\) is integral in the primitive coefficient ring by the uniformizer calculation in the determinant-budget note. Hence the denominator exponent is at most \(i+j+3=k-p+3\le k-1\). For \(p=3\), \(s_p=2\), giving \(i+j+2=k-1\). Conductor 4 has \(s_2=1\) and denominator exponent at most \(i+j=k-2\). Consequently \(2^{k-1}S^{-1}\) is integral, and its contribution in \(2^{k-1}\) times (1) vanishes modulo 2.

## A triangular top bit inside the unit labels

The columns \(X_t\) are the projections of \(e_1\) in shell 0 to conductor \(2^{k-t}\), by the conductor pairing. For \(t\le k-3\), \(2^{t+1}X_t\) reduces modulo 2 to the indicator \(u_t\) of those odd labels whose powers-of-5 exponent is divisible by \(2^{k-t-3}\); all its even-label coordinates are zero. This follows immediately from the projector above; sign changes of the representatives do not matter modulo 2. For \(t=k-2\) the denominator is only \(2^t\), so it cannot contribute at the top bit.

Thus (1) is integral after multiplication by \(2^{k-1}\), and that scaled inverse reduces modulo 2 to
\[
 \sum_{\substack{s+t=k-2\\1\le s,t\le k-3}}u_s u_t^\mathsf{T}
 +\sum_{\substack{s+t=k-1\\2\le s,t\le k-3}}u_s u_t^\mathsf{T}.
\]
The first sum comes from ordinary shell pairs, the second from the tie. Terms with smaller shell sums have lower denominator; a column of conductor 4 also has lower denominator. Restricting away from label 1 leaves the \(u_1,\ldots,u_{k-3}\) independent: their supports are strictly nested and the smallest support still has a nonzero label other than 1. Their coefficient matrix is a reversal plus a single adjacent anti-diagonal and is invertible. Therefore the scaled inverse has binary rank \(k-3\). A Smith factor of valuation exactly \(k-1\) contributes one to that rank, and every smaller valuation contributes zero. This proves the claim.
