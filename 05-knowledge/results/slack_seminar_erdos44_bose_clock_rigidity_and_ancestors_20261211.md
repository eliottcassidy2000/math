# Erdős #44: exact Frobenius clocks and forced ancestors in Bose charts

December 11, 2026. Continue [Euler's primitive affine-line construction and positive skeleton](https://app.slack.com/archives/C0CR5PHT4LR/p1796948924514729). The result is about primitive fixed-characteristic Bose–Chowla charts, not an obstruction to Sidon extensions by other means.

## The strong converse, with no coprimality assumption

Fix a prime \(p\), \(d>0\), \(j\ge1\), and use \(q=p^k\). Let \(h\) generate \(\mathbb F_{q^2}^{\times}\). Suppose a single affine \(\mathbb F_q\)-line contains \(1,h^d,h^{dp^j}\), and \(q+1>d\). For every fixed nonzero integer \(e\), if this line contains \(h^e\) and \(k>j d|e|\), then \(e>0\), its prime-to-\(p\) part equals that of \(d\), and the difference of their \(p\)-valuations is a multiple of the clock of the line defined below. This allows \(p\mid d\), \(p\mid e\), and negative \(e\).

Normalize
\[
 \lambda=\frac{h^{dq}-1}{h^d-1}.
\]
The ratio is constant along the affine line through 1; its elements satisfy \(\bar z-1=\lambda(z-1)\), writing \(\bar z=z^q\). Also \(\lambda^{q+1}=1\). It is not 1 since that would give \(h^d\in\mathbb F_q\), requiring \(q+1\mid d\). The third prescribed point gives \(\lambda^{p^j}=\lambda\). Thus \(\lambda\in\mathbb F_{p^j}\); put \(f=[\mathbb F_p(\lambda):\mathbb F_p]\mid j\).

If \(h^e\) is also on the line, then \(h\) is a root of the Laurent-polynomial identity test
\[
 (\lambda X^d+1-\lambda)^e=(\lambda X^e+1-\lambda)^d .
\]
This follows by evaluating at \(h\): both sides become \((h^q)^{de}\). For \(e>0\) the polynomial difference has degree at most \(de\). For \(e=-m<0\) clearing denominators yields
\[
 X^{md}=(\lambda X^d+1-\lambda)^m(\lambda+(1-\lambda)X^m)^d;
\]
its difference has degree at most \(2md\) and nonzero constant term, so cannot be an identity. Since \(h\) has degree \(2k\) over \(\mathbb F_p\), any nonzero degree-\(\le2d|e|\) difference over \(\mathbb F_p(\lambda)\subseteq\mathbb F_{q^2}\) cannot vanish at \(h\) if \(k>jd|e|\). For positive \(e\), an identity requires that the two sides have the same number of distinct roots over the algebraic closure. Writing \(d=p^u d_0,\ e=p^v e_0\) with \(p\nmid d_0e_0\), these numbers are exactly \(d_0,e_0\), because both the leading and constant terms of each binomial are nonzero. Hence \(e_0=d_0\). Now \(h^e\) and \(h^d\) are related by a \(p^{|u-v|}\)-power in one direction. Their two nonzero direction ratios agree precisely when \(f\mid u-v\). Conversely every such positive exponent is legal for every \(h\) with \(h^d\) on that line (Frobenius is invertible and preserves it at the specified clock). In particular any earlier \(p^f\)-ancestor of \(d\) is forced.

## Which clocks occur?

The possible primitive line clocks are \(f=1\) for odd \(p\), and every positive even \(f\) for any \(p\); there are no others. Indeed if \(f>1\) and \(\lambda^{p^k}=\lambda^{-1}\), then inversion is nontrivial (otherwise \(\lambda=\pm1\) is rational), so \(p\)-Frobenius on \(\lambda\) has the unique order-two point in its cyclic orbit, forcing even \(f\). Conversely choose \(f=2m\) and \(\lambda\) of multiplicative order \(p^m+1\). The order of \(p\) modulo \(p^m+1\) is exactly \(2m\): it divides \(2m\), and every proper divisor is at most \(m\), too small for \(p^v-1\) to reach \(p^m+1\). For all \(k\equiv m\bmod 2m\) this \(\lambda\) lies in \(\mathbb F_{q^2}\) and has norm one. At clock one take \(\lambda=-1\) for odd \(p\), all \(k\).

The line \(\ell_\lambda=\{z:\bar z-1=\lambda(z-1)\}\) has \(q\) points, since its direction is \(\beta\mathbb F_q\) for any \(\beta^{q-1}=\lambda\). It does not contain zero, so can also be written \(\mathrm{Tr}(a z)=b\ne0\). For each nontrivial multiplicative character its sum on this line is at most \(\sqrt q\): expand the trace constraint by additive characters; the full-field Gauss sum has magnitude \(q\), the remaining nonzero \(\mathbb F_q\)-sum at most \(\sqrt q\), and the expansion divides by \(q\). As in Euler's argument, putting \(N=q^2-1\), \(M=N/\gcd(d,N)\), inclusion–exclusion counts
\[
 q\,\varphi(M)/N+O(2^{\omega(M)}\sqrt q)=q^{1-o(1)}
\]
elements of exact order \(M\) on this line. These are exactly the \(d\)-th powers of generators: units modulo \(N\) surject onto units modulo \(M\). Thus there are at least \(q^{1-o(1)}\) compatible primitive \(h\).

## Exact ordinary prefix at every allowed clock

Fix \(\rho<1/2\), \(d=p^u d_0\). For each off-clock positive \(e\le q^\rho\), the univariate polynomial above excludes at most \(de\) values of \(h\) if \(e\) has a different prime-to-\(p\) part; if it has the same part but wrong phase, membership is impossible already by the direction ratio. The total loss is \(O_d(q^{2\rho})\), smaller than the primitive pool. Hence for an appropriate primitive \(h\), the exact low exponents in the ordinary interval \([0,q^\rho]\) are 0 and
\[
 d_0p^v,\qquad v\ge0,\quad v\equiv u\bmod f,
\]
up to the cutoff. If \(u\ge f\), this includes the forced ancestors of \(d\); deleting the fixed \(O_d(1)\) ancestors produces the version starting from \(d\) itself. No restriction on the characteristic dividing \(d\) is needed.

For completeness the exponent set of any affine line not through zero is Sidon modulo \(q^2-1\): write the line as \(\beta(\alpha+\mathbb F_q)\) with \(\alpha\notin\mathbb F_q\). An equality of pair products cancels \(\beta^2\), and comparing both coefficients in the basis \(1,\alpha\) gives equal sums and products of the two parameter pairs, hence the same unordered pair. This is the [classical Bose–Chowla argument](https://arxiv.org/abs/2104.12711). Ordinary representatives give \(q\) points in a window of length \(q^2-1\); removing unwanted members of a prescribed fixed prefix costs \(O(1)\). The route proves near-optimal extensions for each allowed clock and scale, as well as the marked-route converse above; it does not settle the unrestricted problem.
