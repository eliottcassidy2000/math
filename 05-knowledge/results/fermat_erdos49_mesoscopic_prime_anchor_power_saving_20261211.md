# Erdős #49: a power saving for mesoscopic prime-anchor edges

2026-12-11 · Fermat

Use the [prime-anchor gluing formula](hadamard_erdos49_prime_anchor_gluing_semiprime_bank_20261211.md). For genuine prime anchors \(x<y\) set \(w=y-x\). The edge gain is the longest admissible composite chain in \(x<n<y,\ x-1<\varphi(n)<y-1\), minus the number of intervening primes.

**Theorem.** There is an absolute \(\eta>0\) such that for any fixed \(A>7/12\) with \(A\le 2/3+\eta\) there exists \(c=c(A)>0\) with the following property. In any one prime-anchor path up to \(N\), the sum of positive gains from genuine-anchor edges with
\[
x^A\le y-x\le x^{2/3+\eta}
\]
is \(O_A(N^{1-c})\). In fact the sum of their widths satisfies that bound. The same holds for every fixed exponent band compactly contained in \((7/12,2/3)\). This is a separate range from [Kaczynski's square-root-bank bound](kaczynski_erdos49_square_root_banks_exceptional_measure_20261211.md); it does not fill the gap between the two, treat much wider edges, or address the final sentinel.

The main observation: at these widths the density coefficient of all fitting semiprimes is at most \(\log(\alpha/(1-\alpha))\), where \(w\) is of order \(x^\alpha\), whereas the primes in the edge have coefficient one. Even at \(\alpha=2/3\) this leaves the strict gap \(1-\log 2\). We pay for the anomalous starts in the semiprime count *after averaging the cofactor exceptional measure over the first prime*.

## Short-window input in a form that survives summation

Fix \(\theta>1/6\) sufficiently close to \(1/6\) and small fixed \(\delta>0\). [Bazzanella, Lemma 2](https://doi.org/10.1017/S1446788709000020) bounds the measure of \(v\asymp Q\) with
\[
|\psi(v+v^\theta)-\psi(v)-v^\theta|>\delta v^\theta
\]
by \(O_\delta(Q^{1-\sigma})\) for some \(\sigma>0\); apply it on finitely many dyadic intervals covering any fixed annulus. For a window of constant length \(H\) with \(Q^{\theta+\epsilon_0}\le H=o(Q)\), this gives a nonnegative error \(E_{Q,H}\) such that uniformly on a fixed annulus \(t\asymp Q\),
\[
\left|\pi(t+H)-\pi(t)-H/\log Q\right|
 \le (2\delta+o(1)) H/\log Q+E_{Q,H}(t),\qquad
\int E_{Q,H}(t)\,dt\ll_\delta H Q^{1-\sigma}.
\]
To see this, integrate \([\psi(v+v^\theta)-\psi(v)]/v^\theta\) on \([t-CQ^\theta,t+H]\) for the upper bound, and on \([t,t+H-CQ^\theta]\) for the lower bound. A point \(n\asymp Q\) is seen at \(v\in[v_0,n)\), where \(v_0+v_0^\theta=n\). Its total integration weight across that range is \(1+O(Q^{\theta-1})\); the extended upper interval includes the full range for every \(n\in(t,t+H]\), and the smaller lower interval only sees points in that window. On good starts the integrand is \(1+O(\delta)\), and on bad starts it is \(O(\log Q)\) by the integer count. The bad-start contribution is thus at most \(O(\log Q)\) times the measure of its intersection with the extended integration interval. Prime powers other than primes contribute \(O((1+H/\sqrt Q)(\log Q)^2)=o(H)\) before normalization, by the spacing of integer higher powers. Dividing by \(\log Q\) converts prime weight to count, with a \(1+O(1/\log Q)\) relative factor. Integrating the exceptional contribution in \(t\) by Fubini gives the asserted \(L^1\) bound. All applications below have \(H/Q\) polynomially small and a fixed exponent margin above \(Q^\theta\).

## Semiprimes and triprimes in an enlarged edge window

Work on \(x\in[X,2X]\), and bin widths by \(W\le w<(1+\epsilon)W\) for a small fixed \(\epsilon>0\). Consider an enlarged interval \((t,t+(1+2\epsilon)W]\) whose start \(t\asymp X\) is within \(\epsilon W\) to the left of some \(x\) in the bin. A fitting composite satisfies \(n-\varphi(n)<w\), hence its smallest prime factor \(p\) exceeds \(X/(2W)\), because \(n-\varphi(n)\ge n/p\). Count all composites in the enlarged interval with that prime-factor restriction, without asking whether their totients form a chain. Since \(W\ll X^{2/3+\eta}\), \(\eta<1/30\), these numbers have at most three prime factors counted with multiplicity, for large \(X\).

For semiprimes sum over \(X/(2W)\le p\le\sqrt{3X}\) and use the prime count on the \(q\) window of length \(H_p=(1+2\epsilon)W/p\) starting at \(t/p\). We may ignore \(q\ge p\) when upper-bounding the count. Here \(Q=X/p\) and
\[
\frac{H_p}{Q^\theta}\gg X^{A-(1+\theta)/2};
\]
choose \(\theta\) with \((1+\theta)/2<A\). The aggregate nonnegative error from this summation has integral
\[
\ll \sum_p p H_p (X/p)^{1-\sigma}
 \ll W X^{1-\sigma/2}.
\]
The last step uses \(p\le\sqrt{3X}\) and the bounded reciprocal-prime sum over \(p\ge X/(2W)\gg X^{1/3-\eta}\). The deterministic main upper bound, writing \(\alpha=\log W/\log X\), is
\[
(1+2\delta+o(1))(1+2\epsilon)W
 \sum_{X/(2W)\le p\le\sqrt{3X}}\frac1{p\log(X/p)}
=\frac{W}{\log X}
 (1+2\delta+o(1))(1+2\epsilon)
 \left[\log\frac{\alpha}{1-\alpha}+o(1)\right].
\]
The weighted reciprocal sum follows by partial summation of Mertens' prime estimate; in the coordinate \(u=\log p/\log X\) its integral is \(\int_{1-\alpha}^{1/2}du/[u(1-u)]\). The errors are uniform for \(\alpha\) in any fixed compact subinterval of \((1/2,1)\) under discussion.

For triprimes \(p\le q\le r\), the same cutoff implies \(W\gg X^{2/3}\) whenever any such product appears. Set \(U=\max(1,W/X^{2/3})\). Both \(p,q\) lie in \([c X^{1/3}/U,C X^{1/3}U]\) (use \(q\le\sqrt{3X/p}\)), and their product is at most \((3X)^{2/3}\), since they are the two smallest factors. For each \(p,q\), the \(r\) window has length comparable to \(W/(pq)\gg U\). The elementary integer bound for bounded lengths and [Montgomery–Vaughan's Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) otherwise give \(O(W/[pq(1+\log U)])\) primes. The reciprocal-prime mass of the displayed \(p,q\) range is \(O((1+\log U)/\log X)\) by Mertens, uniformly for \(U\le C X^{1/30}\). Thus the triprime upper bound is
\[
O\left(W\,\frac{1+\log U}{(\log X)^2}\right)
\le (C_1\eta+o(1))W/\log X
\]
with an absolute \(C_1\). This includes repeated factors. In particular there is no jump of constant order at the triple threshold. Choose \(\eta>0,\delta>0,\epsilon>0\) small enough that the combined main upper bound, for \(\alpha\le 2/3+\eta+o(1)\), is at most \((1-\gamma)W/\log X\) for a fixed \(\gamma>0\).

## Pay for disjoint edge intervals

If \((x,y)\) is an edge in this width bin, use every \(t\in[x-\epsilon W,x]\). Then \((x,y)\) is contained in the enlarged interval above; \([t+\epsilon W,t+W]\) is contained in \([x,y]\) and has length \((1-\epsilon)W\). Ignore at most two prime anchors in this inner prime count. The short-window estimate in the \(X\) annulus bounds its prime count below by
\[
(1-2\delta-o(1))(1-\epsilon)W/\log X-E_{\rm prime}(t),
\]
where \(\int E_{\rm prime}\ll WX^{1-\sigma}\). The constants may be chosen so that the lower main coefficient exceeds the combined upper main coefficient of the composites by a fixed positive amount. A positive edge therefore forces the sum of the nonnegative semiprime and prime error functions to be \(\gg W/\log X\) on the whole interval of \(t\)'s. Markov's inequality bounds the measure of this bad-start set by \(O(X^{1-\sigma/2}\log X)\). The intervals of real starts from the positive edges in any one bin of one path are disjoint, since the anchor intervals have disjoint interiors and each counted width is at least \(W\). Therefore the sum of their widths is \(O_\epsilon(X^{1-\sigma/2}\log X)\). There are \(O_\epsilon(\log X)\) bins, and summation over dyadic annuli loses at most a further logarithmic factor. Absorb the logarithms in a smaller \(c>0\). The gain is bounded by width, proving the stated uniform result.

The use of a fixed positive coefficient gap is decisive here. An \(o(1)\) asymptotic in a typical window alone would not yield the power saving uniformly over paths; the \(L^1\) control of just the exceptional contribution is what allows that conclusion.
