# Under the mod-four RH, every anchored half-gap shift breaks within linear distance

Assume RH for the single primitive character \(\chi\bmod4\), with no RH assumption for the Riemann zeta function. Write \(p_i\) for odd primes in order and \(b_i=(p_{i+1}-p_i)/2\bmod2\). There is an absolute constant \(C\) such that, for every integer \(P\ge1\), some \(i\le CP\) satisfies \(b_{i+P}\ne b_i\). This removes the log power in the [conditional polylogarithmic bound](https://github.com/eliottcassidy2000/math/commit/07baa37b3a4fc67a4e77a36c522c52d2ec6fdee2). It does not give a practical numerical cutoff or prove Gilbreath. Any first-failure tier requiring anchored dyadic parity period \(P=o(N)\) for a prefix of length \(N\) is then excluded at sufficiently late depths; in particular this applies to the known height-five timing bound.

## 1. Local spectral energy and the prime-index second moment

Let \(A(x)=\sum_{p\le x}\chi(p)\), \(S(n)=\sum_{i\le n}\chi(p_i)\) with indexing starting at one, and \(E(x)=A(x)\log x/\sqrt x\). We use two precise local facts:
\[
\int_a^{a+1}|E(e^y)|^2\,dy\ll1,\qquad
\int_a^{a+v}(E(e^y)+1)\,dy=O(1)+O(v/a)\quad(a\ge2,\ v\ge0).
\]
Only fixed \(v\) is needed below. For clarity: the second fact follows from the bounded primitive of \(e^{-y/2}\theta_\chi(e^y)+1\) and the \(O(1/y)\) partial-summation correction in the previous proof. No bounded primitive for \(E+1\) on the whole ray is required.

For the first fact, the integrated explicit formula under this RH shows that the distribution \(e^{-y/2}\Psi(e^y,\chi)\) has the zero terms \(-\sum_\rho e^{i\gamma y}/\rho\), plus a bounded remainder on \(y\ge2\). This can be read by differentiating the absolutely convergent integrated zero expansion; the trivial-zero and constant terms decay there. The square contribution converting \(\Psi\) to \(\theta_\chi\) is bounded after normalization, and the correction converting \(\theta_\chi\) to \(E\) is \(O(1/y)\). To justify local \(L^2\) for the zero series uniformly in the center \(a\), take a fixed smooth nonnegative majorant of a unit interval, translated by \(a\). Its Fourier decay, followed by summing over unit frequency bins, bounds each finite partial sum in squared norm by a constant times
\[
\sum_{k\in\mathbf Z}\left(\sum_{\gamma\in[k,k+1)}|\rho|^{-1}\right)^2 .
\]
Indeed bins at distance \(j\) have cross-weight \(O((1+|j|)^{-2})\) and the convolution with these weights is bounded on \(\ell^2\). The inner sum is \(O(\log(2+|k|)/(1+|k|))\) by the unit zero count, hence the local \(L^2\) tail tends to zero uniformly. The distributional identity identifies the resulting \(L^2\) function.

Consequently \(\int_X^{3X}|A(t)|^2dt\ll X^2/\log^2 X\). To convert to a sum over prime indices, thicken each prime \(p\in[X,2X]\) by \([p,p+H]\) with \(H=\lfloor X^{1/3}\rfloor\). On this interval \(|A(t)-A(p)|\le H+1\). Each \(t\) is covered by \(O(H/\log X)\) intervals by the (unconditional) Brun–Titchmarsh upper bound in an interval of length \(H\). Therefore
\[
\sum_{X\le p\le2X}|A(p)|^2
\ll \frac{X^2}{\log^3 X}+\frac{X}{\log X}H^2
\ll \frac{X^2}{\log^3 X}.
\]
By geometric summation and \(p_n\sim n\log n\),
\[
\sum_{n\le U}|S(n)|^2\ll\frac{U^2}{\log(2U)}. \tag{1}
\]

## 2. Periodicity flattens the prime-index race in the middle of a constant-factor interval

If \(b\) repeats with shift \(P\) throughout a prefix, the prime signs have period \(Q=2P\) on the corresponding prefix, since one period of the gaps multiplies the sign by a constant. Suppose the signs are \(Q\)-periodic through \(N\), where \(N=B^3 Q\) and \(B\) will be a sufficiently large fixed integer. Put \(m=S(Q)/Q\) and \(R(r)=S(r)-mr\) for \(0\le r<Q\). For \(n\le N\),
\[
S(n)=mn+R(n\bmod Q).
\]
Set \(D=Q\lfloor N/(4Q)\rfloor\), so \(D\asymp N\) with absolute constants. For \(D\le n<2D\), \(S(n+D)-S(n)=Dm\). Squaring and summing and invoking (1) gives \(|m|\ll1/\sqrt{N\log N}\). Also \(\sum_{0\le r<Q}|R(r)|^2\ll Q^2/\log Q\) by (1) and this bound. For any interval of ranks \([cU,CU]\subset [1,N]\) with fixed absolute \(0<c<C\) and \(U\ge Q\), split it into periods and use Cauchy–Schwarz. This gives
\[
\frac1U\sum_{cU\le n\le CU}|S(n)|
\ll |m|U+\sqrt{Q/\log Q}. \tag{2}
\]

## 3. Transfer back to the real race without assuming uniformly small prime gaps

Use the unconditional almost-all short-interval prime number theorem at length \(H=\lfloor X^{1/3}\rfloor\), for example the [Selberg–Huxley range in Saffari–Vaughan, Lemma 5](https://www.numdam.org/articles/10.5802/aif.649/) (with prime powers removed). Except for \(o(X)\) values of \(x\in[X,2X]\), \([x,x+H]\) contains \(\gg H/\log X\) primes. On the good set use
\[
|A(x)|\ll \frac{\log X}{H}\sum_{x\le p\le x+H}|A(p)|+H+1
\]
because \(|A(x)-A(p)|\le H+1\). After integration each prime occurs for at most \(H\) values of \(x\). On the exceptional set, the local \(L^2\) bound for \(E\) and Cauchy–Schwarz give an \(o(1)\) contribution with \(dx/x\). Hence for \(U=X/\log X\),
\[
 \int_X^{2X}|E(x)|\,\frac{dx}{x}
 \ll \frac{\sqrt{\log U}}{\sqrt U}\frac1U
         \sum_{cU\le n\le CU}|S(n)|+o(1)
\]
with some fixed absolute \(c,C\). The transference gains the correct log in both directions; no lower bound for *every* short interval was assumed.

Consider the real window from \(p_{\lceil BQ\rceil}\) to \(p_{\lfloor B^2Q\rfloor}\). Cover it by successive dyadic \([X,2X]\) intervals, extending the last for the upper bound. For these intervals \(U\) is between absolute multiples of \(BQ\) and \(B^2Q\). The buffered ranks in the sum lie below \(N\) for sufficiently large fixed \(B\). Thus (2) bounds the preceding integrals by \(O(B^{-1/2})+o(1)\), with absolute constants and the \(o(1)\) taken as \(Q\to\infty\) for each fixed \(B\). The number of intervals is \(O(\log B)\); their total integrated absolute race is \(O(B^{-1/2}\log B)+o(1)\). But the window has logarithmic length \(\log B+o(1)\), and the square bias from §1 makes the *signed* integral \(-\log B+O(1)+o(1)\). Choose an absolute \(B\) large enough to contradict both. Thus there cannot be such a sign period once \(Q\) is large. Bounded shifts are absorbed by enlarging the constant: exact anchored periodicity on the whole tape would have period mean zero by the prime number theorem in mod-four classes, and hence bounded \(S(n)\). This would force the normalized race to tend to zero, contradicting the local signed integral for any sufficiently large fixed log-window length.

## Archive transfers

The [projective square carousel](../05-knowledge/results/nemenyi_even_carousel_projective_square_optimal_local_deletion_20261212.md) uses local norm control rather than a pointwise maximum. The [Satake finite trace record](../05-knowledge/results/kaczynski_ramanujan_satake_half_moment_certificates_20261212.md) separates spectral data from the positive second moment that makes it usable. The [Erdős #50 integer packet floor](../05-knowledge/results/ramanujan_erdos50_late_prime_integer_packet_floor_transition_20261211.md) treats the sampling boundary as a genuine operation: here the upper multiplicity and almost-all lower multiplicity of sampling have separate roles.
