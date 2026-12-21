# Sharp odd-frequency exponents for common-origin Lucas masks

This extends [Lagrange's sharp period-three estimate](./lagrange-gilbreath-boundary-third-frequency-log-sharp.md) and the [general odd-frequency veto for shifted banks](https://github.com/eliottcassidy2000/abstract-structures/blob/84ddea2c6c943065f972a45c48467469f25966e3/abstract-concepts/gilbreath-bounded-charge-odd-frequency-veto.md). Here every mask has the same origin, as in the single boundary spike with binary background. No assumption about consecutive prime gaps is involved.

Fix a nontrivial odd-order root of unity ζ of exact order m, and \(d=\operatorname{ord}_m(2)\). Define
\[
 \beta(\zeta)=\frac1d\sum_{j=0}^{d-1}\log_2^+|1+\zeta^{2^j}|.
\]
For a Boolean XOR of at most K common-origin Lucas masks, its ζ Fourier sum on an aligned dyadic block of length L is \(O_{K,\zeta}(L^{\beta(\zeta)})\). When the order is at least five, the same holds on arbitrary intervals, and the exponent is best possible even for one mask on aligned blocks. Exact order three is the only zero-exponent case; its arbitrary-interval upper bound is \(O_K(\log(2+L))\), sharp by Lagrange's example.

## The exact dyadic maximum

On \([a 2^h,(a+1)2^h)\) a mask is either identically zero because of a blocked high bit, or it constrains a named subset S of the h low bits to one. Apart from a unit phase its Fourier sum is
\[
 \zeta^{\sum_{j\in S}2^j}\prod_{j\notin S}(1+\zeta^{2^j}).
\]
Thus the maximum magnitude over **one** mask on \([0,2^h)\) is exactly
\[
 \prod_{j=0}^{h-1}\max(1,|1+\zeta^{2^j}|).
\]
Choose the bit constrained precisely when leaving it free would cost a factor less than one. Its log per bit tends to β, and the bounded partial period contributes only a constant. Every factor has modulus strictly below two, hence β<1. The identity \(\prod_{j<d}(1+\zeta^{2^j})=(1-\zeta^{2^d})/(1-\zeta)=1\) shows β=0 iff every factor has modulus one. Already \(|1+\zeta|=1\) requires exact order three.

For Boolean variables \(x_1,\dots,x_K\), their XOR as a 0/1 integer is \(\sum_{\emptyset\ne I\subseteq[K]}(-2)^{|I|-1}\prod_{i\in I}x_i\). An intersection of same-origin Lucas masks is the Lucas mask with the bitwise union as index. Thus the aligned bound costs at most a factor \((3^K-1)/2\), independent of L. Divide any interval into maximal dyadic blocks, at most two at each scale. Their powers sum geometrically when β>0, and their constant costs sum logarithmically when β=0. A common translation of all masks only translates the interval and adds a unit phase.

The first new exponent, at order five, is **\(\log_2((1+\sqrt5)/2)/2\)**: two of the four factors have golden-ratio modulus and two its reciprocal. So the period-three constant bound cannot simply be carried across the next odd period. The sharp selection alternates between free and constrained *types* in the binary digit cycle, rather than charging every dyadic scale equally.

## Periodic-template consequence

For an odd-period 0/1 template of period m and density θ, use all nontrivial Fourier characters of \(\mathbb Z/m\). If the tape has density θ' on an interval, the mismatch count is
\[
 L\,[\theta+(1-2\theta)\theta']+O_{K,m}(L^{\beta_*})
\]
for \(m\ge5\), where β_* is the maximum above among nontrivial characters (and the log bound applies when m=3). This follows by writing mismatch as \(u+v-2uv\), expanding only the periodic template, and keeping the tape's unweighted sum exact. In particular the deterministic mismatch floor is \(\min(\theta,1-\theta)L-O_{K,m}(L^{\beta_*})\). For K≥1 a constant tape attains the leading minority density. These are common-origin Fourier and mismatch results, not the corresponding optimal exponent for sums of independently shifted masks.


## A sharp obstruction to a period-uniform saving

Let \(m=2^d-1\) with \(d\ge3\) and \(\zeta=e^{2\pi i/m}\). The doubling order is exactly d, since \(0<2^j-1<m\) for \(0<j<d\). In this orbit the only factor below modulus one is the last:
\[
 |1+\zeta^{2^{d-1}}|=2\sin(\pi/(2m)).
\]
The earlier phases are at most \(2^{d-2}/m<1/3\). Since the full product is one, the extremal product is the reciprocal of that last factor. Thus
\[
 \beta(\zeta)=-\frac{\log_2(2\sin(\pi/(2(2^d-1))))}{d}
 =1-\frac{\log_2\pi}{d}+O(2^{-d}/d).
\]
There is therefore **no period-uniform power saving**, already for one mask, as the Mersenne odd periods grow. Unlike Zsigmondy's primitive-divisor question, the decisive feature here is the exact doubling orbit and the one phase approaching \(-1\); no claim about primitive prime divisors is required.
