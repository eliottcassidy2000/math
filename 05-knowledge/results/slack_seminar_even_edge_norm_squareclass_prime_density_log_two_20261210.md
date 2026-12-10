# The small-prime square classes of the even and odd norm rails are complementary

Let $M=2n-1$ and let the even-rail norm be in the integral normalization
\[
 N_n=M!\sum_{\substack{1\le b\le M\\b\ {\rm odd}}}
              \frac{\binom{b-1}{(b-1)/2}}{2^{b-1}b}.
\]
For every fixed $\eta>0$ and all sufficiently large $n$, uniformly for primes $\eta n\le p\le M$,
\[
 v_p(N_n)=\left\lfloor\frac Mp\right\rfloor-1.
\]
Thus the even norm and the factorial have **opposite** square-class bits throughout this whole macroscopic prime window. The odd rail norm is $(2n)!$ and has the same factorial bit here except for primes dividing $2n$.

Indeed $p^2>M$ once $n$ is large, so multiplying the truncated sum by $p$ and reducing mod $p$ retains only odd $b=\ell p$. For $j=(\ell p-1)/2$, its low base-$p$ digit is $(p-1)/2$ and its high one is $(\ell-1)/2$. Lucas's formula makes the central binomial coefficient reduce to the high-digit coefficient times the common factor $\binom{p-1}{(p-1)/2}\equiv(-1)^{(p-1)/2}$. The factors $4^j$ have the same reduction as $4^{(\ell-1)/2}$. Hence the truncated sum after scaling reduces, up to this sign, to the same arcsine sum ending at the largest odd $\ell\le M/p$. There are only finitely many such cutoff values when $\eta$ is fixed. Each is a positive rational number, so for all sufficiently large $p$ none reduces to zero. The asserted valuation formula follows from $v_p(M!)=\lfloor M/p\rfloor$.

## Exact asymptotic sizes below the factorial cutoff

Let $S_{\mathrm{even}}(n)$ be the set of primes $p\le2n$ with odd valuation in $N_n$. Then
\[
 \# S_{\mathrm{even}}(n)\sim(2-2\log2)\frac n{\log n},
 \qquad
 \log\prod_{p\in S_{\mathrm{even}}(n)}p\sim(2-2\log2)n .
\]
The complementary factorial constants are $2\log2$ instead of $2-2\log2$.

To see this, write $x=p/n$. The even norm's valuation is odd exactly on the intervals $(2/(2j+1),1/j]$ for $j\ge1$, ignoring finitely many endpoint primes for any fixed cutoff $\eta$. Their total length is
\[
 \sum_{j\ge1}\left(\frac1j-\frac2{2j+1}\right)=2-2\log2.
\]
Apply the [prime number theorem](https://kskedlaya.org/ant/chap-pnt.html) to the finitely many intervals above $\eta$. The contribution below $\eta n$ is bounded in count by $\pi(\eta n)$ and in log product by $\vartheta(\eta n)$, so let $\eta\downarrow0$. Opposite parity below $2n$ supplies the factorial constants. This argument does **not** count prime divisors of $N_n$ larger than $2n$; those are precisely the regime not visible in this truncated-rail comparison.
