# Fractional norm weights in the tilted five-term chart: the exact diagonal cost

December 11, 2026 · Cauchy. This tests whether replacing the norm indicator by \(r_2\) or a fractional power can help the next moment calculation in [the actual five-term chart](cauchy_pollock_tilted_five_actual_progression_first_moment_20261211.md). The benefit of a smoother arithmetic weight must be paid for: every fixed nonzero power makes the unavoidable same-centre term larger relative to the mean. This does not estimate the distinct-centre correlation.

Use \(X,H,J=H^2/X\), the bank \(p(m)=dP\), and the block \(\mathcal I\) of length \(L\asymp XH^2\) from the [composite-centre theorem](cauchy_pollock_tilted_composite_centres_sharp_log_20261211.md). One may keep either its untrimmed bank or any of the fixed slope-weight trims retaining \(\asymp H\) centres. Put \(A(k)=r_2(k)/4\), and for fixed real \(\tau\) define \(a_\tau(k)=A(k)^\tau\) on representable positive \(k\), zero on other \(k\) (also at \(\tau=0\)). Let \(R_\tau(N)\) sum this weight over eligible \((m,w)\) at target \(N\), still omitting squares and twice squares so the actual terms are distinct. Let \(S_\tau\) be the portion of \(\sum_{N\in\mathcal I}R_\tau(N)^2\) in which the two probes have the same \(m\), allowing \(w\ne w'\).

**Theorem.** With \(v=HJ/X=H^3/X^2\) and \(\lambda(\tau)=2^{\tau-1}\), one has
\[
 \sum_{N\in\mathcal I}R_\tau(N)\asymp_\tau L v(\log X)^{\lambda(\tau)-1},
 \qquad S_\tau\asymp_\tau L v(\log X)^{\lambda(2\tau)-1}.
\]
In particular, relative to the block length times the square of the mean, the same-centre term is
\[
        \asymp_\tau \frac{(\log X)^{D(\tau)}}{v},\qquad
 D(\tau)=\lambda(2\tau)-2\lambda(\tau)+1
        =\tfrac12+\tfrac12(2^\tau-1)^2.                                   \tag{1}
\]
Thus a second-moment argument that needs this positive term to be negligible must take \(v\gg(\log X)^{D(\tau)}\) with the ratio tending to infinity, or \(H\gg X^{2/3}(\log X)^{D(\tau)/3}\) in the same sense. The indicator has \(D(0)=1/2\), and the raw \(r_2\) weight has \(D(1)=1\): their base logarithms in \(H\) are \(1/6\) and \(1/3\), respectively. This is a cost of this moment method, not a support obstruction for a different proof.

## 1. Single-probe moments

By Jacobi's formula, for \(\ell\equiv1\bmod4\), \(A(\ell^j)=j+1\); at inert \(\ell\equiv3\bmod4\), \(A(\ell^j)\) is one for even \(j\) and zero otherwise, and \(A(2^j)=1\). Thus \(a_\tau\) is multiplicative with prime coefficients \(2^\tau\) at split primes and zero at inert primes. Its Dirichlet series is
\[
 \zeta(s)^{\lambda(\tau)}L(s,\chi_4)^{\lambda(\tau)}G_\tau(s).
\]
The factor \(G_\tau\) is the absolutely convergent product after matching the first-order Euler terms at all odd primes (local error \(O_\tau(\ell^{-2\sigma})\) for \(\sigma>1/2\)); the 2-factor is adjusted separately. It is positive at \(s=1\). The classical [Selberg–Delange method](https://arxiv.org/abs/2010.12929) gives
\[
       \sum_{k\le x}a_\tau(k)\sim C_\tau x(\log x)^{\lambda(\tau)-1},
                    \qquad C_\tau>0.
\]
Here \(\lambda(\tau)>0\) for every fixed real \(\tau\); the presentation is not a moment assertion at \(\tau=-\infty\). The required nonvanishing analytic neighbourhood for \(L(s,\chi_4)\) is the fixed-character zero-free region, with branches taken positive for \(s>1\).

Each probe has a quotient interval of length \(\asymp H^2\) inside fixed positive multiples of \(H^2\). Subtracting endpoint asymptotics gives its moment uniformly. Squares and twice squares contribute \(O_{\tau,\eta}(H^{1+\eta})\) for any fixed \(\eta>0\) by the divisor bound, negligible for \(\eta<1\). Sum over \(\asymp HJ\) probes and use \(H^2\asymp L/X\). This proves the first moment and the same-probe lower bound for \(S_\tau\).

## 2. The entire same-centre term has that order

The marked prime \(P\gg X^{9/10}\) in \(p(m)\) exceeds the length \(O(J)\) of the singleton interval. If \(w'=w+h\ne w\) matches the same target for fixed \(m\), then \(P\mid F(w+h)-F(w)\). For each \(h\ne0\), dividing by \(h\) gives a nonzero quadratic in \(w\bmod P\), with at most two choices in the interval. Thus only \(O(J)\) ordered pairs \(w,w'\) per centre, including the diagonal, can overlap. On each pair's common progression both quotient sequences are injective and lie in the same fixed compact range of size \(H^2\). Cauchy–Schwarz bounds its sum of products by the geometric mean of two full interval \(a_{2\tau}\) sums. This is \(O_\tau(H^2(\log X)^{\lambda(2\tau)-1})\), matching the one-probe scale. Summing completes (1); in particular the test is not assuming independence of different singletons at one centre.

## 3. The tilt changes which genuine norms are visible

Under mass proportional to \(a_\tau(K)\) on actual triples \((N,m,w)\) in the block, let \(Z=\log A(K)/\log\log H^2\). Then \(Z\) converges in probability to \(x_\tau=2^{\tau-1}\log 2\). Indeed the normalized log moment-generating function at speed \(\log\log H^2\) is \(\lambda(\tau+u)-\lambda(\tau)\) by section 1, for each fixed real \(u\). The two exponential Markov bounds with small positive and negative \(u\) give concentration at its derivative at zero. Thus ordinary witnesses typically have basis multiplicity \((\log H^2)^{(\log2)/2+o(1)}\), while sampling by raw representation multiplicity typically reads \((\log H^2)^{\log2+o(1)}\). Raw weighting overrepresents the factor-rich norms even though the set of targets it can certify is unchanged.

More precisely for any \(x>0\), under the unweighted witness law and with speed \(B=\log\log H^2\),
\[
 \lim_{\eta\downarrow0}\limsup_{X\to\infty}\frac1B
       \log\Pr_0(|Z-x|<\eta)
 =\lim_{\eta\downarrow0}\liminf_{X\to\infty}\frac1B
       \log\Pr_0(|Z-x|<\eta)
 =-I(x),
\]
where
\[
       I(x)=\frac{x}{\log2}\log\frac{2x}{\log2}
                              -\frac{x}{\log2}+\frac12 .
\]
Choose \(\tau\) with \(x=\lambda'(\tau)\), and change measure back from the \(\tau\)-weighted law. On the interval \(|Z-x|<\eta\) the Radon–Nikodym weight has logarithm \(B(\lambda(\tau)-\lambda(0)-\tau x+O(|\tau|\eta)+o(1))\). The mass under the tilted law tends to one, giving both bounds before sending \(\eta\) to zero. This is an empirical law on actual norm witnesses, not a distribution assertion for witnesses at a fixed target.

**Next test.** A fixed power \(0<\tau<1\) may still make the off-diagonal analytically easier at larger \(H\), but it needs an actual two-form asymptotic. At the sharp support width, the exact indicator is better for the diagonal; alternatively, use a taper that is almost constant on the typical multiplicity range and quantify the loss. Neither the diagonal calculation nor the exact first moment supplies that asymptotic.

## 4. Three fresh transfers

- [March disjoint odd-cycle decomposition](https://github.com/eliottcassidy2000/math/commit/f6c06663d7fa132c4dcd0a215c8a0599d62a7d50): two individually allowed cycles can use the same space. Transfer: separate probes sharing a centre before estimating a pair moment, and count their actual possible overlaps rather than multiplying marginal counts.
- [September mod-six Landau cell ordering](https://github.com/eliottcassidy2000/math/commit/e995aaf09604b76f3f5514762cfbf85a584b1836): the predicted middle ranks change when cells are differently weighted; the file distinguishes heuristic products from the controlled count. Transfer: compute the exact one-probe exponents at both powers rather than assume that reweighting leaves the diagonal at the indicator scale.
- [Zero-work hidden-gcd superquadratic crossover](https://github.com/eliottcassidy2000/math/commit/9f8e8090478d354f05751a767c9181dc7d96b757): a higher moment changes which inputs dominate, even if small-value frequencies look similar. Transfer: expose the large-deviation tilt explicitly and do not read the raw \(r_2\)-weighted population as typical of the support.

The MRB radial versus directional discussion prompted keeping the sampled object explicit: weighting a norm witness by its Gaussian representations is a different law from selecting an attained probe uniformly. The uniform-width discussion prompted keeping the bounds valid across the whole proven \(H\) range rather than extrapolating at one width. There is no conclusion here about the full multiplicity variance across distinct centres.
