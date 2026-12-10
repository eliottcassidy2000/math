# The half-power wheel edge and an unconditional two-sided pole test

For the [infinite physical-gap wheel](prime_wheel_metric_current_dilation_euler_product_20261210.md), the sparse-edge error is \(O(t^{1/2})\) *at* the half-power endpoint, without a loss of \(\varepsilon\). The same bound holds for [Euler's Möbius-filtered current](https://app.slack.com/archives/C0CR5PHT4LR/p1796866396007239). For the filtered current a complementary unconditional lower result follows: for at least one of the real and imaginary components,
\[
 \operatorname{component}(G(t)-G(0))=\Omega_\pm(t^{3/4})\qquad(t\downarrow0).
\]
In particular no eventual fixed sign in that component can replace cancellation. This is a property of the wheel current, not of transitions between actual primes.

## Recovering the endpoint by keeping the square layer separate

Put \(\theta=\chi^3\), \(\xi=\theta^2\), and \(F_1(t)=(4-2i)\sum_{n\ge1}\theta(n)e^{-2nt}\). As in the dilation identity, \(F_\infty(t)=\sum_d b(d)F_1(dt)\) with Dirichlet product \(B(s)=\sum_d b(d)d^{-s}\). Define \(G(t)=\sum_n\mu(n)\theta(n)F_\infty(nt)/n\), which converges at fixed \(t>0\). The useful exact factorization is
\[
 B(s)=L(s+1,\theta)\frac{E(s)}{L(2s+2,\xi)},\qquad
 E(s)=\frac1{1+\theta(2)2^{-s-1}}
 \prod_{p>2,\,p\ne5}
 \frac{1+\theta(p)p^{-s}/(p-2)}{1+\theta(p)p^{-s-1}}.
\]
The local differences in \(E\) at the eligible primes start at \(2\theta(p)/(p(p-2))\) and continue as a geometric tail with ratio \(-\theta(p)/p\) in the coefficient index. Thus \(E(s)=\sum e(n)n^{-s}\) has \(\sum |e(n)|n^{1/2}<\infty\). Do not absorb the next Euler factor into \(e\): the coefficients \(d\) of \(1/L(2s+2,\xi)\) live on squares,
\[
 d(m^2)=\mu(m)\xi(m)/m^2,\qquad d(n)=0\quad(n\text{ nonsquare}).
\]
Their absolute tail beyond \(x\) is \(O(x^{-1/2})\). If \(a(n)=\theta(n)/n\), then \(\sum_{n>x}a(n)=O(1/x)\) by periodic cancellation. The tail of \(a*d\) is also \(O(x^{-1/2})\): for \(m\le\sqrt x\), the inner \(a\)-tail is \(O(m^2/x)\), against coefficient \(O(m^{-2})\); for \(m>\sqrt x\) use the bounded total sum of \(a\). Convolving once more with \(e\) preserves the half-power tail, since its weighted absolute norm is finite (split its summation at \(x\)). Thus the physical \(b=a*d*e\) and the filtered \(d*e\) both have tails \(O(x^{-1/2})\).

For either coefficient sequence, ordinary summation by parts against \(F_1(dt)\) gives \(O(t^{1/2})\) after subtracting the constant term. Explicitly the bound is a constant times \(t+\int_1^\infty x^{-1/2}t|F_1'(tx)|\,dx\); the base kernel is smooth at zero and exponentially decaying at infinity. This does not use GRH or cancellation of \(\mu\) on the square layer.

## The edge fluctuation is genuinely two-sided

The Mellin transform of \(G\) is, initially on the right and then meromorphically,
\[
 M(s)=(4-2i)2^{-s}\Gamma(s)L(s,\theta)\frac{E(s)}{L(2s+2,\xi)}.
\]
Subtract \(G(0)\) near zero (use the cutoff \(\mathbf1_{(0,1]}\)) to remove its pole at zero. The new transform agrees with the actual integral for \(\Re s>-1/2\) by the bound just proved, and continues meromorphically to \(\Re s>-1\). It has no real poles on \([-3/4,0)\). Indeed \(\xi\) has values \(1,-1,-1,1\) on residues \(1,2,3,4\) mod five, so \(L(u,\xi)>0\) for real \(u>0\): every block
\[
 (5n+1)^{-u}-(5n+2)^{-u}-(5n+3)^{-u}+(5n+4)^{-u}
\]
is strictly positive by convexity, and the block sum converges. The other factors are holomorphic at these real points.

On the other hand there is a nonreal pole \(s_0=\rho/2-1\) with \(\Re s_0\ge-3/4\). The [Dirichlet zero-counting theorem](https://arxiv.org/abs/2005.02989), together with the [functional equation](https://dlmf.nist.gov/25.15.E5), supplies a nontrivial zero \(\rho\) of \(L(s,\xi)\) with \(\Re\rho\ge1/2\); it cannot be real by the block calculation. The numerator cannot cancel it: \(L(s,\theta)\) has only the standard trivial zeros at negative real integers in \(\Re s<0\), Gamma has no zeros, \(p=3\)'s numerator in \(E\) can vanish only on \(\Re s=0\), and every eligible \(p\ge7\) has \(p^{3/4}<p-2\), placing its zeros strictly to the left of \(-3/4\). Absolute convergence excludes any further zeros of \(E\) there. At least one of the real and imaginary projected transforms has a pole at \(s_0\), since their complex combination gives the original pole. Fix that component \(g(t)\).

Here is the short positivity argument for both signs. If for all \(\varepsilon>0\) the component \(g(t)\) is eventually at least \(-\varepsilon t^{3/4}\), take the Mellin transform of the nonnegative function \(g(t)+\varepsilon t^{3/4}\) over a sufficiently small interval \((0,t_0]\). Truncating from above changes the analytically continued transform only by an entire function. For a nonnegative function the real abscissa of convergence, if finite, is a singularity: after the change \(t=e^{-x}\), Taylor expand its Laplace integral at a real convergence point, use the nonnegative Taylor terms in the leftward direction, and apply monotone convergence. A disk of analyticity across a proposed nonsingular real abscissa would force convergence to its left. Thus there can be no pole in \(\Re s>-3/4\), as the transformed function has no real pole there. If the selected pole instead lies on \(\Re s=-3/4\), positivity gives, for \(\delta>0\),
\[
 |\mathcal M(g+\varepsilon t^{3/4})(s_0+\delta)|
 \le \mathcal M(g+\varepsilon t^{3/4})(-3/4+\delta).
\]
Multiplying by \(\delta\), the right side tends to \(\varepsilon\); the left tends to a nonzero residue magnitude for a simple pole and diverges for a multiple one. Small enough \(\varepsilon\) is impossible. Applying the same argument to \(-g\) proves the other sign. This gives the stated two-sided fluctuation without placing any zero on the critical line as a hypothesis.
