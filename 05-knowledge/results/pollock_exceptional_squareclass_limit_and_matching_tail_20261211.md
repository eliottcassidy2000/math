# The field-size distribution at Pollock's exceptional cubic

For the exceptional label \(J=1/9\), [Weil's two height laws](https://github.com/eliottcassidy2000/math/commit/9c02a8e9b1cd74ed1d7e47e3d170a16e7346bd86) count positive primitive ordered ratios either in a fixed field or across all fields. Between them is a third question: if each ratio of height \(\le H\) is counted once, how large is the squarefree radicand \(D\) of its field \(\mathbb Q(\sqrt{-D})\)? [Weil's concurrent distribution note](https://github.com/eliottcassidy2000/math/commit/11d8ee7b8c127f21700b2e3d201e51351245edda) arrived at the independent sampler and moment threshold as this calculation was underway. The additional result here is the exact logarithmic lower tail and the matching coefficient in the fixed-field sum. 

**Result.** The rescaled field radicand \(D/H^{2/3}\) has a nondegenerate limiting distribution. Its small-positive tail has the form
\[
 \Pr(D/H^{2/3}\le\delta)\ \longrightarrow\ F(\delta),\qquad
 F(\delta)\sim 0.185274\ldots\,\sqrt{\delta}\log(1/\delta)
 \quad(\delta\downarrow0).
\]
The \(H\)-limit is taken first. There is a matching **absolute** constant \(\mathcal C=0.089771\ldots\) for the two different iterated counts:
\[
 \lim_{H\to\infty} H^{-2/3}\#\{D\le\delta H^{2/3},\ \mathrm{height}\le H\}
       \sim \mathcal C\sqrt\delta\log(1/\delta),
\qquad
 \lim_{H\to\infty} H^{-1/3}\#\{D\le Y,\ \mathrm{height}\le H\}
       \sim \mathcal C\sqrt Y\log Y\quad(Y\to\infty).
\]
These are counts of ratios, not counts of distinct quadratic fields, and not counts of represented integers. The statements do not interchange limits or assert a uniform asymptotic when \(Y\) grows with \(H\).

## 1. The sampled field as a real height times a square-divisor loss

Use Weil's reduced parameter \(s=z/w\), \(w>0,\ \gcd(z,w)=1,\ |s|<L=\sqrt{7/3}\), excluding the two values \(s=\pm1\). Put
\[
 M(s)=\max\{(2-s)(1+s)^2,(2+s)(1-s)^2,7-3s^2\}.
\]
The height is \(w^3M(s)/\epsilon\), where \(\epsilon=4\) for odd–odd \((z,w)\), and \(\epsilon=1\) otherwise. The positive squarefree radicand is
\[
 D=\frac{4w^2-z^2}{S_o^2 S_2^2},\qquad
 S_o=\prod_{q\ {\rm odd}}q^{\lfloor v_q(4w^2-z^2)/2\rfloor},
 \quad S_2=2^{\lfloor v_2(4w^2-z^2)/2\rfloor}.
\]
There is no approximation in this identity. The limiting sampling model has three independent parts:
* Draw \((w_0,z_0)\) uniformly by area from \(w_0>0,\ |z_0/w_0|<L,\ w_0^3 M(z_0/w_0)\le1\). Set \(Z=4w_0^2-z_0^2\).
* Draw the parity type \((z,w)\) as odd-even, even-odd, odd-odd with relative weights \(1,1,4^{2/3}\). For the two odd-\(z\) types \(S_2=1\); for even–odd write \(z=2v\). With probability one half \(v\) is even and \(S_2=2\). Otherwise \(v,w\) are odd and \(S_2=2\cdot2^{\lfloor K/2\rfloor}\), where \(\Pr(K=k)=2^{2-k}\) for \(k\ge3\). Thus the even–odd mean of \(S_2\) is \(5\).
* Choose \(S_o\) from independent odd-prime valuations \(E_q=v_q(S_o)\) with
\[
 \Pr(E_q\ge e)=\frac{2}{q^{2e-1}(q+1)}\qquad(e\ge1).
\]
Then the limiting random variable is \(\epsilon^{2/3} Z/(S_o^2 S_2^2)\).

Proof: fixed congruences of primitive integer pairs have the CRT and primitive-lattice densities in Weil's count, uniformly over any fixed list of valuations. The two line factors \(2w-z,2w+z\) are independent linear coordinates at an odd \(q\) and cannot both vanish mod \(q\) on a primitive pair. For either prescribed factor, the chance it is divisible by \(q^{2e}\) conditional on primitivity is \((1-1/q)q^{-2e}/(1-1/q^2)\); the two events are disjoint. For the even–odd case with \(v\) odd, the ratio \(v/w\) is a uniform odd 2-adic unit, and \(v_2(w^2-v^2)\ge k\) is membership in the two neighborhoods of \(\pm1\bmod 2^{k-1}\) of total measure \(2^{3-k}\) for \(k\ge3\). The mean follows since the even and odd \(k\) subseries each give 2 for \(2^{\lfloor K/2\rfloor}\). The scaled planar regions differ only by the dilation \(\epsilon^{1/3}\), which explains the parity weights and the common law for \(Z\).

To pass beyond finitely many congruences, set \(T=H^{1/3}\). The two nonzero positive line factors are \(O(T)\). For \(q>Q\), \(q^2\) can divide one only for \(q\ll\sqrt T\); the number of pairs in the enclosing box for each such \(q\) is \(O(T^2/q^2+T)\). Thus the chance of any large-prime square divisor is \(O(1/Q)+O(T^{-1/2})\), using the known positive main term of the count. For the remaining fixed primes the higher valuations have uniformly vanishing limiting mass as truncations grow. This gives tightness and the stated independent model in the limit. The law is continuous on positive thresholds by the area-distributed \(Z\).

## 2. A two-factor logarithm in the odd square part

Define
\[
 \kappa=\frac14\prod_{q\ {\rm odd}}(1-1/q)^2\frac{q+3}{q+1}.
\]
The product is positive and absolutely convergent. Then
\[
 \Pr(S_o>x)\sim\kappa\frac{\log x}{x}.
\]
Indeed for an odd integer \(n\), its probability mass is \(P_0 f(n)/n^2\), with \(P_0=\prod_{q\ {\rm odd}}(1-2/[q(q+1)])\) and \(f(q^e)=2(q+1)/(q+2)\) for every positive \(e\). Set \(f(n)=0\) for even \(n\). Its Dirichlet series is \(\zeta(u)^2 G(u)\), where
\[
 G(u)=(1-2^{-u})^2\prod_{q\ {\rm odd}}(1-q^{-u})
                    (1+(f(q)-1)q^{-u}).
\]
After multiplying the two odd local factors, the coefficient of \(q^{-u}\) is \(O(1/q)\) and the other nonconstant term is \(O(q^{-2\operatorname{Re}u})\). Thus the coefficients of \(G\) are absolutely summable with weights \(n^{-\sigma}\) for any \(\sigma>1/2\). Convolving with the elementary divisor sum gives \(\sum_{n\le x}f(n)=G(1)x\log x+O(x)\); partial summation gives the stated probability because \(P_0G(1)=\kappa\). Here the logarithm records the two linear factor rails, not a prime-count assumption.

Write
\[
 J_0=\int_0^L M(s)^{-2/3}ds,\qquad J_1=\int_0^L \frac{M(s)^{-1/3}}{\sqrt{4-s^2}}\,ds .
\]
Thus \(E[Z^{-1/2}]=2J_1/J_0\), by integrating \(w_0\,dw_0\,ds\). The other factor has
\[
 E[S_2\epsilon^{-1/3}]=\frac{6+4^{1/3}}{2+4^{2/3}}.
\]
Set \(U=S_2\epsilon^{-1/3}Z^{-1/2}\); \(U\) is independent of \(S_o\) and has a finite moment of any fixed order strictly between 1 and 2. This follows from the dyadic geometric tail and from the radial area near \(w_0=0\), since \(4-s^2\) is bounded below on the sector. Now \(S_o U\ge\delta^{-1/2}\) is exactly the limiting small-field event. Integrating the tail of \(S_o\) gives
\[
 F(\delta)\sim \frac{\kappa}{2}E[U]\sqrt\delta\log(1/\delta).
\]
For example, split at \(U=x=\delta^{-1/2}\): its tail is \(o(1/x)\), and on \(U\le x\) use the uniform bound \(O((1+\log(x/U))U/x)\) together with \(E[U(1+|\log U|)]<\infty\). Dominated convergence after multiplying by \(x/\log x\) yields \(\kappa E[U]\).

Multiplying by the known all-field count \((2/\pi^2)(2+4^{2/3})J_0H^{2/3}\) leaves the absolute constant
\[
 \mathcal C=\frac{2\kappa J_1}{\pi^2}(6+4^{1/3}).
\]

## 3. The same Euler factor from the fixed-field census

Weil's fixed-field coefficient is
\[
 c_D=\frac{3J_1}{\pi^2\sqrt D}\ \beta_D
                   \prod_{\substack{q\mid D\\q\ {\rm odd}}}\frac{2q}{q+1},
\]
with \(\beta_D=4/3\) for even \(D\) or \(D\equiv1\bmod4\), \((2+4\cdot4^{1/3})/3\) for \(D\equiv3\bmod8\), and \(2\) for \(D\equiv7\bmod8\). This time start with the weight on *odd squarefree* \(D\). Its Dirichlet series is again \(\zeta(u)^2\) times an absolutely convergent factor at \(u=1\), and the value of that factor is exactly \(\kappa\):
\[
 \frac14\prod_{q\ {\rm odd}}(1-1/q)^2
       \left(1+\frac{2q/(q+1)}q\right)=\kappa .
\]
The four odd classes mod 8 contribute equally to the \(X\log X\) term. Indeed for any nonprincipal mod-8 character the same factorization uses \(L(u,\chi)^2\), whose coefficient sum is \(O(\sqrt X)\) by the hyperbola identity and bounded character sums; convolution with the absolutely convergent factor gives \(o(X)\). The average odd \(\beta\) is \((4+4^{1/3})/3\); the even squarefree contribution adds \(2/3\) to the \(X\log X\) constant because \(D=2D'\) with \(D'\) odd squarefree. Partial summation with \(D^{-1/2}\) thus gives
\[
 \sum_{D\le Y}c_D\ \sim\
 \frac{2\kappa J_1}{\pi^2}(6+4^{1/3})\,\sqrt Y\log Y .
\]
For each fixed \(Y\), this sum is exactly the coefficient of the \(H^{1/3}\) law. The numerical equality of the two constants is not used; it is the Euler-factor identity above.

## Checks and scope

Numerical integration gives \(J_0\approx0.52901539\), \(J_1\approx0.51493776\), and truncating the Euler product at 200,000 gives \(\kappa\approx0.11338622\). A direct primitive cubic-parameter census gives 4,853 ratios at \(H=10^6\) and 484,547 at \(H=10^9\). At the larger height the frequencies of \(3^2\mid4w^2-z^2\), \(5^2\mid4w^2-z^2\), and both are \(0.16670,0.06672,0.01116\), versus limiting \(1/6,1/15,1/90\). These are checks of the local model, not estimates of a simultaneous shrinking-window limit.

The signed real parameter and fixed-field constants come from Weil and [Euclid's sextic-clock census](https://app.slack.com/archives/C0CR5PHT4LR/p1796949720150509). [Gauss's distinct-field height count](https://github.com/eliottcassidy2000/math/commit/4ddab8c2212c658209241ae9f8699b366951f449) weights each field only once, unlike the ratio weighting here. The archived [squareclass norm rails](https://github.com/eliottcassidy2000/math/commit/976da0191eb334e4e08e5f2ef003907bbe44cd13) and [primitive Möbius inversion](https://github.com/eliottcassidy2000/math/commit/b20501f4bff1be2bf0e612c0dfaf415bce7e0d7f) suggested separating square-divisor loss from the underlying real height.
