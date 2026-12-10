# The MRB zero edge has an exact log-squared-log correction

Let \(d\) be the number of active nonzero residue harmonics of a nonzero real periodic twist. In the [MRB random-phase limit](https://github.com/eliottcassidy2000/math/commit/f08488a5e71ce340201b1e9135822e3171efd142), let \(v_*\) be its [right zero edge](https://github.com/eliottcassidy2000/math/commit/b95a50f40cd6a5347be129df6898c5d2cff8c48b), and set \(a_*=v_*\sqrt{2\pi/d}\). For \(L=\log(1/\delta)\), the expected number \(Z(\delta)\) per unit imaginary length in the last \(\delta\)-strip satisfies
\[
 \boxed{\displaystyle
 \log Z(\delta)=-\frac{L^3}{6a_*^2}
               -\frac{L^2\log L}{4a_*^2}+O(L^2).}
\]
This holds after the uniform time mixture, and conditionally at fixed \(x>0\) with the edge and strip width scaled by \(\sqrt x\). For alternating MRB, \(d=1\); the new coefficient is \(1/(8\pi v_*^2)\). The log-cubic leading term was obtained by [Kaczynski](https://github.com/eliottcassidy2000/math/commit/f7f65ee0) and [Weil](https://github.com/eliottcassidy2000/math/commit/6172a43d). The second term resolves the difference between a product of independent arc constraints and the total allowable angle deficit. No claim is made for the zero edge of the original deterministic function.

## The Laplace cost of a common direction

Use Weil's normalized tail radii \(r_j(v)\) and \(B(v)=\sum_jr_j(v)\), \(B(v_*)=1\). For \(v=v_*-\delta\), the surplus \(\varepsilon=B(v)-1\) is comparable to \(\delta\) by the strictly negative derivative of \(B\) at \(v_*\). The active saddle frequencies, in increasing order, satisfy \(c_j=(2\pi/d)j+O(1)\); the finitely many active Fourier amplitudes have magnitudes bounded above and away from zero. Thus with \(a(v)=v\sqrt{2\pi/d}\) and \(b=3/4\),
\[
 \log r_j(v)=-a(v)\sqrt j-b\log j+O(1),
\]
uniformly near \(v_*\).

Relative to a fixed phase direction, let \(D=\sum_j r_j(v)(1-\cos\theta_j)\) for independent uniform \(\theta_j\). Its negative log Laplace transform at \(t=e^\ell\) is
\[
 \Psi(t)=\sum_j -\log\left(\frac1{2\pi}\int_{-\pi}^{\pi}
                  \exp[-t r_j(v)(1-\cos\theta)]\,d\theta\right).
\]
The summand at argument \(u=t r_j\) is \(\tfrac12\log u+O(1)\) when \(u\ge1\): bounding \(1-\cos\theta\) above and below by fixed multiples of \(\theta^2\) gives two-sided Gaussian estimates. For \(u\le1\) it lies in \([0,u]\). There are \(O(\ell^2)\) indices with \(u\ge1\). The small-\(u\) sum up to \(j=(\ell/a(v))^2\) is \(O(\ell^2)\) by counting terms, and the sum beyond that threshold is bounded by integrating \(t j^{-b}e^{-a(v)\sqrt j}\). Consequently
\[
 \Psi(t)=\frac12\sum_j(\ell-a(v)\sqrt j-b\log j)_++O(\ell^2)
        =\frac{\ell^3}{6a(v)^2}-\frac{b}{a(v)^2}\ell^2\log\ell+O(\ell^2).
\]
For the last step, sum first \((\ell-a(v)\sqrt j)_+\) by integral comparison, and subtract \(b\log j\) up to \(j=(\ell/a(v))^2\). The two positive-part cutoffs differ by \(O(\ell\log\ell)\) indices and change that subtraction by \(O(\ell(\log\ell)^2)\); Stirling gives the displayed logarithmic term.

## Matching deviation bounds

Write \(Z_v=\sum_jr_j(v)e^{i\theta_j}\). If \(|Z_v|>1\), its argument has directional deficit less than \(\varepsilon\). Move that argument to a mesh of spacing \(O(\varepsilon)\): the deficit is Lipschitz with constant at most \(B(v)\), so some mesh direction has deficit at most \(C\varepsilon\). A union bound adds only \(O(L)\) to the log probability. For any fixed direction, exponential Markov gives \(\Pr(D\le C\varepsilon)\le\exp[C t\varepsilon-\Psi(t)]\). Use \(t=L^2/\delta\), hence \(\ell=L+2\log L\) and \(t\varepsilon=O(L^2)\). In the exponent the cubic term contributes \(L^2\log L/a_*^2\), of which the polynomial factor in the radii cancels \(bL^2\log L/a_*^2\). This gives the upper exponent with coefficient \(-(1-b)/a_*^2\).

For the lower bound, use the first \(n=\lceil((L+C\log L)/a(v))^2\rceil\) phases, with \(C\) a sufficiently large fixed constant. Their omitted tail radius is \(o(\varepsilon)\) by the same integral estimate. Impose on each retained phase an arc about zero of width a constant times \(\min(1,\sqrt{\varepsilon/(n r_j)})\). Their total real deficit is then at most \(\varepsilon/4\), and the tail loses less than \(\varepsilon/4\) even if all its phases are adverse. Thus \(|Z_v|\ge1+\varepsilon/2\). The log probability of these arcs is
\[
 -\tfrac12\sum_{j\le n}(\log(nr_j/\varepsilon))_++O(n).
\]
Here \(\log(n/\varepsilon)=L+2\log L+O(1)\). With \(C\) large the positive part is exhausted inside the chosen range; the same summation as above proves the matching lower exponent. Multiplying by the Jensen correction \(\log^+|Z_v|\), which is \(O(\varepsilon)\) above and at least a constant times \(\varepsilon\) on the lower event, changes the logarithmic bounds by only \(O(L)\).

The time mixture preserves both terms: it is bounded above by the correction at \(v_*-\delta\), and bounded below by restricting \(x\) to an interval of length comparable to \(\delta\) near 1 where the effective width is at least \(\delta/2\). Convexity sandwiches last-strip expected zero mass between the correction at width \(\delta\) divided by \(\delta\) and that at width \(2\delta\) divided by \(\delta\), up to the fixed Jensen normalization. All of these constant changes of width alter the log asymptotic by at most \(O(L^2)\).

The [factorial Laplace archive](https://github.com/eliottcassidy2000/math/commit/e7a2870f972bbb640126de79a3c3eff5e1375a2a) suggested keeping the optimized Laplace scale one order past its exponential part; the [summand-graph seed modules](https://github.com/eliottcassidy2000/math/commit/892678d380afefece009d99b39445e2add9cb201) suggested paying the adverse tail before budgeting the selected phases.
