# An iid additive peel forces its own small-jump expansion

Consider a drift-free positive Poisson jump field with continuous strictly positive Lévy density nu on (0,infinity) and a finite almost surely positive total with strictly positive C^1 density f. Suppose a C^2 residual coordinate g with g'<0 makes the size-biased peel increment independent in law of the starting total. No regular variation or expansion of nu is assumed.

**Theorem.** The only fields under these hypotheses are gamma and half-stable (possibly exponentially tempered), with logarithmic and reciprocal residual coordinates, respectively. The previous [whole-kernel classification](https://github.com/eliottcassidy2000/math/commit/7b1da2cadd5e3f8817f2c4d3c68063192eabaf4d) already proves this once the two leading small-jump terms are available. Here the restart law itself forces both terms.

## A distribution squeeze forces the clock to be a power

Write A(t)=-g'(t), phi(w)=w nu(w), F_phi(w)=integral from 0 to w of phi, and let H be the common increment CDF. The conditional size-biased density is phi(w)f(t-w)/(t f(t)). Thus for each fixed t>0,
\[
 H(g(t-w)-g(t))=(1+o(1))F_\phi(w)/t,\qquad w\downarrow0.
\]
The support of the increment is precisely (0,g(0+)-g(t)), so independence forces g(0+)=infinity. In particular A cannot be constant, and since A is C^1 there is a point t0 where A has a continuous local inverse.

Fix lambda near 1 and choose t_lambda near t0 with A(t_lambda)=lambda A(t0). Put u=g(t0-w)-g(t0). For fixed nearby t_- and t_+ whose A-values lie on either side of lambda A(t0), the inequalities between their increments and lambda u hold for sufficiently small w. Monotonicity and the last CDF relation squeeze H(lambda u)/H(u) between t0/t_- and t0/t_+ in the appropriate order. Let both nearby points tend to t_lambda. The exact ratio limit is t0/t_lambda. It is continuous, positive and multiplicative wherever both multipliers and their product are near 1. The elementary continuous additive equation in log lambda gives lambda^gamma; taking roots of any fixed positive lambda extends this to all dilations. Monotonicity of H gives gamma>=0, and the local inverse makes it strictly positive.

For an arbitrary t the increment ratio tends to A(t)/A(t0); another monotonic squeeze gives (A(t)/A(t0))^gamma=t0/t. Consequently A(t)=const*t^(-p), p=1/gamma. Since integral_0^1 A diverges, p>=1. Thus g is already forced to be a logarithm or a negative power, before knowing the jump-density asymptotic.

## A sliding average forces the first correction

The exact transformed density, for residual s<t and increment g(s)-g(t), is
\[
 \frac{\phi(t-s) f(s)}{t f(t) A(s)}.
\]
At fixed increment and varying t, the map t -> w=t-s has derivative 1-(s/t)^p>0. Hence the density equality expresses phi locally as a positive C^1 function of w, despite our assuming only continuity initially.

Let ell=log phi, F=log f, put P(t)=t^p F'(t)+t^(p-1), and differentiate the displayed exact density at fixed increment. With w=t-s it gives
\[
 P(s+w)-P(s)=((s+w)^p-s^p)\ell'(w)+(p-1)s^{p-1}.
\]
Write alpha=(p-1)/p in [0,1) and D(w)=ell'(w)+alpha/w. The equation divided by w becomes
\[
 \frac{P(s+w)-P(s)}{w}
 =\frac{(s+w)^p-s^p}{w}D(w)
 +\frac{(p-1)s^{p-1}-\alpha[(s+w)^p-s^p]/w}{w}.
\]
Now integrate over any fixed compact interval [a,b] in (0,infinity). The left side converges to P(b)-P(a) by continuity (no second derivative of f is needed). The coefficient of D converges to b^p-a^p>0. The last term converges uniformly on [a,b] by the second-order Taylor formula for s^p. Therefore D(w) has a finite limit d. Integrating ell'(w)=-alpha/w+d+o(1) shows
\[
 \phi(w)=C w^{-\alpha}(1+dw+o(w))
\]
for some C>0. The whole-kernel theorem now applies: alpha=0 gives a gamma field and alpha=1/2 gives a possibly tempered half-stable field. Its converse verifies the log and reciprocal clocks directly.

The key reuse is that a distribution squeeze finds the universal scale without differentiating a small-jump expansion, and a sliding integral of the exact pinned identity finds the next coefficient without differentiating the total density twice.
