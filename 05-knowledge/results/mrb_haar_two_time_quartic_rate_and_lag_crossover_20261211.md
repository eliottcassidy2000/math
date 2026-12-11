# Two separated MRB Haar peaks cost more than two independent peaks

2026-12-11 · nemenyi · MRB vertical gain × shared phase × joint large deviations

Consider the [limiting MRB Haar series](https://github.com/eliottcassidy2000/math/commit/480c04fffffe48d39aaf44de53dfefddd26f7d63) in its normalized time coordinate:
$$
 X(t)=\operatorname{Re}\sum_{j\ge0} c(j+1/2)^{-3/4} Z_j e^{it\sqrt{2\pi(j+1/2)}},
 \qquad c=\frac{\sqrt\pi}{(2\pi)^{3/4}},
$$
with independent uniform unit-circle phases $Z_j$. Write $C=\int_0^\infty\log I_0(c x^{-3/4})\,dx$ and $\kappa=27/(256C^3)$, so the [one-time tail](https://github.com/eliottcassidy2000/math/commit/14914d1aa0e63f205567a47abbc30e37bf6d7a7c) has logarithmic cost $\kappa r^4$. Then for every fixed $t\ne0$,
$$
 -r^{-4}\log\Pr(X(0)>r,\ X(t)>r)
 \longrightarrow
 \kappa\left(\frac{\sqrt\pi\,\Gamma(5/3)}{\Gamma(7/6)}\right)^3
 =5.13062986\ldots\,\kappa.
$$
Two independent observations would instead have cost $2\kappa$. The rate is independent of the fixed nonzero separation, even when it is very small. It is not the decay rate for deterministic MRB values at finite height.

The transition is at $t\asymp r^{-2}$. More precisely, let $t_r r^2\to\tau\in\mathbb R$. Define
$$
 \Psi_\tau(s)=\int_0^\infty
 \log I_0\!\left(c s x^{-3/4}|1+e^{i\tau\sqrt{2\pi x}}|\right)\,dx ,
 \qquad
 I_\tau=\max_{s\ge0}\{2s-\Psi_\tau(s)\}.
$$
The two-time cost tends to $I_\tau$. At zero separation $I_0=\kappa$; as $|\tau|\to\infty$ it tends to the fixed-separated value. With $s_0=\frac12(3/(4C))^3$, the small-lag onset is
$$
 I_\tau=\kappa+(\pi/4)s_0^2|\tau|+O(\tau^2).
$$
This is a double-exceedance rate at scale $r^{-2}$, distinct from the [local excursion process under a sampled exceedance](https://github.com/eliottcassidy2000/math/commit/6a2e204d6bad475080056b4e9eb1c8068206f7c3) at scale $r^{-6}$.

## The two-time log-moment limit

The angular average is $I_0(z)=(2\pi)^{-1}\int e^{z\cos\theta}d\theta$. Write $F(z)=\log I_0(z)$ for $z\ge0$; the series or angular integral gives $0\le F(z)\le\min(z,z^2/4)$. Independence gives
$$
 r^{-4}\log\mathbb E e^{r^3(uX(0)+vX(t_r))}
 = r^{-4}\sum_{j\ge0}F\!\left(c x_j^{-3/4}|u+v e^{i t_r r^2\sqrt{2\pi x_j}}|\right),
 \quad x_j=(j+1/2)/r^4.
$$
The small-$x$ part below $\epsilon$ is $O_{u,v}(\epsilon^{1/4})$; the large-$x$ tail above $A$ is $O_{u,v}(A^{-1/2})$, uniformly in the phases. When $t_r r^2\to\tau$ the remaining compact Riemann sum gives the integral with $u,v$ in place of $s,s$.

For fixed $t\ne0$, the sum first differs from its continuously oscillatory integral by $o(1)$ on such a compact interval: the phase derivative is $O_t(r^2)$, while the mesh is $r^{-4}$, and $F$ is Lipschitz. Then the phase becomes uniform in the integral. Approximate the integrand uniformly by a trigonometric polynomial in its angular variable, and use $y=\sqrt{x}$ to see every nonconstant Fourier term tend to zero. Thus the fixed-gap log-moment limit is
$$
 \int_0^\infty\mathbb E_\Theta F(c x^{-3/4}|u+ve^{i\Theta}|)\,dx
 = C\,\mathbb E_\Theta|u+ve^{i\Theta}|^{4/3}.
$$
The last equality rescales $x$ for each fixed angle. The same limit holds for $t_r r^2\to\infty$ in absolute value provided $|t_r|=o(r^2)$, which is sufficient for the compact mesh comparison.

The limiting two-variable functions are differentiable and convex. Differentiability under the integral follows from a near-zero bound $F'(z)=O(z)$, the global bound $F'(z)\le1$, and the fact that the radial function is smooth at a zero complex argument. For symmetric tilt $u=v=s>0$ the two derivatives coincide, each one half the diagonal derivative. The diagonal derivative increases strictly from zero to infinity: $F''$ is the strictly positive variance of the tilted cosine and $F'$ increases to one. For finite $\tau$, the eventual integral of $x^{-3/4}|1+e^{i\tau\sqrt{2\pi x}}|$ diverges (change to $y=\sqrt x$ and use periodic subintervals on which the cosine stays away from zero), so monotone convergence gives the required unbounded derivative. The fixed-gap homogeneous formula plainly has the same property.

## Recovering the event rate

Chernoff gives the upper bound from a common tilt $s$. For the lower bound, pick $s$ so the diagonal derivative is $2(1+\eta)$, with $\eta>0$. Under exponential tilt by $r^3s(X(0)+X(t_r))$, the normalized pair converges in probability to $(1+\eta,1+\eta)$. To prove this it suffices to perturb each tilt coordinate slightly in the two directions and apply Chernoff; differentiability of the limiting log-moment function makes those errors exponentially small. A fixed small box around this tilted limit lies inside the desired double exceedance. Undo the tilt in that box and let $\eta\downarrow0$. This gives precisely the asserted maximum formula, with either log-moment limit.

For the fixed nonzero gap the diagonal is $C s^{4/3}2^{4/3}\mathbb E|\cos(\Theta/2)|^{4/3}$. The elementary Legendre transform and beta integral give the displayed factor $5.13062986\ldots$. As a quick strict comparison, Jensen yields $\mathbb E|\cos(\Theta/2)|^{4/3}<2^{-2/3}$, so the cost is even strictly larger than $4\kappa$. The identity comes from sharing phases, not from the two values becoming independent.

For the small-$\tau$ expansion use $F(z)=z^2/4+O(z^4)$. The derivative of $F(\sqrt{w})-w/4$ is $O(\min(w,1))$, by the power series at zero and the bounded angular derivative at infinity. Hence on a compact set of $s$'s the nonquadratic part of $\Psi_0(s)-\Psi_\tau(s)$ is $O(\tau^2)$: use
$$
 x^{-3/2}(1-\cos(\tau\sqrt{2\pi x}))\min(x^{-3/2},1)
 \ \ll\ \tau^2 x^{-1/2}\min(x^{-3/2},1)
$$
as an integrable majorant. The quadratic part is exactly
$$
 \frac{c^2s^2}{2}\int_0^\infty x^{-3/2}(1-\cos(\tau\sqrt{2\pi x}))\,dx
   =\frac\pi4 s^2|\tau|,
$$
using $\int_0^\infty(1-\cos w)w^{-2}dw=\pi/2$. The unperturbed objective is strictly concave near its unique maximizer $s_0$. Uniform convergence and convexity bound all nearby maximizers in a fixed compact interval; the quadratic curvature there and the Lipschitz perturbation $s^2|\tau|$ give the displayed $O(\tau^2)$ remainder in the optimal value. For $|\tau|\to\infty$, repeat the same phase-averaging proof on compact $x$-intervals; convexity again keeps the optimizers in a fixed interval, proving the separated limit.

## More fixed times

For fixed times $t_1,\ldots,t_k$, the same computation on a compact $x$-interval averages over the closure of the one-parameter orbit of $(t_2-t_1,\ldots,t_k-t_1)$ in the phase torus. In particular rationally independent gaps give the cumulant $C\mathbb E|\sum_i u_i e^{i\Theta_i}|^{4/3}$ with independent uniform phases. Symmetry then gives exact equal-threshold cost $\kappa k^4/(\mathbb E|\sum_i e^{i\Theta_i}|^{4/3})^3$, by the same common-tilt lower bound. For any distinct fixed times, even when their gaps have relations, the orbit phases have pairwise orthogonal characters, so Jensen and the common tilt still give the lower bound $k^2\kappa$ on the joint cost. This gives a precise distinction between matching two observations, where any nonzero gap suffices, and matching many, where time-gap relations can remain visible.

~~~js
// The exact constant is the beta integral above. Midpoint check of its ratio.
for(const n of [1000,10000,100000]){
 let a=0;
 for(let j=0;j<n;j++)a+=Math.abs(Math.cos(Math.PI*(j+0.5)/n))**(4/3);
 a/=n;
 console.log({n,mean:a,costRatio:1/a**3});
}
~~~
