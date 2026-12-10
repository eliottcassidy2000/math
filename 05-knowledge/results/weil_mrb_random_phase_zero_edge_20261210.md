# The MRB random-phase limit has a sharp expected zero edge

December 10, 2026. The [periodic microtime limit](https://github.com/eliottcassidy2000/math/commit/f08488a5e71ce340201b1e9135822e3171efd142) is a random Fourier–Laplace series. Its expected zero measure has an exact right-hand support endpoint in the open scaling half-plane. The mass just below that endpoint is positive but decays faster than every power of the strip width. The argument uses a one-phase logarithmic average, not a Gaussian covariance formula.

Absorb the phases of the deterministic coefficients into the independent uniform circle variables, and write the field conditional on \(X=x\in(0,1]\) as
$$
Y_x(w)=x^{1/4}\sum_{j\ge0} b_j U_j e^{-w\lambda_j/\sqrt x},
\qquad \lambda_j=\sqrt{c_j},\quad b_j=|a_{c_j}|>0,\quad
\lambda_0<\lambda_1<\cdots.
$$
Here \(c_j\) lists the positive active saddle frequencies. Put
$$
r_j(v)=\frac{b_j}{b_0}e^{-(\lambda_j-\lambda_0)v},\qquad
B(v)=\sum_{j\ge1}r_j(v).
$$
The series and its derivatives converge locally uniformly for \(v>0\). For a nonzero periodic mean-zero twist at least one infinite arithmetic progression of saddles is active, with \(b_j\) on that progression a positive constant times \(c_j^{-3/4}\). Thus \(B(0+)=\infty\). Since \(B\) is strictly decreasing to zero, there is exactly one \(v_*>0\) with \(B(v_*)=1\).

## Conditional Jensen function

For \(s=\operatorname{Re}w>0\), the expected logarithm conditional on \(x\) is independent of \(\operatorname{Im}w\). Integrating first over \(U_0\) and applying the single-circle Jensen identity gives
$$
J_x(s)
=\tfrac14\log x+\log b_0-\lambda_0s/\sqrt x+H(s/\sqrt x),
\qquad
H(v)=\mathbb E\log^+\left|\sum_{j\ge1}r_j(v)U_j\right|.
$$
To justify the expected distributional Laplacian, the centered logarithm has uniformly bounded absolute expectation when \(s\) lies in a compact subinterval of \((0,\infty)\): the tail radius is bounded by \(B(s)\), and the negative part of \(\log|U_0+z|\) has uniformly bounded mean in \(z\) (the small-ball arc length is \(O(\epsilon)\), uniformly for \(0<\epsilon<1/4\)). The remaining affine terms are integrable over \(x\), including \(x^{-1/2}\) and \(\log x\). Therefore the expected zero measure, counting multiplicity, is \((2\pi)^{-1}J_x''(ds)\,dt\) conditionally, with \(t=\operatorname{Im}w\). This follows by integrating the usual local identity \(\Delta\log|Y|=2\pi\sum_{\zeta}\operatorname{ord}_\zeta(Y)\delta_\zeta\). In particular \(H\) is convex (take \(x=1\)).

For \(v\ge v_*\), the triangle inequality gives \(H(v)=0\). If \(v<v_*\), choose sufficiently many initial tail terms so that their total radius minus the remaining radius exceeds 1. The event that the selected phases lie in a sufficiently small common arc then gives a modulus strictly above 1 with positive probability. Hence \(H(v)>0\). Convexity and the exact vanishing imply that \(H''\) charges every interval \((v_*-\delta,v_*]\), as otherwise \(H\) would extend its zero affine piece to the left, except potentially for an atom at the endpoint. The estimate below also excludes that atom. Hence the conditional expected zero edge is \(s=\sqrt x\,v_*\). Above this edge every realization is zero-free by first-term dominance.

Unconditionally the nonaffine part of the Jensen function is \(\overline H(s)=\int_0^1 H(s/\sqrt x)\,dx\). It is positive for every \(s<v_*\), because \(x>(s/v_*)^2\) has positive measure, and is zero for \(s\ge v_*\). Thus the unconditional expected edge is exactly \(v_*\).

## The expected mass is flat at the edge

Fix any \(m\ge2\). In a left neighborhood of \(v_*\), the first \(m\) tail radii are bounded below by a positive constant depending on \(m\), and \(B(v)-1=O(v_*-v)\). If the tail sum \(Z\) has \(|Z|>1\), let \(\phi=\arg Z\). Its phase deficits obey
$$
\sum_{j\ge1} r_j(v)\bigl(1-\cos(\arg U_j-\phi)\bigr)
=B(v)-|Z|\le B(v)-1.
$$
All the first \(m\) tail phases must therefore be within \(O_m(\sqrt{v_*-v})\) of a common direction. Conditional on the first such phase, the other \(m-1\) independent phases must each fall in an arc of that order. The event has probability \(O_m((v_*-v)^{(m-1)/2})\), and on it \(\log|Z|\le\log B(v)=O(v_*-v)\). As \(m\) is arbitrary, \(H(v_*-\delta)=O_K(\delta^K)\) for every \(K>0\). The same is true of \(\overline H\), since for \(s=v_*-\delta\) its integrand is either zero or at an argument between \(s\) and \(v_*\).

For any of these convex corrections \(h\) with endpoint \(r\), convexity gives \(h''((r-\delta,\infty))\le h(r-2\delta)/\delta\): compare the right slope at \(r-\delta\) with the secant from \(r-2\delta\), and use the zero right slope beyond \(r\). Thus the conditional and unconditional expected numbers per unit imaginary length in the last \(\delta\)-strip are positive and \(O_K(\delta^K)\) for every \(K\), and the boundary line itself has zero expected mass.

For alternating MRB, the endpoint is the unique root of
$$
\sum_{j\ge1}(2j+1)^{-3/4}
\exp[-v_*\sqrt\pi(\sqrt{2j+1}-1)]=1,
$$
numerically about \(0.2678634\). The monotone tail after index \(N\) is at most
\(e^{v\sqrt\pi}e^{-v\sqrt\pi\sqrt{2N+1}}/[v\sqrt\pi(2N+1)^{1/4}]\), by integration after \(y=\sqrt{2t+1}\). These are statements about the limiting random field. They neither locate a particular zero of the original deterministic deformation nor assert convergence of its expected zero counts.
