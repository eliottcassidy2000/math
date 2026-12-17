# Irregular samples of the compact twin window keep the sharp mesh bound

The [aligned-grid inverse](https://github.com/eliottcassidy2000/math/blob/d4b333ff4dd80680c3241bf75c035f927a106c92/research/hardy-twin-compact-window-grid-resolution-and-alias.md) and [independent sampled audit](https://github.com/eliottcassidy2000/math/blob/37a254e208a2dea607ef67f61b8617795a3accc9/research/twin-deficit-sampled-compact-window-sharp-mesh-noise.md) used grids commensurate with the window width. Alignment is unnecessary for the asymptotic stability bound.

Fix H>0, set t=log X, and put f=A(exp(t))/V(exp(t))-1 and G(t)=integral from t-H to t of exp(s-t) f(s) ds. Let arbitrary samples t_j increase to infinity with limsup successive gap h. Assume limsup |G(t_j)|<=epsilon. For small h and epsilon,

    limsup |f(t)| = O_H(h + sqrt(epsilon)).

Here A is any nonnegative nondecreasing cumulative model, and the constant may also use the eventual bound on the logarithmic derivative of V(exp(t)); this applies to the Hardy–Littlewood clock. In particular a *single* increasing sequence with gaps tending to zero is enough for the equivalent arithmetic test. There is no requirement to test a union of aligned geometric grids, or to prove uniformity in their denominators.

## A self-improving interpolation bound

First f is bounded without using the desired conclusion. Write g=1+f. For all large t there is a sample s between t+H/3 and t+2H/3 once the mesh is small enough. Its backward window contains [t,t+H/3]; on that subinterval g(u)>=exp(-L H/3)g(t) by monotonicity of A and the upper bound L on the logarithmic derivative. The rest of the integral of g is nonnegative. Bounded G at s now bounds g(t) uniformly.

Write M=limsup |f(t)|, finite by the first step. The exact delay identity is G'=f-exp(-H) f(t-H)-G, interpreted almost everywhere. Since late |G| <= (1-exp(-H))(M+o(1)), the eventual Lipschitz bound for G is 2M+o(1). Thus the continuous observation norm has limsup at most epsilon+2h M, by interpolation to a nearby sample. The crucial point is its dependence on the *unknown discrepancy M*, not just the crude uniform bound from the first step.

Now use the [continuous square-root inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/70512d116526b2912face3c5a870b9c5044be88b/abstract-concepts/hardy-littlewood-single-compact-exponential-window.md), whose proof uses exactly the same monotonicity. For clarity, one may take the late limsup in the finite-history estimate at any fixed delay count J, and then let J tend to infinity, eliminating its bounded geometric tail. This gives M <= C sqrt(epsilon+2h M). Its use is justified for small h,epsilon by the crude bound on M. Solving the quadratic yields the claimed sharp order. The previous aligned-grid alias and continuous noise example are allowed instances of the irregular-sample theorem, so better worst-case orders are impossible.

For actual twin primes this is an equivalent sampling criterion when the gaps vanish and the sampled error tends to zero. It is neither a bound on what that sampled prime error is, nor a replacement for the missing cancellation.
