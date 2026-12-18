# The continuum deadline prior and its sharp mode of stability

The [geometric-menu capacity](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md) converges to log(1+T/e), where T is the total log-mass span. The continuous deadline channel actually attains that value. Its unique optimal input is uniform in log mass in the interior, with **two different atoms at the endpoints**. Near-optimal capacity controls the input in Wasserstein distance, but not in total variation.

Normalize the minimum mass to 1, the maximum to exp(T), and suppose T>0. The input u is in [0,T]. Merge all output events below the minimum into an atom denoted 0. For a deadline u, the output P_u has atom exp(−u) at 0 and density exp(v−u) at 0<v≤u; this is the continuous version of the [nested-channel conditioning](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md). Write Z=1+T/e. The optimal measures are
```
π* = ((1−1/e) δ_0 + (1/e) du + (1/e) δ_T)/Z,
Q* = (δ_0 + (1/e) dv)/Z .
```
Integrating the kernel against π* gives Q*: for v>0 the weighted tail from v to T gives density 1/(eZ), and the remaining mass is 1/Z. For each u,
```
KL(P_u || Q*) = log Z − u + ∫_0^u (1+v) exp(v−u) dv = log Z .
```
The integral equals u by differentiating v exp(v). Averaging this equality with any input π gives the exact deficit identity C−I(π)=KL(Q_π||Q*), C=log Z. There are no divergent terms because the row densities relative to Q* are uniformly bounded.

## How stable is the prior?

Let k_π(v) be the output density on (0,T). Integrating the weighted tail formula once gives
```
Pr_π(U>u)=k_π(u)+∫_u^T k_π(v)dv
```
for almost every 0<u<T. Indeed the first term supplies exp(u−v) times each input mass above u, and the integral supplies the complementary 1−exp(u−v). Thus the output determines the entire input (including endpoints), so the maximizing prior is unique. Integrating the absolute difference of the two input tails and using Pinsker gives, in log-mass coordinates,
```
W₁(π,π*) ≤ (1+T) ||k_π−k_*||₁ ≤ (1+T) sqrt(2(C−I(π))).
```
The square-root order is sharp at fixed T: shift a small mass ε from the first endpoint of π* to the last. The Wasserstein distance is Tε; the output density ratio changes by a bounded, nonzero, mean-zero perturbation of size ε, so its KL divergence is a strictly positive constant times ε²+O_T(ε³).

Total-variation stability fails even for exactly optimal priors on each finite menu. Take the optimal priors on successively finer geometric grids. Their mutual informations converge to C by the [exact menu formula](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md), but each prior misses all the continuous mass of π* off its grid, at least T/(e+T) in total variation. Thus capacity compression can retain information and approximate the optimal log deadline in transport without approximating its prior in total variation.

This concerns a fixed synthetic nested law, not the distribution of prime gaps.
