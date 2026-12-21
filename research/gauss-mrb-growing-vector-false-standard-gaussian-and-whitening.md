# The growing prime-tail vector needs logarithmic whitening

This extends [Hardy's growing Legendre window](https://github.com/eliottcassidy2000/math/blob/4092d3beac3f6d9c220dc30091a406396aa53f49/research/hardy-mrb-growing-legendre-prime-tail-window.md), not the full nonlinear MRB twist. Write Z=(Z_P(L_j))_{j<r} for the original random-sign prime probes of the Lebesgue-orthonormal shifted Legendre polynomials. Put w(u)=log P/(log P-log u) and define the deterministic continuum covariance S_0=(integral w L_i L_j du), rather than replacing w by 1. Let S be the actual covariance.

## A Gaussian approximation in a growing Euclidean metric

For any r in Hardy's regime with covariance norm bounded and the least eigenvalue of S_0 bounded below, 
    W_1(S_0^(-1/2) Z, N(0,I_r))
       <= C [r (log P/P)^(1/6) + r^(5/2) eta(P)].
Therefore this distance tends to zero for r=floor(exp(c sqrt(log P))) with c<2/15 under the same [Chebyshev estimate](https://arxiv.org/abs/2211.00840). The whitening uses only the known continuum weight, not a prime-dependent numerical Gram inversion. This is Wasserstein-1, not a density or total-variation assertion for the whitened law.

Proof: the Legendre bound sup_u sum_{j<r}|L_j(u)|^2 <= r^2 gives max norm of a single vector coefficient v_p bounded by r sqrt(log P/P). Their squared norms sum to tr(S)=O(r). Thus sum ||v_p||^3 = O(r^2 sqrt(log P/P)), including after the bounded whitening. Smooth an arbitrary 1-Lipschitz Euclidean test by an isotropic Gaussian of standard deviation delta. The approximation costs delta sqrt(r) at either endpoint. Its third derivative in any unit direction is O(delta^-2) independently of r: after smoothing in the perpendicular variables, differentiate the one-dimensional Gaussian twice against the bounded first derivative of the Lipschitz function. Replace each sign by a standard Gaussian via Taylor to order two; summing remainders costs O(delta^-2 sum ||v_p||^3). Finite cutoffs and L2 convergence justify the infinite replacement. Optimize delta to get O(r (log P/P)^(1/6)) against the normal with the true covariance. By Hardy's partial summation with the weight retained, ||S-S_0||op <= 12 r^2 eta(P). Coupling two normals by the same normal vector gives O(sqrt(r)||S_0^(-1/2)(S-S_0)S_0^(-1/2)||op), using the scalar spectral estimate around the identity. This gives the second error.

## The unwhitened standard normal is actually asymptotically singular in TV

If r/log(P)^2 -> infinity and r^2 eta(P)=o(1/log P), then
    TV(Law(Z), N(0,I_r)) -> 1.
Each shifted Legendre square is symmetric under u->1-u, so exactly half of its integral lies below 1/2. There, 1-w >= log(2)/(log P+log 2). Consequently r-tr(S_0) >= r log(2)/(2(log P+log 2)), and the prime error in the trace is at most 12 r^3 eta(P), smaller than this deficit. Both squared-length variances are O(r): twice the Gaussian dimension for N(0,I_r), and at most 2 tr(S^2) for the sign vector (expand the independent Rademacher fourth moments). But the means differ by order at least r/log P, much larger than sqrt(r). A single squared-radius threshold halfway between the means separates the two laws with probability tending to one. In particular the separation occurs at any fixed c>0 in Hardy's subexponential window c<1/6, despite uniform Gaussian convergence of every one-dimensional projection. The accumulated deterministic log weight, not non-Gaussian prime noise, is responsible for this failure of the unwhitened joint model.
