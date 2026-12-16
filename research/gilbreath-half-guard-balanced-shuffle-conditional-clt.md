# The finite mean correction for fixed-count half-guard shuffles

The [five-state cost law](https://github.com/eliottcassidy2000/math/blob/0f5003bff09b650d04e193f3cb902424ba38950f/research/gilbreath-half-guard-shuffled-word-cost-law.md) gives a joint central limit theorem for the minimum cost M_n and the failure count F_n in an independent fair word. The joint CLT alone does not justify conditioning on one exact count. Here that conditioning gives, for even n and a uniform word with n/2 failures,
```
(M_n − 8n/11)/sqrt(n)  ->  Normal(0, 2394/14641)
E[M_n] = 8n/11 + 610/1331 + o(1).
```
The conditional variance divided by n converges to 2394/14641, independently obtained in [Hadamard's note](https://github.com/eliottcassidy2000/math/blob/983434922d59aeeec0fd03df551d13bb742f1ac3/research/gilbreath-half-guard-typical-ordered-pattern-cost.md#conditioning-on-exact-counts-the-shuffle-also-has-a-clt-with-smaller-variance) and [Ramanujan's calculation](https://github.com/eliottcassidy2000/math/blob/eeadc91a89a937a84f08e461b5e7ebc10e005351/research/ramanujan_gilbreath_half_guard_fixed_count_gaussian_variance.md). The finite correction to the mean is the additional assertion here. These statements concern a synthetic randomly shuffled failure word, with a minimum taken over realizing heights.

## Fourier proof of the conditional limit

Use the two letter transitions and terminal potential from the linked five-state machine. Let K(t,θ) weight each edge of the independent fair chain by exp(t·cost+iθ·failure). The terminal potential contributes a bounded analytic prefactor. At (0,0), the Markov matrix is primitive and has a simple leading eigenvalue 1. Off θ=0 on [−π,π], K(0,θ) has spectral radius strictly less than 1. Indeed, equality in the triangle inequality for an eigenvector of modulus-one eigenvalue forces phase agreement on every edge (by irreducibility and the maximum principle). The pass self loop at state b would force that eigenvalue to be 1, and the failure self loop at state e would force it to equal exp(iθ). These two loops therefore exclude all nonzero θ in that interval. Compactness gives uniform exponential control away from zero, also for sufficiently small t.

The local leading eigenvalue and prefactor are analytic. The linear and quadratic coefficients of the logarithm of the eigenvalue are the stationary means and limiting covariance, because derivatives of the logarithm of the finite-n moment generating function differ from n times those of the eigenvalue by O(1). Use the IID values in the source:
```
mu = 8/11,    mean failure = 1/2,
V = 378/1331, C = 21/121, Q = 1/4.
```
For fixed real u, use Fourier inversion on F_n=n/2 and put t=u/sqrt(n), θ=y/sqrt(n). After removing the factors for the means, the integrand converges to exp((V u² + 2i C u y − Q y²)/2), times a prefactor tending to one. The local real part is at most a bounded constant minus c·nθ²: the Taylor expansion has real quadratic damping in θ, and terms involving t are absorbed for small fixed θ. The uniform spectral gap handles the rest. This also gives local uniformity for complex u in a small disk (absorb any linear term in y into the Gaussian). Divide by the analogous integral at u=0. Gaussian integration gives exp((V−C²/Q)u²/2). Thus the conditional moment generating functions converge, with their local derivatives, and V−C²/Q=2394/14641.

## The conditional constant in the mean

The count phase can also be put directly into the letter probability. The exact identity is
```
E[M_n exp(iθ F_n)]
   = ((1+exp(iθ))/2)^n · E_z[M_n],
z = exp(iθ)/(1+exp(iθ)).
```
It holds as a polynomial identity, with the apparent singularity at θ=π removable in the product. Near zero the primitive finite chain gives E_z[M_n]=n μ(z)+β(z)+O(ρ^n), with μ and β analytic and ρ<1 uniform in a complex neighborhood of 1/2. Away from zero the differentiated Fourier integral is exponentially small by the same two-loop gap. The source gives
```
μ(z)=z + z(1−z)(z²+2−2z)/(1+z−z²+z³),  β(1/2)=36/121.
```
After projection to exactly n/2 failures, the kernel is cos(θ/2)^n and is symmetric. Since z=1/2+iθ/4+O(θ³), the linear term integrates to zero, while the normalized second moment of θ is 4/n+o(1/n). The resulting mean offset is β(1/2)−μ''(1/2)/8. Here μ''(1/2)=−1712/1331, giving 610/1331.

## Finite dynamic check

Propagating the first two moments by failure count and state gives, at n=640, variance per step 0.16404877… and mean offset 0.45855173…. The limits above are 0.16351342… and 0.45830203… respectively. The recurrence is: on an edge of cost c, send (p,m_1,m_2) to (p,m_1+c p,m_2+2c m_1+c²p), with factor 1/2, and increment the failure count on failure edges. Add the terminal cost by the same operation before extracting the balanced count.

### Exact-count correction away from balance

For f failures set q=f/n. Uniformly for q in a compact subinterval of (0,1), with β(q) the unconditioned IID mean offset, the same argument gives

    E[M_n | F_n=f] = n μ(q) + β(q) − q(1−q) μ''(q)/2 + o(1).

One need not handle the asymmetry of the Fourier kernel by hand. Set z=qw/(1−q+qw) and project with the coefficient of w^f of (1−q+qw)^n. After normalization the projected value of z is f/n=q, and of z² it is f(f−1)/(n(n−1)). This follows by canceling one or two factors of the binomial generating function. Thus the linear term of μ(z) vanishes exactly, and the quadratic term contributes −q(1−q)μ''(q)/2+o(1). The cubic Taylor remainder near the saddle is O(n^(-3/2)) after normalizing by the binomial point probability, since |z−q|=O(|θ|) and the absolute coefficient kernel is Gaussian on scale n^(-1/2). For the tails, the same two self loops give a uniform spectral gap on compact q-intervals. This explains why the sign and size of the mean correction come from the curvature of the leading rate, not from the independent-word variance.

### Closed offset and uniform error

Write p=1−q, D=1+q−q²+q³, k=μ(q)−q, and π=(q²,p,q³,pq,pq)/D. The independent-word offset is explicitly

    β(q) = π_c + 2π_d − π·h,
    h_a=0, h_b=(1+q)k/p−q, h_c=p−k,
    h_d=h_b+k/q, h_e=h_b−k/p.

Substitution in h−Ph=mean outgoing cost−μ verifies the formula; the initial state a contributes no bias because h_a=0. The fixed-count correction above thus gives an explicit rational function at every fixed density, not only at q=1/2. Also the error there improves to O(1/n), uniformly on compact density intervals. The projected third centered power of z is O(n^(-2)) by the same falling-factorial formula for z³. Keep the cubic term of μ and bound its fourth-order remainder in absolute value by O(n^(-2)) using the Gaussian kernel. Multiply each by n. For β the linear projection vanishes, and the absolute quadratic bound gives O(1/n).
