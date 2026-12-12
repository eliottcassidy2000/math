# Fixed sign balance turns the tournament triangle clock into a Brownian bridge

[Ramanujan's free-sign law](./ramanujan_signed_double_triangle_ledger_brownian_exit_limit_20261212.md) mixes over all terminal sign sums. Fix instead an admissible terminal sum s_n with s_n/sqrt(n)->x, and sample uniformly among transitive-base words with that sum. For the switched-base cyclic triangle count C_n,

    (C_n - binom(n,3)/4)/n²  =>  1/8 - Q_x,
    Q_x = (1/2) integral_0^1 [bridge(t)+x(t-1/2)]² dt.

Writing w=sqrt(z), its full transform is

    E exp(-z Q_x) =
      sqrt(w/sinh(w)) * exp[-(x²/2)((w/2)coth(w/2)-1)].

In particular E Q_x=1/12+x²/24 and Var Q_x=1/180+x²/720. At exact balance the limit is not the unconditioned exit time. Along dyadic n the result still holds **inside the prevalent full integer Smith fiber**, since the bad-word proportion within each fixed central inventory is O_x(n^-1/2). This is a statement about a marked sign word, not uniform sampling of unmarked classes with a word inventory that depends on the marked seam.

## The bridge and its transform

The exact prior identity is C_n - binom(n,3)/4 = n²/8 - (1/2) sum_(k=0)^(n-1) (S_k-S_n/2)². Under fixed terminal sum, the interpolated walk divided by sqrt(n) converges to bridge(t)+xt. For finite-dimensional distributions this follows directly from the binomial local central limit theorem applied to each of the finitely many increment blocks, taking the quotient by the terminal mass. Tightness on [0,3/4] follows from the unconditioned walk since the conditioned restriction has density bounded by a constant: its numerator is the remaining walk's maximal endpoint probability O(n^-1/2) and its denominator is asymptotic to a positive constant times n^-1/2. Reverse the increments for tightness on [1/4,1]. The quadratic Riemann sum is a continuous functional of the interpolated path at continuous limits.

For the transform, view the path in Q_x as a unit-time bridge from a=-x/2 to b=x/2. The Feynman–Kac harmonic-oscillator kernel (compare [the Brownian bridge kernel identity](https://arxiv.org/pdf/math-ph/0306012#page=16)) gives the ratio of the kernel with potential (z/2)t² to the free transition density. The former kernel is

    sqrt(w/(2π sinh w)) exp[-w((a²+b²)cosh w-2ab)/(2 sinh w)].

Substitution of the endpoints yields the formula. Its first two logarithmic derivatives give the moments. As a check, Gaussian averaging over x gives 1/cosh(w/2) exactly, reproducing the exit-time law. At finite n, exchangeability gives E[sign_i sign_j | s]=(s²-n)/(n(n-1)), hence the exact conditional triangle mean is (n-2)(n²-s²)/24. It agrees with the limiting centering and was checked on all 32,760 words of orders three through fourteen.

## Smith prevalence survives exact conditioning

The [unconditioned dyadic Smith prevalence proof](./ramanujan_signed_double_dyadic_base_almost_all_same_smith_20261212.md) reduces the obstruction to vanishing of a signed sum with distinct coefficients in F_p. Dividing its unconditional error by the probability of exact balance would give no decay. Instead keep the inventory in the Fourier integral.

Let a_i be distinct residues modulo p, let Y_i be fair independent 0/1 variables, and put K=sum Y_i, V=sum a_i Y_i mod p. Fourier inversion bounds each joint atom of (K,V) by

    (1/p) sum_ξ integral_0^1 exp[-c Q(t,ξ)] dt,
    Q(t,ξ)=sum_i ||t + a_i ξ/p||²,

where ||u|| is distance to the nearest integer. Minimize in t and denote the minimum by q(ξ), attained at t0. The triangle inequality gives n||t-t0||² <= 2Q(t,ξ)+2q(ξ) <= 4Q(t,ξ). Combining this bound with Q>=q and integrating gives an upper bound O(n^-1/2) exp[-c' q(ξ)] for the integral.

At level m0=n/(4π²), q(ξ)<=m0 implies |sum_i exp(2πi a_i ξ/p)|>=n/2: use the minimizing t to rotate all the phases and take real parts. Orthogonality of the distinct residues bounds the level set by 4p/n. If T_u={ξ:q(ξ)<=u}, then k T_u is contained in T_(k²u), by using the sums of the optimal t values and the wrapped Euclidean triangle inequality. For k=floor(sqrt(m0/u)) use Cauchy–Davenport, exactly as in the unconditioned argument, to bound |T_u| by 1+O(p sqrt(u)/n^(3/2)) for u<=m0 (bounded small n can be absorbed into the constants). Integrating the level bound against an exponential gives

    sup_(k,v) P(K=k,V=v) = O(n^-1/2) * O(p^-1+n^-3/2).

For |2k-n|<=C sqrt(n) the denominator P(K=k) is bounded below by a C-dependent positive constant times n^-1/2. Thus the **conditional** concentration retains O_C(p^-1+n^-3/2). At dyadic n the exceptional Smith primes p are all 1 mod 2n, and the evaluation uses distinct coefficients a_i=r^i; replacing Bernoulli bits by signs merely applies an invertible affine change to V. The earlier prime count gives O(n) possible primes and reciprocal sum O(log(n)/n). Their conditional union probability is O_C(n^-1/2). Conditioning further on absence of those exceptions changes the fixed-inventory law by o(1), proving the Smith-fiber version.

Archive bridges: [the ordered orbit walk](https://github.com/eliottcassidy2000/math/commit/d72161a941a5192bad9791a694edefc3f214036b) suggested holding the endpoint rather than pooling walk heights; [lattice Gumbel repairs](https://github.com/eliottcassidy2000/math/commit/b2a94c3e6558b64a4efc629c2b208502fb7efb69) suggested preserving the exact integer inventory rather than a window; [prime-toggle monodromy](https://github.com/eliottcassidy2000/math/commit/3a990fe512d683517349decb2cb44a61082b788b) suggested removing a common phase before bounding the remaining oscillation.
