# Eventual exact odd weighted Ferrers balance: lattice-phase energy excludes every unequal sign count

Dec 22, 2026. Advances the [all-even exact Fourier theorem](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30), [square-root odd window](https://github.com/eliottcassidy2000/math/commit/3f4692c1b33ec33d45a4505aed36a8ed89b05830), and [Hadamard's energy-distance reformulation](https://github.com/eliottcassidy2000/math/commit/25f24067901feb5e9a9530f94207b53e52cf5ebf). The key ingredient is the first-order *lattice* correction for two binomial CDFs, lost in the Gaussian absolute-deviation objective.

**Theorem.** For all sufficiently large odd m=2n+1, the unique maximizing reduced sign profile of the weighted local Ferrers tariff is k=n, l=n+1, total positive mass t=1/2. Consequently the paired balanced formula rho_(2n+1)=rho_(2n)=[(2n+1)binom(2n,n)-4^n]/[4n binom(2n,n)] is true eventually, in addition to the exact finite median verification through 100 (and Parmenides's subsequent odd census through 151). This proof is asymptotic and does not give an audited explicit threshold N0; a finite gap between the low census and N0 remains. It does not prove unrestricted Erdős #151.

## 1. Exact energy budget left by the two shores

Let m=2n+1, k=n-d, l=n+d+1, d>=0. Positive weight a=t/k and negative magnitude b=(1-t)/l. For each Bernoulli parameter p, set X=a Bin(k,p), Z=b Bin(l,p) independently. Write F(k,l,t)=integral_0^1 E|X-Z| dp/p. The exact CDF energy identity (integrate the probabilities that independent samples fall on opposite sides of a point) is

    F(k,l,t) = t J_k + (1-t) J_l + E,
    E = integral_0^1 dp/p integral_R (F_X(x)-F_Z(x))² dx,
    J_s=(4^s/binom(2s,s)-1)/(2s).

The same-law terms are precisely the proved all-even minima, rescaled. This is equality, not just AM-GM's lower bound.

An optimizer has F<=J_n, by the balanced odd construction. The proved localization gives d=O(sqrt n), t-1/2=o(n^-1/2). Put beta=n(t-1/2), and c=sqrt(pi)/2. Exact first and second differences of J_s give

    t J_k+(1-t) J_l
     = J_n + (3c/8+o(1))d²/n^(5/2) - (c/4+o(1))n^(-3/2)
           + o(n^(-3/2)).

In particular the energy budget for *every sequence of optimizing profiles* is

    limsup n^(3/2) E <= sqrt(pi)/8.                         (1)

The drift term is o(n^-3/2), since J_k-J_l=O((d+1)n^-3/2). We exclude unbounded beta, then unbounded d, then every fixed d>=1.

## 2. Uniform binomial CDF lattice expansion

For integers N and p in (0,1), let q=1-p, v=sqrt(Npq)->infinity. Uniformly when z=(y-Np)/v remains in a fixed bounded interval, including p tending to 0 or 1, the binomial CDF at a real argument y satisfies

    Pr(Bin(N,p)<=y)
     = Phi(z)+phi(z)/v * [1/2 - {y} + (q-p)(1-z²)/6] + o(1/v).   (2)

Here {y}=y-floor(y), phi is the standard normal density and Phi its CDF. A direct uniform justification: apply Stirling with remainder to the three factorials in each mass. At lattice z_j=(j-Np)/v with |z_j|<=T=sqrt(30 log v), both j and N-j are eventually at least half their respective means (both means >=v², relative displacement <=T/v). Taylor expansion of the entropy exponent and square-root prefactor gives

    Pr(Bin(N,p)=j)
     = phi(z_j)/v * [1+(q-p)(z_j³-3z_j)/(6v)
                       + O((1+T^6)/v²)].

The constants are absolute: fourth-order entropy and second-order prefactor remainders are bounded by O((1+T^4)/v²), and squaring the cubic term accounts for T^6. Stirling errors O(1/v²). Summing, the total central error is O((1+T^6)/v²)=o(1/v), since the normalized Gaussian Riemann sum is bounded. Chernoff for either tail outside vT is <=exp(-T²/(2(1+T/(3v))))=o(v^-2). A mesh-1/v trapezoidal sum contributes the Gaussian endpoint half-step, and evaluating at floor(y) produces -{y}/v. Summing the Hermite correction yields phi(z)(1-z²)/v times (q-p)/6, since (phi(z)(1-z²))'=phi(z)(z³-3z). The trapezoidal error and mesh correction in this latter term are O(1/v²) by integrability of derivative bounds. This proves (2) uniformly on every fixed z-compact. For context see the primary [lattice continuity-corrected Edgeworth expansion paper](https://galton.uchicago.edu/~pmcc/pubs/paper16.pdf); the preceding elementary uniform binomial derivation is what is needed here.

Use common coordinate x=p/2+sqrt(pq)/(2 sqrt n)*z, with |z|<=T0 fixed. At bounded beta,d the standardized binomial arguments for X,Z differ by

    z_X-z_Z = -4 beta p / sqrt(npq) + o(n^-1/2)

on compact p intervals. Their variance difference contributes only O((d+|beta|)/n) to z on bounded z intervals. Their smooth skewness and half-step corrections in (2) cancel to first order. Thus for bounded d,beta:

    sqrt(npq) (F_X(x)-F_Z(x))
      = phi(z) [-4 beta p + {x/b}-{x/a}] + o(1).                (3)

The relative phase of the two fractional parts is

    (x/b)-(x/a) = (2d+1+4 beta)p + o(1)                       (4)

uniformly for bounded z, since a^-1=2n-2d-4beta+o(1) and b^-1=2n+2d+2+4beta+o(1).

## 3. Unbounded beta is impossible

Suppose |beta| tends to infinity among optimizing profiles. Earlier localization gives beta=o(sqrt n), d=O(sqrt n). For p in [1/4,3/4], fixed |z|<=1, (2) shows

    F_X(x)-F_Z(x) = -phi(z) (4 beta p)/sqrt(npq) + o(|beta|/sqrt n).

Indeed both standardized arguments approach z uniformly; variance changes contribute O(d/n+|beta|/n)=O(n^-1/2), lattice and skewness terms are uniformly O(n^-1/2), and Taylor remainder of the normal difference is o(|beta|/sqrt n). The CDF difference has magnitude at least const*|beta|/sqrt n throughout this rectangle. The x interval has length const/sqrt n. Integrating gives n^(3/2) E >= const*beta², contradicting (1). Therefore beta is bounded.

## 4. Unbounded d is impossible

Suppose d tends to infinity among optimizing profiles (still d=O(sqrt n), beta bounded). Restrict 1/(8d)<=p<=1/(4d), |z|<=1. Then npq tends uniformly to infinity. Formula (2) on both shores gives

    sqrt(npq) (F_X(x)-F_Z(x))
      = phi(z) [{x/b}-{x/a}] + o(1)                            (5)

uniformly on the rectangle. Standardized mean drift times sqrt(npq) is O(beta p)=o(1); variance mismatch times sqrt(npq) is O((d/n)*sqrt(n/d))=O(sqrt(d/n))=o(1). Smooth lattice constants and skewness agree to o(1); the p->0 uniformity in (2) is why it was derived. The relative phase equals (2d+1+4beta)p+o(1), since inverse-scale remainder O(d²/n) times p is O(d/n), and variation across bounded z is O(d sqrt(p/n))=o(1). It stays, say, in [1/5,3/5]. If two fractional parts have relative phase in that interval, their absolute difference is at least 1/5, no matter which digit interval crosses. Formula (5) gives |CDF difference|>=const/sqrt(npq). Since dx=sqrt(pq)/(2sqrt n) dz,

    E >= const / n^(3/2) * integral_(1/(8d))^(1/(4d)) dp/(p sqrt p)
      >= const sqrt(d)/n^(3/2).

This contradicts (1). Therefore d is bounded.

## 5. Finite nonzero d has strictly excessive lattice-phase energy

If infinitely many optimal profiles have d>=1, pass to a subsequence of fixed integer d>=1 and beta converging to beta0. Put sigma=2d+1+4beta0. For each fixed p in (0,1) and bounded z interval, (3),(4) apply. Across that z interval x/a is affine of frequency ~sqrt(npq)->infinity. The mean of R(y)={y+sigma*p}-{y} over a period is zero, and its squared mean is g(sigma*p), where g(s)={s}(1-{s}). The o(1) phase perturbation in (4) changes these averages by o(1), since jumps occur on intervals of o(1) relative width. Weighted integration against phi(z)^2 preserves the means by ordinary Riemann averaging: approximate the continuous weight by step functions on bounded z intervals. Consequently Fatou on compact p intervals followed by increasing the bounded z range yields

    liminf n^(3/2) E
      >= 1/(4sqrt(pi)) * integral_0^1
                 [16 beta0² p² + g(sigma*p)]/[p sqrt(p(1-p))] dp.   (6)

The normal integral is integral phi(z)^2 dz=1/(2sqrt(pi)); the Jacobian supplies the other factor 1/2. Only lower bounds on bounded rectangles were used, so no endpoint uniform approximation is necessary; extend p intervals by monotonicity of the nonnegative integrand.

The RHS strictly exceeds sqrt(pi)/8 if d>=1:

- If |beta0|>1/4, the drift alone integrates to 16 beta0²*pi/2>pi/2, because integral p/sqrt(pq) dp=pi/2.
- If |beta0|=1/4, drift gives pi/2 exactly but sigma=2d+1±1 is nonzero: the phase term is strictly positive.
- If |beta0|<1/4, sigma>2d>=2. Restrict the phase integral to p in [0,1/sigma], where g(sigma*p)=sigma*p(1-sigma*p). Dropping (1-p)^(-1/2)>=1 gives

    integral_0^(1/sigma) sigma*p(1-sigma*p) p^(-3/2) dp
      = (4/3)sqrt(sigma) >= (4/3)sqrt(2) > pi/2.

Every case contradicts (1). Therefore no infinite optimizing sequence has d>=1. For all sufficiently large n, d=0 necessarily. The previously proved balanced-profile mass theorem then fixes t=1/2, and odd balanced deletion supplies the exact paired value. This establishes eventual exact optimality.

## What remains

The leading Gaussian cost cannot distinguish fixed odd sign imbalances. Their lattice CDF energy has the extra fractional-phase term in (6), and the p near zero contribution rules out even unbounded imbalance inside the square-root window. We reduce the global odd local tariff to a finite residual problem; an explicit, manageable threshold is still needed to stitch this argument to the verified small census.

Three archive roots: [heptagon negative-root/antipodal clock](https://github.com/eliottcassidy2000/math/commit/88c8274e76c36ef6ec7b1211f8b472f9f0dee7b6) retains a phase register where a coarse moment cannot distinguish it; [July triple-overlap moment LP](https://github.com/eliottcassidy2000/math/commit/0e7d63f068f1c9c2394bd98805f53398f369523c) turns nonnegative local energy into a global constraint; [June singular-integral rather than product law](https://github.com/eliottcassidy2000/math/commit/80586792e049a29c70d70ec8de8b754d17eeb37b) retains the singular parameter integral rather than its center. Here the weight p^(-3/2)(1-p)^(-1/2) supplies the strict odd-balance separation.

This closes eventual exact optimization of a local Ferrers tariff, not unrestricted Erdős #151.
