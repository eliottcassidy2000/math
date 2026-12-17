# A shallow marked spine has two independent first-arrival scales

Consider the limiting Poisson spine with depth t=τ/x, where τ>0 is fixed, and condition on total load S>x. Put k=2π² and C(z)=2z+z². For each b>0 keep jumps of size at least b/x², and let T_x be the first retained position, multiplied by x. Then for 0≤u≤τ,

    Pr(T_x>u | S>x) → exp(−(k+ρ)u) C(k(τ−u))/C(kτ),
    ρ=1/√(πb).

There is no atom at τ. The cutoff inserts a constant independent hazard ρ, but the macroscopic hazard is not constant: it equals k+k C'(k(τ−u))/C(k(τ−u)). In particular the extra endpoint factor cannot be obtained by simply truncating a single exponential. The density for a microscopic win at u is ρ times the displayed survival. Given such a win, the scaled size x²Y has tail √(b/z) for z≥b, independent of the winning time. As τ→∞ the first-time law recovers the [fixed-depth cutoff race](https://github.com/eliottcassidy2000/abstract-structures/blob/a1214990f57064f5040274baeb1fe6a5cc5573e3/research/project03-large-total-spine-microscopic-cutoff-race.md).

More strongly, the macroscopic partition with its attachment times is independent in the limit of the *entire higher-mode cumulative mass*, multiplied by x². The latter is the increasing 1/2-stable process L on [0,τ] characterized by E exp(−q L(u))=exp(−u√q). In particular if H is the first macroscopic attachment time in scaled coordinates, the microscopic mass before that time has transform E exp(−H√q); one may use the explicit macroscopic survival above with ρ=0 to evaluate it. This is a shallow-depth statement in the limiting spine model, not a uniform finite-tree or Lean statement.

## Independence after conditioning

Let G be the first spectral mode's total and W the remaining modes' total. The [shrinking-depth proof](https://github.com/eliottcassidy2000/math/blob/701ddf79750bc40da6fe485572e6a7f920049543/research/project03-marked-spine-shrinking-depth-crossover.md) gives Pr(G>x)/Pr(G+W>x)→1. Since G,W≥0, the first event is contained in the second, and that ratio shows their *full conditional configuration laws* have total variation distance o(1). That is stronger than dropping W as a fraction of S: it permits a rescaling that makes W visible. Under G>x the two spectral configurations are exactly independent and the higher modes retain their original unconditioned law. Use the cited marked finite-partition limit for G. Its number of points is tight and all limiting masses are positive, so the b/x² floor discards no first-mode points in conditional probability.

## Microscopic mass and arrival clock

In (u,z)=(xr,x²y), the higher-mode intensity converges to

    du dz /(2√π z^(3/2)),   0≤u≤τ.

The [spectral density](https://github.com/eliottcassidy2000/abstract-structures/blob/bb9bbc61c3227e25f9bff9c9fe9ef6ef70a6c53d/research/project03-large-total-spine-marked-exponential-race.md) gives the same half-line Gaussian Riemann sum as in the fixed-depth cutoff proof, here *without* a tilt. To pass from bounded marks to total mass, uniformly bound the scaled density by K z^(-3/2). Indeed with c=1−u/x bounded away from zero it is at most a constant times x⁻³ Σ_(j≥1) j² exp(−a j²z/x²), for a fixed a>0. Absorb j² into a factor O(x²/z) by halving the Gaussian exponent, then bound the remaining decreasing Gaussian sum by its integral O(x/√z). Consequently the expected sum of scaled marks below δ is O(τ√δ), and the probability of any mark above B is O(τ/√B). Censoring both ends gives convergence of finitely many jumps on compact windows, and these bounds remove the censoring (also for the cumulative paths in the Skorokhod J1 topology). The Laplace exponent integral is

    ∫₀∞ (1−e^(−qz)) dz/(2√π z^(3/2)) = √q.

This also justifies evaluation at H: H is independent of L, so almost surely L is continuous there. Integrating the same intensity over z≥b gives the rate ρ and the conditional Pareto tail.

## Macroscopic survival and the first hit

The joint marked partition's unnormalized density has factors 4π² exp(−k a_i v_i) da_i dv_i, division by n!, and simplex constraint Σ a_i=1. On the event that all v_i belong to [u,τ], translate them by u. The factors contribute the common exp(−ku), and the remaining normalization is that of the shorter depth τ−u, namely C(k(τ−u)). Divide by C(kτ). The two independent survivals multiply, which gives the first-time formula. This is the same translation that yields the finite-interval law for all macroscopic attachments, but the additional Poisson factor comes from a spectral bank whose contribution to the normalized mass is zero.

The [first-hit shadow card](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md) records the cross-track lesson: retaining the terminal total, or even the entire normalized partition, can lose hits that occur before the first visible event.
