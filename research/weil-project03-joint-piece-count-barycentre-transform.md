# An exact joint transform for piece count and attachment barycentre

In the [critical finite marked spine](https://github.com/eliottcassidy2000/math/blob/a89cf6d357dcb04741f14e5166cb755445d0a64c/research/weil-project03-shrinking-mark-rare-load-finite-partition.md), use position coordinates in [0,d]. Let K_d count the positive pieces, and let B_d=Σ a_i v_i be their mass-weighted location. Write G_D(z)=E[z^(K_D)] for the [exact piece-count transform](https://github.com/eliottcassidy2000/math/blob/1c5641d7e3af62a99429e778ca8e5db6a3e54d15/research/heraclitus-project03-shrinking-spine-piece-count-mod-poisson.md) at window D, and Z_D=2D+D². For real s<1,

    E[z^(K_d) exp(s B_d)]
        = [Z_((1−s)d)/Z_d] G_((1−s)d)(z/(1−s)).

At complex parameters near z=1,s=0 this is an identity of analytic functions. The apparent singularity at s=1 is removable in the unnormalized product; the bounded-position observable has an entire Laplace transform. Put A=2z/(1−s). Locally uniformly near (1,0),

    E[z^(K_d) exp(s B_d)]
      = d^(A−2) (1−s)^A / Γ(A) · [1+O(1/d)].

Thus, as d→∞ **after** forming the critical limit,

    ((K_d−2 log d), (B_d−2 log d)) / sqrt(2 log d)
        ⇒ centered Gaussian with covariance [[1,1],[1,2]].

In particular the barycentre has mean 2 log d+2γ−4+O(1/d), sharpening the [direct mean law](https://github.com/eliottcassidy2000/math/blob/2792fc6c8a450f9219152b6936f64faf2045fe33/research/weil-project03-critical-barycentre-log-divergence.md), and variance 4 log d+4γ−6−2π²/3+O(1/d). The pair (K_d, B_d−K_d), centered at (2 log d,0) and divided by sqrt(2 log d), tends to two independent standard normals. So replacing each piece by its average positional contribution captures the leading mean but misses an independent fluctuation on the piece-count scale.

## Proof

At total mass one the marked simplex weight is the product of 2 exp(−a_i v_i) on v_i∈[0,d], divided by k! Z_d. Multiply each factor by z exp(s a_i v_i) and integrate over position:

    ∫₀ᵈ 2z exp(−(1−s) a v) dv
        = z/(1−s) · g_((1−s)d)(a),
    g_D(a)=2(1−exp(−Da))/a.

Multiplication over the pieces gives the exact formula, including the normalization ratio; dropping that ratio would already give the wrong mean. Analytic extension follows from the locally uniform factorial majorant for the simplex series (and defines the product for complex D). To use the count asymptotic at complex D one can avoid a complex-temperature Poisson approximation: for complex s with |s| sufficiently small, Kummer's integral for the count numerator can be analytically continued in A near 2 by integrating by parts twice. Explicitly, for the binomial-series numerator write

    H_D(A) = D/Γ(A) · exp(−D) Σ_(k≥0) D^k/k! · Γ(k+1+A)/Γ(k+2).

For A with 1<Re(A)<3, the gamma ratio equals (k+A)(k+A−1) B(k+A−1,3−A)/Γ(3−A). Summing with the beta integral gives

    H_D(A) = D/[Γ(A)Γ(3−A)] ∫₀¹ t^(A−2)(1−t)^(2−A)
      exp(−D(1−t)) [(Dt)²+2A Dt+A(A−1)] dt.

The endpoint t=1 gives H_D(A)=D^A/Γ(A)[1+O(1/|D|)] uniformly near A=2 for D in a closed subsector of Re(D)>0: near 1 expand the residual prefactor with a first-order bounded error and integrate powers of 1−t; away from 1 the error is exponentially small. This is an ordinary complex Laplace integral with branch chosen positive at real D. It proves the joint asymptotic with D=(1−s)d. Derivatives of its error remain O(1/d) on a smaller complex neighborhood. For log-moment variables z=exp(t), the leading logarithm is 2 log d (exp(t)/(1−s)−1); its Hessian at zero divided by 2 log d is the displayed covariance matrix. Taylor expansion at characteristic-function scale gives the joint central limit theorem. Differentiating the remaining term A log(1−s)−log Γ(A) gives the constants in the barycentre moments.

The calculation retains the location tilt as a change of the *window* and of the part fugacity simultaneously. It is not the distinct [fixed-depth logarithmic centre-of-mass law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b74323a64e931fa406c482c825a211fd3381cb9b/sources/fermat-project03-large-total-spine-logarithmic-center-of-mass.md), and makes no inference about finite banks, actual primes, or arithmetic Frobenius.
