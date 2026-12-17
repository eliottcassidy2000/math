# From a frequency band to a sharp reciprocal-window edge budget

**Status.** A paper-level transfer from the pinned split-prime identity. The sharpness model is a positive weighted lattice, not a claim about oscillations of the actual primes. No effective or discriminant-uniform error, new Lean verification, or conjecture resolution is asserted.

Let μ be a positive locally finite measure on [1,∞), let ν=c dt/t there, with c>0, and put ρ=μ−ν. Suppose the Laplace transform of ρ converges for Re z>0 and has a holomorphic continuation through the open segment z=iτ, |τ|<T, with angular frequency τ. For any b≥a→∞,

    |μ([a,b]) − c log(b/a)|
        ≤ (πc/T)(1/a+1/b) + o(1/a),

where the asymptotic upper bound is uniform in b (equivalently the limsup of the error divided by 1/a+1/b is at most πc/T). At T=∞ this says o(1/a). For finite T the coefficient is optimal in this hypothesis class at each fixed irrational ratio b/a>1.

## 1. The upper bound uses a separate guard at each edge

Use the Fourier convention exp(−2πiξt) and fix d<T/(2π). The classical Beurling bounds for sgn have type 2π with a one-sided nonnegative residual of integral 1 each, bounded by twice (sin(πu)/(πu))² off the origin. This follows from B±=H±K, |sgn−H|≤K, H odd and ∫K=1. See [Vaaler, Some extremal functions in Fourier analysis](https://doi.org/10.1090/S0273-0979-1985-15349-2). Translate, scale by d and add the two half-sign bounds for the interval. The resulting F± have Fourier support in [−d,d] and bound the **closed** indicator pointwise, even at the two endpoints: at a zero sign argument the upper Beurling bound is 1 and the lower is −1. This also works when the edges coincide. Apart from the two single points the upper and lower residuals are each a sum of two nonnegative one-edge errors, reflected at the upper edge, with integrals 1/(2d) per edge and tails O_d((1+|t−e|)^(−2)), where e is the relevant edge.

For either one-edge residual G_d(t−e), integration against ν costs c/(2de)+o(1/e). For t≥e/2 use dominated convergence after multiplying by e, translating, and using e/t≤2. The remaining t<e/2 contributes O_d(log(e)/e²). The reflected residual obeys the same estimates. In particular this price is uniform for b≥a, regardless of the length of the interval.

Holomorphy at zero and positivity give μ([1,u])=O(log(2+u)) using μ([1,u])≤exp(1)ℒμ(1/u). Consequently ρ is tempered. Choose an even real Schwartz j with its smooth Fourier transform equal to 1 on [−d,d] and supported strictly inside (−T/(2π),T/(2π)). Then j*ρ is Schwartz: on that frequency band the distributional boundary value of the Laplace transform agrees with the smooth holomorphic boundary. The identity

    ∫ F± dρ = ∫ F±(t)(j*ρ)(t) dt

follows from j*F±=F± and Fubini. For Fubini one can majorize the absolute convolution with |j| using boundedness of F± and its O((1+|t|)^−2) tails for each fixed interval. Bounds for the right-hand side are uniform in b: on t<a/2, |F±|=O_d(a^−2) by the two residual tails; on t≥a/2 the Schwartz function has arbitrarily small tail and |F±|=O(1). Thus the signed error on F± is O_d(a^−2). Sandwiching with μ≥0 now gives the coefficient c/(2d). Take the limsup with d fixed and then let d increase to T/(2π), or let d→∞ when T=∞. There is no interchange of a growing bandwidth with an uncontrolled analytic constant.

## 2. The exact obstruction is a weighted comb

Take h=2π/T and μ_h=Σ_(m≥1) (c/m) δ_(mh), omitting any finitely many points below 1. Its Laplace transform is −c log(1−exp(−hz)) up to an entire finite correction. The logarithm at zero cancels that of ν; its first remaining imaginary singularities are ±iT, so the open-band hypothesis holds. For endpoints off the lattice, one Euler–Maclaurin step gives

    μ_h([a,b]) − c log(b/a)
     = ch[( {a/h}−1/2 )/a + ( 1/2−{b/h} )/b] + O_h,c(a^−2),

uniformly for b/a fixed >1. For b=Ra with R irrational, these two fractional positions approach either pair of opposing corners from the interior, at arbitrarily large a, by density of {Rm}. Thus both limsup and negative liminf attain the predicted coefficient πc/T after dividing by 1/a+1/b. Matching the edge phase, not only the total mass, is essential for sharpness.

## 3. Original arithmetic source

For completely split primes of a fixed Galois L/ℚ of degree n, c=1/n. The source identity in [M77887, w036682](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M77887.lean#L106-L182), interpreted via the Euler logarithm before taking real parts, has remainder holomorphic for Re s>1/2: every omitted unramified Euler contribution has norm power p^j with j≥2, and finitely many ramified Euler factors cause no singularity on Re s=1. Thus away from s=1, holomorphic continuation across a boundary point requires only local nonvanishing of ζ_L there. The classical Euler-product inequality

    |ζ_L(σ)|³ |ζ_L(σ+iτ)|⁴ |ζ_L(σ+2iτ)| ≥ 1      (σ>1)

follows term by term from 3+4cos u+cos(2u)≥0. If ζ_L(1+iτ)=0 for τ≠0 the simple pole at 1 costs only three powers, while that zero supplies at least four and the third factor stays bounded, a contradiction. At τ=0 subtract the logarithm as in the [previous germ argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a087f2b9c9761d1f28473172b98922d4a2c3ca0/research/erh-split-prime-window-logarithmic-error-from-local-analyticity.md). This supplies all fixed bands without any zero-free *region*. Consequently the actual hard window has uniform o_L(1/a) error. At b=exp(n)a, any fixed positive or negative shift of b now eventually decides the side of mass one; the first upper endpoint reaching one is exp(n)a+o_L(1) in log coordinate, by monotonicity. This does not determine the sign at the exact unshifted endpoint. It is not an improvement on stronger rates from effective prime number theorems.

The archive transfer is the [July ruler smooth-averaging session](https://github.com/eliottcassidy2000/math/blob/f76f954e196f6127fbce4ff4cf8180d945b063b6/07-reflections/the-smooth-averaging-route-sidesteps-mertens-opus-S170.md): there a continuous surrogate avoids an uncontrolled harmonic tail. Here one must retain the two one-sided errors to recover a discontinuous test. The [critical-cutoff atlas entry C11](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) supplies the same distinction between an averaged crossing and the actual signed physical edge. Next test: non-split Frobenius sets require a replacement for the degree-one Euler-factor readout; band smoothing alone cannot supply it.
