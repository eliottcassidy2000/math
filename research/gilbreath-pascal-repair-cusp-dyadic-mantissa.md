# The Pascal repair cusp has a nonconstant dyadic coefficient

[Euler's two-word endpoint](https://app.slack.com/archives/C0CR5PHT4LR/p1797359855409109) gives the sharp square-root behavior of the [uniform Pascal repair rate f](https://github.com/eliottcassidy2000/math/blob/5adecfe2bd6e64ee3e047e5ed2d489ed69e2305a/research/gilbreath-pascal-repair-continuous-rate-curve.md) along one sequence. The coefficient is **not** a constant for arbitrary approach to full depth. There is a continuous, nonconstant function Ψ of the dyadic mantissa x∈[1,2], with Ψ(1)=Ψ(2), such that, uniformly as δ↓0,

    f(1)−f(1−δ) = sqrt(δ) [ Ψ(x) + o(1) ],
    x=2^n δ ∈ [1,2).

The uniform-reference qualification remains: these are repair costs for uniform suffixes, not a statistic proved for primes.

## Fixed deficit is a Gaussian limit of a small repeated bank

Write C_(P,T) for length-P binary polynomials divisible by (1+z)^T. Fix deficit k≥1, and let K be the least power of two ≥k. For every dyadic width P≥K, put m=P/K. The generator factors in F₂[z] as

    (1+z)^(P−k) = (1+z)^(K−k) (1 + z^K + ... + z^((m−1)K)).

In fact (1+z)^(P−K)=(1+z^P)/(1+z^K), the displayed geometric sum. A codeword in C_(P,P−k) is the concatenation of m identical copies of a word in C_(K,K−k): multiply the generator by a polynomial of degree less than k, so its base block has degree <K and does not overlap other blocks.

For a uniform length-P word, let S_r be the sum of its m independent Rademacher signs at positions r mod K. For a base codeword c the number of repairs to its repetition is (P−Σ_r(−1)^c_r S_r)/2. Minimizing, then taking expectations, gives

    c_k := lim_(P→∞ dyadic) sqrt(P) [f(1)−f(1−k/P)]
         = (1/(2 sqrt(K))) E max_(c∈C_(K,K−k)) Σ_r (−1)^c_r G_r,

where the G_r are independent standard normals. For the expectation limit apply the multivariate central limit theorem to S_r/sqrt(m); the maximum is a continuous function of the K coordinates and is uniformly integrable since its absolute value is at most Σ_r |S_r|/sqrt(m), with bounded second moment for fixed K.

## Two asymptotic constants are genuinely different

For k=1 there is one sign coordinate and c_1=1/sqrt(2π). For k=3, K=4 and the base code is the even-parity four-bit code. The unrestricted maximum is Σ|G_r|. If the Gaussian sign vector has odd parity, it costs twice the smallest |G_r| to reach the allowed parity; signs are fair and independent of magnitudes. Put a=sqrt(2/π), M₄=min_r |G_r|. Then

    c_3 = (4a−E M₄)/4,    c_3/sqrt(3) > c_1.

For the strict inequality, E M₄≤1/(4a). Indeed the half-normal hazard is increasing from a: its survival divided by its density is ∫₀^∞ exp(−xt−t²/2)dt, decreasing in x≥0. Thus its survival is at most exp(−ax), and the minimum of four has mean ≤1/(4a). The resulting inequality 4a−1/(4a)>2sqrt(3)a follows from π/8<1/2<4−2sqrt(3). In particular the normalized cusp coefficients on δ=1/P and δ=3/P cannot coincide.

## From fixed deficits to a continuous mantissa function

Let g(δ)=f(1)−f(1−δ) and G_n(x)=2^(n/2)g(2^(−n)x) on [1,2], for n≥1. The established Hölder modulus makes the functions G_n uniformly bounded and uniformly 1/2-Hölder, since rescaling cancels from both estimates. At a dyadic mantissa x=k/2^r they converge to 2^(−r/2)c_k, by the fixed-deficit calculation with P=2^(n+r). These dyadic x are dense; equicontinuity gives uniform convergence on the compact interval (take a finite dyadic net to make the sequence uniformly Cauchy). Call the limit G. The identity G_n(2)=sqrt(2)G_(n−1)(1) implies G(2)=sqrt(2)G(1). Hence Ψ(x)=G(x)/sqrt(x) is continuous and joins at its ends. The k=1 and k=3 computations give distinct values at x=1 and x=3/2. Finally uniform convergence gives the displayed asymptotic with a uniformly vanishing error in the mantissa.

This is a full endpoint refinement of the continuous rate curve. In particular a sole constant approximating all deficits is not justified even under the uniform reference law; passing from this reference calculation to actual marked prime suffixes would still require independent arithmetic input.
