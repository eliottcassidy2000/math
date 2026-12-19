# A dyadic oscillation in equal-budget binary and ternary tower padding

The [fixed-leaf binary/ternary ratio](https://github.com/eliottcassidy2000/math/blob/b46244a7a694ffab3a64a6fb1d1fd16f60d3f73c/research/weil-marked-tower-binary-ternary-stretched-exponential-ratio.md) is dominated by the different spine costs. If instead each spine gets the **same extra leaf budget n**, the exact padding counts have a much smaller but nonconstant bias. Let p₂(n),p₃(n) count allowed padding outside the binary and ternary cores. Put a=log₂(3/2), and let t=t_n be the inverse temperature making the unrestricted nonempty-type padding model have mean n. Then

    p₃(n)/p₂(n) = (1+o(1)) t^(−a) Φ(u),
    t=2^(−K)u,  1≤u<2,
    Φ(u)=u^a ∏_(j<0) [f(2^j u)/(3/2)] ∏_(j≥0) f(2^j u),
    f(x)=(1−e^(−3x))/(1−e^(−2x)).

The function Φ is positive, nonconstant, and satisfies Φ(2u)=Φ(u). Since t_n has order n^(-1/(ρ+1)), where ζ(ρ)=2, the main bias is polynomial, with a dyadic phase factor rather than a single coefficient. At any given n these padding products apply to actual height-h spines by taking h large enough that the common excess lies in the rigidity band of both spines.

## Common saddle for the exact coefficients

Let R be the unrestricted product over nonempty arity types. The two permitted padding products are R times ∏_(j≥0)(1−z^(2·2^j)) and R times ∏_(j≥0)(1−z^(3·2^j)), respectively, by the [carry census](https://github.com/eliottcassidy2000/math/blob/e15fb9173ac8de3ac82a03d46f7ab2436fd574a7/research/hardy-marked-tower-one-tag-height-gaps-and-census.md). Use the same Boltzmann parameter t in both. By the ordered-factorization summatory estimate, the common unrestricted variance is Θ(t^(−ρ−2)) and the sum of centered absolute third moments of the independent geometric type occupations, weighted by their sizes, is O(t^(−ρ−3)). Deleting the geometric list of spine types shifts the mean by O(t^-1 log(1/t)) and variance by O(t^-2 log(1/t)), both negligible on the respective standard-deviation and variance scales. These bounds follow directly from one geometric occupation per deleted type and then summing its exponential tail above weight 1/t.

Here a local limit, rather than only a central limit, is available. For |θ|≤ct, use the factors with sizes in [1/t,2/t]. There are Θ(t^-ρ) of them counting colors, and their characteristic-function modulus is at most exp(−Cθ²/t²) each, for small fixed c. Outside |θ|≤ct, one factor of every integer size in [1/t,2/t] suffices. Such a factor exists for every size ≥4 (if a named color is excluded, the one-entry list is still allowed unless the size is 2 or 3). On that interval of sizes, the sum of sin²(jθ/2) is bounded below by C_c/t for ct≤|θ|≤π: for bounded θ/t this follows by compactness and Riemann sums, and for large θ/t by the finite geometric sum. The outer Fourier integral is therefore O(exp(−C_c/t)). In the central Gaussian integral the absolute third-moment bound divided by the cubed standard deviation tends to zero. Fourier inversion gives p_j(n)e^(−tn)/P_j(e^(−t))∼1/(√(2π)σ) for both j=2,3 at the mean of R. Consequently their exact coefficient ratio is asymptotic to the ratio of the two Boltzmann products.

## The dyadic profile and nonconstancy

Their product ratio is ∏_(j≥0) f(2^j t). Substituting t=2^-K u and extracting (3/2)^K gives the stated Φ. Both infinite products converge uniformly on [1,2] since f(x)=3/2+O(x) near zero and f(x)=1+O(e^(−2x)) at infinity.

To see nonconstancy without a numerical plot, write h(x)=x d log f(x)/dx. The logarithmic derivative of Φ is a+Σ_(j∈Z) h(2^j u). Its first nonzero-frequency Fourier coefficient is, up to 1/log 2, the Mellin transform of h at s=−2πi/log 2. For Re(s)>0 direct integration gives Γ(s+1)ζ(s+1)(3^(−s)−2^(−s)); since h(x)=O(x) at zero, it continues to this imaginary argument. The factor 3^(−s)−2^(−s) is nonzero (3 is not a power of 2); the gamma factor and ζ on Re(s+1)=1 away from its pole are nonzero. Hence Φ is not constant. This is an oscillation of combinatorial counts, not a claim about infinite automorphism towers.
