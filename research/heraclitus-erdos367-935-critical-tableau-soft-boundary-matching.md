# The low critical sliding-window profile matches the tableau constant

Take two aligned length-k windows at threshold T and every intermediate window at cT², with k≥2. Let K_k(c) be the constant multiplying T^-1 in [Littlewood's critical sliding-window law](https://github.com/eliottcassidy2000/math/blob/e7bde5460d5713d5efccbbc45987925e48226b5e/research/littlewood-powerful-window-critical-sliding-tableau-crossover.md). That law gives the high-c behavior. At the other end the critical coefficient grows like

    K_k(c) ~ H_all [log(1/c)]^(2k−2) / [2^(2k−2) k ((k−1)!)²]    (c ↓ 0),

where H_all is the all-site square Euler factor from the [aligned-window law](https://github.com/eliottcassidy2000/math/blob/6a82e649bcef6dc8a6e7ec183b622211d318c081/research/littlewood-erdos367-935-sliding-exceedance-catalan-tableaux.md). For triples this is H_all·log⁴(1/c)/192. Dividing by the aligned two-block constant H_all/64 gives exactly 1/3 times the fourth power. Thus the low end of the critical Gamma kernel and the [noncritical upward-threshold tableau volume](https://github.com/eliottcassidy2000/math/blob/bf18224c8e5006e7e44c3a81ffec606b6ad13f04/research/weil-powerful-sliding-windows-total-uplift-tableau-law.md) have the same coefficient. This is a sequential matching of constants, not a claim of uniformity with c=c(T).

## A soft window becomes a sharp Catalan region

Let m=2k−2, v=log(1/c), and y=(x₁,…,x_(k−1),z₁,…,z_(k−1)) be the logs of the outer marks in natural order. Each of the k−1 intermediate windows omits j left outer positions and k−j right outer positions, for 1≤j≤k−1. Put

    g(y)=max_j (sum of first j x's + sum of last k−j z's).

If L and R are the outer products and M the smallest frozen product inside the intermediate windows, g=log(LR/M). The critical formula is H_center times E_*[√(LR) Ψ(g−v)], where Ψ(t)=1 for t≤0 and exp(−t/2)(1+t/2) otherwise; the star law tilts by the center marks' square root.

In the star law, remove square carriers in the m outer coordinates. For large primes the probability of a positive outer mark p^a in one coordinate is (1−1/p)p^(−a) divided by the normalizer of the center tilt, which is 1+O(1/p). The leading a=2 terms cancel against their carriers in the norm weighted by the square root of the outer product; higher terms contribute O(p^(-3/2)), and cross terms O(p^-2). Small-prime norms are finite by the distinct-site difference bound. Thus the outer correction has summable weighted absolute coefficients. Its weighted total times H_center equals H_all by the local moments.

For each outer carrier, multiplying its mass a^-2 at a² by its square root leaves 1/a. Therefore its log-address measure is λ=Σ_(a≥1) a^-1 δ_(2 log a). The scaled measure λ(v·)/v converges locally to half Lebesgue measure by the harmonic sum. For every fixed correction shift, homogeneity gives v^-1 g(y+shift)→g(y/v) uniformly on compact scaled sets. The kernel tends to the indicator of g(y/v)≤1 off a set of volume zero. For the tails, g dominates every coordinate, and a cube with coordinate bound v+j has λ product mass O((1+v+j)^m). The kernel in the shell g−v∈[j,j+1] is bounded by O((1+j)e^(-j/2)); scaled shells beyond (1+ε)v contribute o(1) for fixed ε>0. Inside the boundary strip use local convergence and let ε↓0. Every correction shift is nonnegative, so monotonicity bounds the normalized integral by the zero-shift integral, uniformly bounded by these estimates. Absolute convergence then justifies restoring the Euler correction.

It remains to find volume of the nonnegative region g≤1. Use coordinates a_j=Σ_(i≤j)x_i and b_j=one minus the sum of the last k−j right coordinates. The triangular cumulative-sum changes have absolute Jacobian 1. Both lists are ordered in [0,1] and the inequalities become a_j≤b_j for every j. Among the binomial(2k−2,k−1) interleavings of two ordered lists, the Catalan fraction 1/k has this property: the first bad crossing reflects to a word with the wrong counts. Thus the volume is 1/[k((k−1)!)²]. Multiplying by the carrier density 2^(-m) and by H_all gives the result. It does not resolve the pointwise Erdős problems.
