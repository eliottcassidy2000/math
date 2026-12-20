# Moving-wall unanimity has an explicit quadratic rate

In the radius-first reciprocal location ensemble on [-1,1], with density proportional to the squared Vandermonde times the product of |u_i|^α, let p_s(α) be the probability all s locations have the same sign. The sharp [fixed-wall equivalent](https://github.com/eliottcassidy2000/math/blob/030c13805ea8c5a36ba84349004a68ee6d4ac649/research/euler-far-side-unanimity-arbitrary-wall-power.md) is not uniform in α. If α=α_s≥0 and α_s/s→c≥0, then

    log p_s(α_s) / s² → -G(c),
    G(c) = 3/4 + [F(c+2) - 2F(c+1) + F(c)]/2,
    F(t) = (t²/2) log t - 3t²/4,  F(0)=0.

Here G(0)=log 2, G is strictly increasing and strictly concave for c>0, and G(c)=3/4+(log c)/2+O(1/c) as c→∞. This is an extreme count event, rather than the [moving-wall parity crossover](https://github.com/eliottcassidy2000/abstract-structures/blob/e2d8eeb1c5096af3c3f80e8bc051fbe91cc5bde1/abstract-concepts/far-side-parity-moving-wall-crossover.md), where a bias already survives at proportional wall strength.

Proof. The all-side Cauchy product is

    p_s(α) = 2^(1-s) product_(odd i, even j; 1≤i,j≤s) [(i-j)/(i+j+α-1)]².

On rescaling i,j by s, the cross-parity mesh has density 1/4. The factor 2 from the square leaves a prefactor 1/2 in the limit. The numerator integrates to ∫∫ log|x-y|=-3/2 on [0,1]². Its log singularity is uniformly integrable in the sums: for differences ≤εs, each positive difference has O(s) pairs, and s^(-1)∑_(1≤d≤εs)log(s/d)=O(ε(1+|log ε|)). For c>0 the denominator is continuous; for c=0, compare the nonnegative wall sequence between α=0 and α=εs by monotonicity of the product. At α=0 the corner is uniformly integrable by grouping sums i+j, since i+j−1≥(i+j)/2. The integral ∫∫log(c+x+y) equals the stated second difference of F, and is continuous at c=0 by the same integrability. Differentiating under the integral for c>0 gives strict increase and concavity; the large-c estimate follows uniformly on the square.

There is also an elementary strong-wall estimate that keeps the parity of s exactly. Let n_o=ceil(s/2), n_e=floor(s/2), K=n_o n_e, and D_s=product_(i odd,j even)|i−j|. The mean of i+j−1 over these K pairs is s for either parity. Hence for α≥2s,

    log p_s(α) = (1-s)log 2 + 2log D_s − 2K log(α+s) + O(s⁴/(α+s)²).

Indeed the first-order terms in expanding log(i+j+α−1) around log(α+s) cancel exactly, and the remaining sum is bounded by a constant times K s²/(α+s)². In particular if α≫s², the denominator may be replaced by (α+s)^(2K) with relative error o(1). This is a statement about the staircase limit, not consecutive primes.
