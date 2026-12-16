# The reciprocal Collatz height can be computably near-analytic without assuming convergence

The [reciprocal flatness obstruction](https://github.com/eliottcassidy2000/math/blob/724457cb0a58175118f280e70b1638fff40e18fc/research/collatz-reciprocal-flat-certificate-and-topological-boundaries.md) rules out analytic germs. The [computable target height](https://github.com/eliottcassidy2000/math/blob/850ff264190847802507777671f4f45547807568/research/collatz-computable-target-height-exact-hitting-value.md) supplies an unconditional continuous height, with zeros at non-hits. The [computable smooth version](https://github.com/eliottcassidy2000/math/blob/3a03b40cc49357b02181d579ff6a732c6a9c87a3/research/collatz-unconditional-computable-flat-target-height.md) controls every derivative separately. The estimates can be strengthened jointly: a **single** unconditional flat height belongs to every Gevrey class of order s>1, and its derivatives are all computable with uniform error bounds. It is positive at a marked seed exactly when that seed enters {1,2}. The unresolved step is positivity on all marked seeds, not near-analytic regularity.

Here Gevrey-s means a derivative estimate ||F^(j)||∞≤C A^j (j!)^s for some C,A (depending on s).

## A single bump for all s>1

On |x|<1 take b(x)=exp(e−exp(1/(1−x²))), and put b=0 outside. Thus b(0)=1. At an interior point let d=1−|x|. On a complex disk |z−x|≤c d², a sufficiently small absolute c makes |1/(1−z²)−1/(1−x²)|≤1/4. In particular the real part of exp(1/(1−z²)) is bounded below by c′ exp(1/(2d)). The Cauchy estimate gives

    |b^(j)(x)| ≤ C j! (C/d²)^j exp(−c′ exp(1/(2d))).

For fixed j this tends to zero as x approaches either edge, so the extension by zero is smooth. Maximizing in u=1/d gives at most C^(j+1) j! (log(j+2))^(2j): above a suitable constant times log(j+2), the derivative of 2j log u−c′ exp(u/2) is negative. The logarithmic factor is bounded by A_ε^j (j!)^ε for every ε>0. Thus this same bump is Gevrey-(1+ε) for every ε. These estimates can all use rational constants rounded outwards.

## Glue the actual seeds, including possible non-hits

At n let τ(n) be its first hit time of {1,2}, or ∞ if it never hits. Set a_t=exp(−exp((t+1)²)) for finite t and a_∞=0. Define F by disjoint bumps b((x−1/n)/r_n) with r_n=1/(10n²), each multiplied by a_τ(n). Then F(1/n)=a_τ(n), and for a hitting n outside the target F(1/T(n))>F(1/n). On a non-hit both values are zero. Also F(0)=0.

Every point with finite hitting time t has n≤2^(t+1), since T(n)≥n/2. Therefore r_n^−1≤10·4^(t+1). For any η>0 there is a computable c_η>0 with a_t ≤ exp(−c_η (10·4^(t+1))^(1/η)) for all finite t, since exp((t+1)²) eventually dominates each exponential in t. Consequently

    sup_n a_τ(n) r_n^−j ≤ sup_{v≥0} v^j exp(−c_η v^(1/η))
                         ≤ B_η^(j+1) (j!)^η.

The last step is maximization at v^(1/η)=η j/c_η, followed by j!≥(j/e)^j. Combine this with the bump bound, choosing η and ε whose sum is smaller than s−1. This proves the same assembled function is Gevrey-s for all s>1. For fixed j, the derivative bound on the nth bump tends to zero faster than every power of 1/n; all non-hitting terms vanish. Thus the function extends flatly across the reciprocal endpoint.

## Effective smooth approximation

Use only seeds that hit by time K, found by reverse traversal from {1,2} (or an exhaustive check up to 2^(K+1)). This is a finite sum of computable bumps. In order j the uniform error is bounded by

    ||b^(j)||∞ · sup_{t>K} exp(−exp((t+1)²)) (10·4^(t+1))^j.

It tends effectively to zero: beyond a computable t the scalar expression is decreasing, by differentiation of its logarithm. This controls every derivative, not just sampled height values. Enforcing positivity on all marked seeds would prove Collatz, but does not follow from this effective near-analytic construction.
