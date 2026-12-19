# Exact phase-reset overhead from separated edge labels

For the labeled tower phase model, resetting the residue marginals for moduli m_v is equivalent to finding the shortest nonnegative coefficient multiple of Λ=lcm_v [m_v], with [n]=1+x+…+x^(n−1). Its optimal phase span is one plus the degree. See [the fiber reduction](https://github.com/eliottcassidy2000/math/blob/d38ddf078e712a9a4269397212f9c75a86b8bec7/research/marked-tower-two-modulus-optimal-phase-reset.md).

This sharpens [Cauchy's four-modulus 680-to-683 example](https://github.com/eliottcassidy2000/math/blob/a3dd4379782ecada56eabbcf7f56fc8906569b4d/research/cauchy-marked-tower-four-modulus-phase-reset-obstruction.md), [Weil's separated K₄ construction](https://github.com/eliottcassidy2000/math/blob/59a248fe7546aca97d302d42b0eec8025a2801f4/research/weil-four-phase-resets-unbounded-k4-positivity-penalty.md), and [Littlewood's general graph bounds](https://github.com/eliottcassidy2000/math/blob/4b9e6198166083b89e2324432f438230d6c52c07/research/littlewood-marked-tower-phase-reset-unbounded-positivity-surcharge.md). The separation needed here is a sum of small labels, not their product.

## The prefix certifies the exact and unique correction

On a finite simple graph with no isolated vertices, label the edges by pairwise coprime integers >1; each vertex modulus is the product of the labels incident to it. Let the number of edges exceed the number of vertices by d>0. Order the labels p₁<⋯<p_m and put

    B=∏_(i=1)^d [p_i],       D=deg B=Σ_(i=1)^d (p_i−1).

Assume all remaining edge labels and all vertex moduli exceed D+1. If deleting the d smallest edges leaves a graph whose edges can be assigned to **distinct incident vertices**, then the exact positivity overhead is D, and the optimal multiplier is uniquely proportional to B. With equally many retained edges and vertices, the assignment condition is equivalent to every component of the retained graph having exactly one cycle.

Proof. A cyclotomic factor can occur in two vertex q-integers only if it divides the q-integer for their shared edge label; it cannot occur in three, and cannot be shared through two different edge labels. Thus Λ=∏_v[m_v]/∏_i[p_i]. On degrees up to D+1, the quotient equals 1/B as a formal power series: convert to 1−x^m factors; the lone (1−x)^d cancels against precisely the first d q-integers, and all remaining exponents are too large. If P=ΛQ is a nonnegative multiple, normalize after removing any leading power of x, so P₀=Q₀>0. On this prefix Q≡BP. The coefficient Q_D is at least B_D P₀>0, forcing deg Q≥D. At equality Q_(D+1)=0. Every coefficient of B at degrees 0,…,D is positive, so the coefficient of x^(D+1) in BP forces P₁=⋯=P_(D+1)=0. Then Q=P₀B. All coefficients of ΛB are indeed nonnegative: assign each remaining edge denominator [p_i] to its chosen vertex numerator [m_v], and each ratio has positive coefficients at the appropriate arithmetic progression since p_i|m_v. This also supplies the minimizing profile. At the optimal span each fractional fiber has only one possible normalized polynomial, so the continuous log-phase profile is unique up to translation.

## Consequences

* For K₄, d=2 and removing any two edges leaves a connected graph with one cycle. The third-smallest label need only exceed p₁+p₂−1. Cauchy's original labeling has smallest labels 2,3,5, which already satisfies this sharper criterion. Its exact correction is uniquely [2][3], not only one feasible correction, and the span is 683.
* In K₅ take the five cheapest edges to be the complement of a pentagon; in K_(3,3) take the three cheapest edges to be a perfect matching. With the remaining labels beyond the sum cutoff, the retained graphs are respectively a pentagon and a hexagon. Their exact corrections have five and three q-integer factors, respectively. Here K₅ versus K_(3,3) compares how many cheapest denominators must be paid, not just the number of roots.
* Taking the small labels arbitrarily large and the other labels beyond their sum gives unbounded excess at gcd one. It needs no uniform rescaling of the moduli. More generally the prefix even determines the multiplier when no assignment is known; the assignment is only used to guarantee attained equality.

This classifies the indicated phase-reset designs, not arbitrary automorphism towers.
