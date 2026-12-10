# The Ferrers spectrum is a random cut rectangle

For the marked Ferrers correction C_d(n,a) with a fixed nonzero diagonal, put one Fourier weight on each nonempty set of strictly upper entries, equal to the squared Fourier mass supported exactly on that set, normalized by total variance. (Use any additive-character basis over F_Q.) Let A be this random spectral support, and write π=1−1/Q. The following random set B approximates A in **total variation O_Q(1/n)**:

1. Pick a pivot I uniformly in {1,…,n}.
2. Independently keep each row in {1,…,I} and each column in {I+1,…,n} with probability π. Add the pivot itself to the column set.
3. Retain every upper edge from a kept row to a kept column, omitting the diagonal.

Every actual spectral support has this rectangle form. The approximation is coefficientwise: writing V_n=Q^(n−2a) Var(C_d), the measure V_n Law(A) is bounded above by n Law(B) on every subset of entries. The defect mass is exactly n−V_n=O_Q(1), given explicitly by the [finite variance formula](shannon_ferrers_exact_variance_and_seam_agreement_covariance_20261210.md). This contains more information than a degree spectrum or a single correlation.

## Independent and designed erasures

Let U' keep each entry of U independently with probability ρ_n, replacing it otherwise by fresh uniform noise. If n²(1−ρ_n)→t≥0, then

    Corr(C_d(U),C_d(U')) → ∫_0^1 exp(−t π² x(1−x)) dx.

If n²(1−ρ_n)→∞ the correlation tends to zero. Equivalently the spectral degree |A|/n² tends to π² X(1−X), with X uniform on [0,1]. The distribution function is 1−sqrt(1−4z/π²) on 0≤z≤π²/4. A deterministic erased set is also covered: the resulting correlation is Pr(B avoids that set)+O_Q(1/n), uniformly in the set.

In particular, for a fixed number of erased edges on distinct rows and columns, whose endpoint fractions converge to u_j<v_j, the correlation tends to

    ∫_0^1 (1−π²)^(#{j:u_j<x<v_j}) dx.

One erased entry with endpoints at fractions u,v costs π²(v−u) of the variance. By putting k disjoint erased edges between the first k and last k vertices, any k→∞ with k=o(n) drives correlation to zero: the central pivot interval of fraction 1−O(k/n) sees all k distinct pairs, so correlation is at most (1−π²)^k+O_Q((k+1)/n). Conversely any fixed k erased entries, even sharing endpoints, leave asymptotic correlation at least Q^-k: conditional on the pivot, all their active rows can simply be unkept.

## Coefficientwise proof

Assign an independent entry-specific retention parameter ρ_e to the coupling U,U'. Then their normalized covariance polynomial has nonnegative coefficients, precisely V_n times the spectral-support probabilities. Indeed a centered single-entry character has its covariance multiplied by ρ_e; products give the monomial in the retained coordinates. We determine this polynomial up to a nonpositive coefficientwise error by the [two kernel witness count](shannon_ferrers_exact_variance_and_seam_agreement_covariance_20261210.md).

For a proportional witness pair with first nonzero position i and nonempty tail support T, the common read in each row r≤i is identical if every active column on that row was retained. This occurs with probability P_r=∏_{c∈{i}∪T,c>r}ρ_(r,c). If any active coordinate was independently refreshed, the two scalar reads are independent uniform. All these row couplings are independent. The joint-to-independent probability ratio is ∏_{r≤i}(1+(Q−1)P_r), and covariance subtracts 1. For fixed i and T there are (Q−1)^(|T|+2) proportional pairs: one chooses the leading value, the tail values, and the nonzero multiplier. After the variance normalization Q^(n−2a), the joint term is exactly the product of a Bernoulli(π) tail-support probability and the polynomial ∏_{r≤i}(1/Q+πP_r). The product represents the independent row selections in the algorithm. Thus summing over i and nonempty T gives the unnormalized rectangle mixture, excluding T empty. The −1 term only subtracts from its constant coefficient.

For nonproportional vectors, before their earlier first nonzero position the upper reads are linearly independent even if *all* entries are shared; partial retention cannot make them dependent. At their first possible meeting, dependence requires proportional tails and retention of every active entry of both tails. When this happens the diagonal equations for the same fixed d are inconsistent, by the same witness comparison as in the covariance proof. Hence those contributions are purely nonpositive monomials. Add the omitted empty-T part, and also allow pivot n, in the comparison mixture: these can only increase its coefficients. We conclude coefficientwise domination by n times the full rectangle measure. Both are nonnegative measures, so normalization gives TV distance at most 1−V_n/n. No bound on the number of candidate supports is used.

The subset law yields all claimed noise statements: conditional on I/n, the number of edges is the product of two binomial counts up to O(n) pivot edges, and both counts concentrate on the n scale. Monotonicity in ρ and the strictly positive limit degree off a null set give vanishing correlation in the supercritical case. For fixed erased edges, except for at most finitely many pivot values equal to an endpoint, the rectangle hits each crossing erased edge with probability π²; hits on distinct rows and columns are independent. The endpoint and wide-interval bounds above then follow directly.
