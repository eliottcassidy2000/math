# Exact denominator test for the octavian norm wheel

Companion to the octavian norm moment model in this folder.

## The {2, 3, 11} sieve has a computable net cost

Let m_k = ζ(5+2k)ζ(2+2k), w_n = σ₃(n)n⁻⁵ and x_n = n⁻². The h by h determinant D_h has entries m_(i+j) for 0 ≤ i,j < h. D_(h,S) uses only positive norms coprime to 66, so its moments are r_k m_k, with r_k = ∏_(p in S)(1−p^(−2k−5))(1−p^(−2k−2)). The sieve density is δ = 10/33. Then

    log(D_(h,S)/D_h) = 2h(h−1) log(10/33) + O(h log h).

Proof. The determinant is a sum over h distinct ordered indices of the product of weights times the squared Vandermonde. Match each index j in the unfiltered sum with the jth allowed integer n_j. Periodicity gives n_j = j/δ + O(1) and w_(n_j)/w_j stays between two positive constants since σ₃(n)/n³ lies in [1, ζ(3)]. For i < j, factor the atom gap as (j−i)(j+i)/(i²j²). The logarithm of the corresponding gap ratio, divided by δ², is O(1/i + 1/j + 1/(j−i)). This follows from periodic discrepancy, with bounded small denominators handled by n_j−n_i ≥ j−i and the bounded gaps between allowed integers. Across any h chosen ranks j_a, we have j_a ≥ a and j_b−j_a ≥ b−a. The error summed over all pairs is uniformly O(h log h). Thus the termwise comparison carries over to the whole positive sum.

Now treat the moments as independent variables X_k and let Q_h be the least positive integer clearing all coefficients of det[r_(i+j) X_(i+j)]. For h ≥ 2 the exact value is

    Q_h = 2^(4h²−5h) · 3^(4h²+h) · 11^(4h²+3h).

For h = 1, Q_1 = 3⁵·11⁵. Exact signed permutation enumeration with integer arithmetic verified h = 1 through 8.

Proof. Put A_k = ∏_(q in S)(q^(2k+5)−1)(q^(2k+2)−1), so r_k = A_k/66^(4k+7). Every permutation has Σ_i(i+π(i)) = h(h−1), giving the common denominator 66^(4h²+3h). Compute the minimum p-adic valuation of the cleared polynomial’s coefficients. Any partition of the h consecutive indices into blocks, with reversal inside each block, gives a monomial unique to that permutation. For a first block of size b the multiset has b copies of its least sum b−1, forcing all b available positions on that anti-diagonal. Then use the same argument on the remaining indices.

- At 2, lifting the exponent for q = 3, 11 gives v₂(A_k) = 8+2v₂(k+1). All terms carry 2^(8h), and the identity permutation attains equality in its unique monomial.
- At 3, the orders of 2 and 11 are both 2 and v₃(2²−1) = v₃(11²−1) = 1, so v₃(A_k) = 2+2v₃(k+1). The reversal block lengths [1,2] cover each group of three indices with sums congruent to 0 modulo 3. The final one or two indices form a single block with sum congruent to 0 or 1. This attains 3^(2h).
- At 11, the orders of 2 and 3 are 10 and 5. Thus v₁₁(A_k) = 0 exactly when k is 1, 2 or 3 modulo 5. Size-five groups use block lengths [3,1,1], giving sums congruent to 2, 1 and 3 modulo 5. Finish with a block list for h = 2, 3, 4, 5 or 6, respectively [2], [3], [3,1], [3,1,1] or [3,3]. Removing size-five groups until h lies in that range covers all h ≥ 2 and attains zero valuation. At h = 1, v₁₁(A_0)=2.

Combining determinant size and the minimal formal integer multiplier,

    log(Q_h D_(h,S)/D_h) = 2 log(1320) h² + O(h log h).

Thus the fixed sieve makes the coefficient-cleared determinant exponentially larger in h². This comparison uses formal independent moment symbols. Integer bases that use relations or cancellations in a new single-value functional can have different arithmetic.

## Primitive octavians and fixed-order moments

Dividing by 240, the primitive E₈ norm count is a(n) = Σ_(d²|n) μ(d)σ₃(n/d²) = n³∏_(p|n)(1+p⁻³), by Möbius inversion on integer multiples in the lattice. Its Dirichlet series is ζ(s)ζ(s−3)/ζ(2s). Pointwise, ζ(6)⁻¹σ₃(n) ≤ a(n) ≤ σ₃(n), since the local ratio at p^e, e≥1, is (1−p⁻⁶)/(1−p^(−3e−3)). Consequently ζ(6)^(−h)D_h ≤ D_h^prim ≤ D_h with or without a fixed prime sieve. At s=7 the primitive series is an explicit rational multiple of π⁻¹⁰ζ(7). Primitivity changes the determinant logarithm by at most O(h).

At fixed s=7, the normalized Gram entries formed from rational cylinder functions of finitely many local valuations are rational multiples of ζ(7). Here cylinder functions can be taken to be finite linear combinations of finite valuation equalities and inequalities, with exact local sums geometric. Their Gram determinant, when nonzero, is a rational scalar times ζ(7)^h. After clearing that scalar's denominator the absolute value is at least ζ(7)^h. The same argument holds for primitive weights with their own normalization. This explains the missing degree separation when moving from the multi-value Hankel determinant to the fixed-order local model. An independent rational component in the functional would allow several polynomial degrees and is present in the successful ζ(5) method.
