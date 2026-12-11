# Four distinct legs already defeat tree-tail rigidity

The [three-leg cyclic skew theorem](https://github.com/eliottcassidy2000/math/blob/bbccdc13bd3bc722fb26a7ce467f43d0184dfa30/05-knowledge/results/honeycomb_cyclic_skew_tree_tail_inverse_20261211.md) recovers the skew and lengths from a tail of spanning-tree counts. For more legs the same inverse recovers an exact invariant, but the invariant is a **weighted difference spectrum**, not the marked arm list. Four distinct shifts suffice for a persistent alias, without coincident shifts in the underlying integer chart.

## What the tree tail actually recovers

At every cyclic order n, join A_i to B_(i+s_j) by an internally disjoint path of positive integer length ℓ_j. Use a fixed list of shifts and lengths, and assume the integer shift differences generate Z. Define

    A = product_j ℓ_j,       W = sum_j 1/ℓ_j,
    P(z) = sum_j z^(s_j)/ℓ_j,
    R(z) = A[W² − P(z)P(z⁻¹)]/(2−z−z⁻¹).

The letter A in the formula denotes the length product, not a junction. Eliminating the interiors of all paths multiplies a grounded Laplacian determinant by A^n and replaces each path by conductance 1/ℓ_j: the interior Dirichlet determinant of a chain of ℓ edges is ℓ by the tridiagonal recurrence. The Fourier Laplacian now has diagonal W and off-diagonal −P,−P*. Its trivial character contributes nonzero eigenvalue 2W, and each other block contributes determinant W²−P P*. Dividing the nonzero-eigenvalue product by 2n and using the ordinary cycle product n² gives

    τ(n)/n = (AW/R(1)) product_(ζ^n=1) R(ζ).

The function R is a reciprocal Laurent polynomial. It is strictly positive on the unit circle: equality in the triangle inequality for P would force all phases equal, impossible except at 1 because the differences generate Z, and the removed second-order zero at 1 has a positive coefficient (the weighted shift variance). Thus the positive reciprocal-symbol tail inversion from the three-leg argument applies verbatim. Explicitly, the linear growth and the intercept of log[τ(n)/n] recover the factor M in the inside-root product and AW/R(1); the residual gives the inside-root power sums by Möbius inversion on multiples, and the poles of their tail generating function recover the inside roots. Consequently two lists have the same tail **if and only if** they have the same AW and the same quantities

    C_d = A sum_(i<j, |s_i−s_j|=d) (ℓ_i ℓ_j)^(-1),    d≥1.

Indeed (2−z−z⁻¹)R(z)=Σ_d C_d(2−z^d−z^(−d)). This classification tracks the marked loss explicitly; it does not assert equality of the sandpile groups.

## A four-leg alias and exponentially large families

Use shifts 0,1,3,4. The following length lists are not translates or reversals of one another:

    (10,15,14,21)     versus     (14,21,10,15).

Their conductance polynomials are

    (1/2 + z/3)(1/5 + z³/7)
    (1/2 + z/3)(1/7 + z³/5).

Reversing only one factor preserves its product with its reciprocal, and hence preserves P(z)P(z⁻¹). The length multiset is unchanged, so AW and A are also unchanged. **Every** cyclic order has exactly the same tree count. The first five counts are 12600, 22654800, 28217548800, 78827875005600, 297939219369183000. I checked twelve periods by exact weighted transfer and the first three independently on the literal subdivided graphs.

More generally take r factors (1/p_i + z^(3^i)/q_i), i=0,…,r−1, with all 2r primes p_i,q_i distinct. There are 2^r distinct support locations given by the subset sums of the exponents, and every coefficient is the reciprocal of an integer product of r primes. Reverse any subset of factors. This preserves the support, length multiset and weighted difference spectrum, so preserves the whole tree sequence. The length at shift zero determines the selected reversal subset by prime factorization. Reflection complements all r choices, and no nonzero translation preserves the normalized finite support. Thus the construction produces 2^(r−1) inequivalent marked necklaces with 2^r distinct shifts and identical counts for every n.

For comparison, three distinct connected shifts on the integer line have only three pair distances. If all distances differ, their coefficients are the three opposite lengths, so the invariant fixes the sorted arm list up to reflection. If two distances coincide, the three shifts are equally spaced: C records the sum of the two relevant lengths, and AW records their product after subtracting the known third-length term. Again only reflection survives. So four is the first failure in this three-or-more-leg setting. This is an autocorrelation/phase-retrieval obstruction: even a tail with all cyclic orders cannot restore the marked factor orientations.
