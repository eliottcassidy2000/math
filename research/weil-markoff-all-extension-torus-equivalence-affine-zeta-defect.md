# All-extension torus transport can hide an exact affine zeta defect

In [Abdón et al., §5](https://arxiv.org/html/2612.27711v1#S5), a monomial comparison on the torus (also on initial-coordinate prefixes) transfers finite-field point estimates. This note asks two stronger, distinct questions: can the *same named monomials* be transported at every extension of a fixed characteristic, and does that determine the affine zeta function? The answers are an exact localized linear criterion and no, even with a nonzero mixed term.

## 1. A single localized matrix characterizes simultaneous transport

Let A and B be full-row-rank integral n-by-m exponent matrices, with columns matched by name (include the mixed monomial if present). Fix a prime p. For every r≥1, the congruence A=U_r B mod (p^r−1) with U_r invertible holds if and only if A=UB over Z[1/p] for some U in GL_n(Z[1/p]). For modulus 1 the congruence is interpreted as vacuous. This is a statement about marked linear transport, not a converse based on point counts.

Indeed, select n columns B_0 with nonzero determinant. The sole rational candidate is U=A_0 B_0^(-1). For each prime ℓ≠p and k≥1, choose r with ℓ^k | p^r−1. The congruence therefore has an invertible solution modulo every ℓ^k. Compactness (or the infinite finitely branching tree of compatible reductions) gives U_ℓ in GL_n(Z_ℓ) satisfying the exact equation. The selected columns force U_ℓ=U. Thus U and its inverse are integral at every ℓ≠p, so their rational entries have only p-power denominators; exact A=UB follows by the same identity over any Q_ℓ. Conversely reduce U and its inverse modulo p^r−1. The construction is independent of the choice of generator used to write exponent coordinates.

## 2. A fully triangular family with an affine gap at every extension

For n≥2 choose an upper triangular U over Z[1/p] with row sums 1, strictly positive entries on and above the diagonal, and diagonal (1/p,…,1/p,1). For each row before the last, partition 1−1/p into its required number of strictly positive p-local fractions by successive splits x=x/p+(p−1)x/p. The determinant is p^{1−n}; choose P a power of p clearing denominators and put D=PU. For nonzero a,a_i over F_p and any b (including nonzero b), take

- F(x)=a+Σ_i a_i x^{D_i}−b x_1⋯x_n, where D_i is column i;
- G(y)=a+Σ_i a_i y_i^P−b y_1⋯y_n.

On every torus use y_i=x^{U_i}, with p-power roots interpreted by unique inverse Frobenius; this is a bijection since U is invertible over Z[1/p]. The row sums give ∏y_i=∏x_i, so the mixed term is actually preserved. The same monomial comparison holds on each initial prefix for the truncated polynomials, since the principal block is invertible and the mixed term is absent. Thus these examples have the prefix equivalences of §5 at every extension.

For q=p^r, the torus counts agree for every b. On the boundary the mixed term vanishes, so the affine gap is independent of b. Set b=0 just for computing the gap. G then has q^{n−1} affine zeros via the Frobenius bijections. For F classify by the first zero coordinate: if that position is j, only the first j−1 terms can survive, and the later n−j coordinates are free. The map on the initial torus to its triangular monomial values is a bijection: the diagonal entries of D are powers of p. The count of k nonzero terms with fixed nonzero sum is A_k=((q−1)^k−(−1)^k)/q (also A_0=0): choose the first k−1 terms freely and subtract the cases where the last is forced to zero. Include the full torus as j=n+1. Consequently the triangular affine count N_n at b=0 equals A_n+Σ_{k=0}^{n−1}q^{n−1−k}A_k=q^{n−1}−N_{n−1}, N_1=1. The recurrence follows using A_n+A_{n−1}=(q−1)^{n−1} and Σ_{k=0}^{n−2} q^{n−2−k}(q−1)^k=q^{n−1}−(q−1)^{n−1}. Hence for every b,

    #G(F_q) − #F(F_q) = q^{n−2}−q^{n−3}+⋯+(−1)^{n−2}.

Equivalently the ratio Z_G(t)/Z_F(t) of affine point-count zeta functions is ∏_{j=0}^{n−2}(1−p^j t)^{−(−1)^{n−2−j}}, although the two torus zeta functions are identical. Dimension two already gives a one-point gap: F=1+x+x^{p−1}y^p−bxy and G=1+x^p+y^p−bxy. This uses characteristic-power exponents and the exact comparison in §5, not the prime-to-characteristic hypotheses of its later estimate theorems.

## Check and research cross-index

Independent direct enumeration: q ∈ {2,3,4,5,7,8}, n=2,…,5 for q<6 and n=2,…,4 otherwise, with a=a_i=1 and every b in the field. For q=4 and 8 use binary polynomial bases with moduli x²+x+1 and x³+x+1. Verified equal torus counts and the predicted affine difference in 101 cases over 13,145 enumerated input tuples (before looping over b). For q=4 and b=1, triangular versus diagonal counts for n=2,3,4,5 were 2/3, 18/21, 62/75, 226/277.

The structural connection to the older [exact-vs-noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) and [period-vs-cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) work is literal: the interior register knows the complete extension tower, but the relevant extra label at the boundary is the first vanishing coordinate. It changes the number of free variables even when the named torus transport is exact. This does not imply integral prime-power lifting or any global shtuka comparison.
