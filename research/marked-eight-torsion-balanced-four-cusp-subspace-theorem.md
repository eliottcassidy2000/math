# Prescribed four-cusp depths: sharp fixed-prime exponent and an exact lift algorithm

This continues the [four-cusp curve](https://github.com/eliottcassidy2000/math/blob/18d87bd5207688c7d368fc2b98f92d6f5be09cdc/research/marked-eight-torsion-four-rational-cusps.md) and the [dominant-cusp construction](https://github.com/eliottcassidy2000/math/blob/9cd28743c7072a6f2703a4d4db483b75da042aa2/research/marked-eight-torsion-four-cusp-solver-with-exact-valuations.md). We keep the same rational eight-torsion point on the same family. The point has index m_p in the local component group when the specified odd-prime cusp contact is m_p.

Fix a finite set S of odd primes, finitely many compatible good-reduction pins at primes G disjoint from S, and a closed positive real interval I with nonempty interior inside the nonsingular affine parameter domain. For each p in S choose one of the four forms a,b,a−b,a+b, denoted l_p, and an exact exponent m_p≥1. Let A_i be the product of p^{m_p} assigned to form i, M=∏A_i, and U=max A_i. Then the minimum j-height of a rational parameter meeting all the constraints is

    48 log(max(U,√M)) + o(log M).

The error is uniform for fixed S,G,I and all cusp assignments. In particular **the balanced case U≤√M has leading cost 24 log M**, different from the earlier 12 log M construction whose set of bad primes varies. The lower height estimate via the Subspace Theorem is ineffective, but the separate algorithm below finds the exact smallest parameter height with effective bounds.

## 1. Lattice and feasibility at exact depth

Let L be the lattice of x=(a,b) with p^{m_p}|l_p(x) at every p in S. Independent local surjectivity, followed by CRT, gives determinant M. Fix an integer complementary form k_p such that (l_p,k_p) is unimodular. The map

    L/pL → F_p²,  x ↦ (l_p(x)/p^{m_p} mod p, k_p(x) mod p)

is invertible. For example, its kernel consists of x=p y where y is integral and p^{m_p}|l_p(y); the other prime conditions on y are unchanged. Both coordinates nonzero enforce exact depth and primitivity at p. At a good pin ℓ, the image L/ℓL in the ambient coordinates is all of F_ℓ² by the index. Ask that b be a unit and a/b equal the named residue. Thus there is an allowed coset of R L with R=∏_{p in S∪G}p fixed, and the entire feasible congruence locus is a union of such cosets. After cancellation at primes outside S∪G all constraints, including the real one, remain true.

Write λ₁≤λ₂ for the Euclidean successive minima of L. A Gauss-reduced basis of L has both lengths O(λ₂), so any selected coset of R L comes within O(Rλ₂) of every point of the plane. Place a point on a ray whose slope t=a/b is in the interior of I at distance a sufficiently large constant times Rλ₂ from the origin. The whole approximation disk lies in the required real sector. This gives an admissible vector of height O_{S,G,I}(λ₂). Conversely, if the shortest lattice line is inadmissible, every admissible vector is independent of that line and has height ≥λ₂/√2. If that line is admissible, its primitive ambient generator already lies in L, is itself a shortest lattice vector up to sign, and has minimal Euclidean norm. The positive comparison is therefore a *two-direction* criterion on the same lattice, not the norm of an unmarked shortest vector.

For rational endpoints exact minimization of H(t)=max(|a|,|b|) is polynomial in log M when S,G,I are fixed. Use the constructive λ₂ bound above. In a Gauss basis (u,v), the component of v perpendicular to u is Ω(λ₂); hence x=i u+j v inside that bound has only O_{S,G,I}(1) possible j. For each such j and allowed class of i modulo R, the positive-real-sector inequalities and the height box are linear inequalities in i (take b positive). Intersect the integer interval with the progression. An exact binary search on the bound finds the least admissible numerator/denominator height and one realizing pair. Cancelling gcd at the end cannot undercut the true minimum because the reduced pair was already eligible for the same search. This optimizes parameter height exactly, not necessarily j-height exactly; the two logarithmic heights differ by the fixed degree factor 48 and O(1).

## 2. The Subspace Theorem controls both minima

For a primitive pair y=(a,b) not on a cusp line, let V(y)=∏_{p in S} p^{v_p(l_p(y))}. For every δ>0,

    V(y) ≪_{S,δ} H(y)^{2+δ}.

Indeed use the independent pair (l_p,k_p) at p and (a,b) at infinity in the [Schlickewei p-adic Subspace Theorem, as stated by Evertse](https://pub.math.leidenuniv.nl/~evertsejh/dio2011-padicsubspace.pdf). The product of evaluated absolute values is ≤H(y)²/V(y), since k_p(y) is integral. If V(y)>H(y)^{2+δ} the primitive integer solutions lie on finitely many rational lines. Each such line contains at most two primitive integer pairs and, away from cusp lines, their V values are finite. Absorb them into the constant. There are only finitely many assignments for fixed S.

To apply this estimate to the *whole lattice*, take a non-cusp x=g y in L with y primitive and g positive. Then
`M'=∏ p^{max(m_p−v_p(g),0)} ≤ V(y)`
and g M'≥M. With q=1/(2+δ) this gives H(x) ≫ g(M')^q≥M^q. If x is on cusp line i, the other forms have values ±1 or ±2 on its primitive generator, so at odd primes its multiplier must be divisible by M/A_i. Thus

    λ₁ ≫ min(M^q,M/U),
    λ₂ ≪ max(M^{1−q},U).

The second bound uses the planar successive-minima product λ₁λ₂ ≍ det L=M (or Gauss reduction). Every true comparison avoids the cusp lines and has H≥U/2 because its largest assigned product divides a nonzero form of size at most 2H. Combining the feasibility construction and the lower bounds gives

    c max(M^q,U) ≤ H_min ≤ C max(M^{1−q},U).

Let δ→0 for the stated leading exponent. This is an unconditional application of the established Subspace Theorem, not an effective version of it and not a claim uniform in growing S. Exact reduction and witness output are effective even though the limiting height estimate is not.

Three independent archive draws: [continued-fraction crossover detection](https://github.com/eliottcassidy2000/math/commit/68e315bc29fea7c917bf9e2defb6818f9ebafc94) is an example of discovering the thin direction from the observable instead of supplying it; [centered Gaussian arrow measurements](https://github.com/eliottcassidy2000/math/commit/502d516890a3360e135d84b750f3fe3d428ec2e4) contrast norm-only reads with directional information; [the Zeckendorf wrap product](https://github.com/eliottcassidy2000/math/commit/94f0de8c13f092846bfdb3b2c7056674308338d8) is an example where forgetting local labels is valid, unlike the four-cusp determinant M, which alone cannot distinguish U from √M.
