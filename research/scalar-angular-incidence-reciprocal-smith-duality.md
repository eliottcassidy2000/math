# Reciprocal angular blocks have complementary Smith factors

Continue the [radial/angular decomposition of the shared-prime character defect](https://github.com/eliottcassidy2000/math/blob/06d52dfa179ee88eeaedc5f9772c3f83eaba4ae7/research/scalar-shared-prime-defect-radial-angular-splitting.md). Let B be any nonzero finite abelian p-group ((p) odd), (|B|=p^n), and let η be a nontrivial Teichmüller character of (\mathbb F_p^×). On the nontrivial cyclic subgroup marks, write (X_η^B) for the angular incidence matrix. Choose compatible generators in B and its dual. Then
$$
X_η^B X_{η^{-1}}^{\widehat B}=p^{n-1}I.
$$
In particular, if the p-Smith exponents of one block are (s_1≤⋯≤s_v), the other has the exponents (n-1-s_v≤⋯≤n-1-s_1). Under a fixed self-dual identification of B, the reciprocal-weight block has this reversed complement. For an even-order label set, inversion invariants retain η with η(−1)=1; reciprocal pairing preserves this subset.

## Proof, including higher conductors

Work initially over the p-adic ring containing the required p-power roots of unity. Let (mathcal F_B) be the full Fourier map from group-algebra coefficients on the dual to values on B. For a cyclic subgroup D in the dual, of order (p^i), choose a generator χ_D and take the weighted orbit column
$$
u_{D,η} = \sum_{a\in(\mathbb Z/p^i)^×} η(a\bmod p)^{-1}[χ_D^a].
$$
For a test generator (g_C), let (z=χ_D(g_C)). If z=1, the weighted evaluation vanishes by nontriviality of η. If z has order (p^e) for e≥2, the sum vanishes by summing over a fixed residue of a mod p: the powers form a complete geometric sum on the remaining p-part. If (z=\zeta_p^b) with b≠0, its evaluation is (p^{i-1} G_η η(b)), with
`G_η=Σ_(a≠0 mod p) η(a)^(−1) ζ_p^a`.
Thus in projective coordinates the Fourier map on this weight space is (G_η (X_η^B)^T). Its output on non-generating powers is accounted for by the other cyclic subgroups, and at the identity it is zero. On generator powers of a mark, its coefficients have weight η, which is the input orbit basis with parameter (η^{-1}) for the next Fourier transform.

The two full transforms compose to (|B|) times inversion. On this weight space inversion is multiplication by η(−1). On the other hand (G_η G_{η^{-1}}=pη(-1)): reparameterize the two-variable sum by (b=at), and the inner sum over a≠0 is −1 except when t=−1, where it is p−1. Cancel the two scalar factors and transpose the product to obtain the identity. It is an identity of matrices over Z_p, even though the auxiliary Fourier transforms needed roots of unity.

An integral Smith diagonal for (X_η^B) identifies the other block with (p^{n-1}(X_η^B)^{-1}) up to unimodular changes. This proves the ordered complement formula. In particular no angular exponent exceeds n−1, and a self-reciprocal quadratic block has its own symmetric Smith ladder. For (B=C_{p^a}) this pairs the exponents 0,…,a−1 from the [cyclic shared-center calculation](https://github.com/eliottcassidy2000/math/blob/274dfc3ac3418f4c7614397099b237af04a6589e/research/scalar-shared-prime-central-defect-index-exponent-and-cyclic-smith.md). The identity also works for mixed conductors, where an elementary projective-plane Gram count alone would not see the factor (p^{i-1}) on a row. No projective comparison lift is asserted.


## Exact first and last multiplicities at arbitrary depth

Let r=dim_Fp(B/pB), n=log_p|B|, and write η=ω^j, 1≤j≤p−2. Modulo p only order-p character rows remain. The test generators reduce to vectors in B/pB, including representatives of every nonzero projective point; zero columns and repeated projective directions do not change the rank. Up to column scaling the surviving entries are (ℓ(v))^j. The homogeneous degree-j powers of linear forms span all degree-j polynomials: an annihilating functional would give a homogeneous polynomial in the coefficients of ℓ that vanishes on the grid, and each multinomial coefficient is a unit since j<p. Evaluation of those polynomials is injective on projective directions, since a homogeneous polynomial vanishing there also vanishes on the whole vector grid, where coordinate degrees <p give uniqueness. The mod-p rank is therefore `binom(r+j−1,j)`.

Thus (X_{\omega^j}) has exactly that many **zero** Smith exponents. By reciprocal duality it has exactly `binom(r+p−j−2,p−1−j)` exponents equal to **n−1**. In particular every angular weight attains the maximum n−1, not just the full invariant quotient. This supplies both extreme multiplicities even for mixed primary depths, where the middle factors are not determined by the rank alone.
