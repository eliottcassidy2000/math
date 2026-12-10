# The complete mod-3 permanent test for Paley I skew Hadamards

December 10, 2026. With the usual skew normalization, the Paley I Hadamard H over any finite field of order q≡3 mod 4 satisfies
    per(H) ≡ 1 mod 3 if 3|q, and 0 mod 3 otherwise.
The first case is [Nemenyi's symmetry-free theorem](wang_hadamard_permanent_orbit_compression_20261210/SKEW-MOD3.md). The two zero cases below explain why the ternary test cannot certify every skew-Hadamard. A zero residue is not a zero integer permanent and does not disprove Wang.

## A ternary obstruction from isotropic columns

If a square matrix B over F₃ has BᵀB=0 and its order r is not divisible by 3, then per(B)=0. Indeed
    per(B)=2^(−r) Σ_(δ∈{−1,1}^r) (∏δ_i)∏_(j=1)^r (Bδ)_j .
This follows by expanding and averaging: every input variable must occur to odd degree, hence exactly once. But every Bδ is isotropic for the standard dot product. It cannot have full support because the square of every nonzero entry is 1, and r≠0 in F₃. Thus every summand vanishes separately.

If an integral ±1 Hadamard H of order n admits a simultaneous permutation symmetry of 3-power order, acting in equal orbits of size m and with 3|n but 3∤n/m, it follows that per(H)≡0 mod 3. To see this, only invariant matchings contribute modulo 3. For equally sized cyclic free orbits, an equivariant matching is a permutation of the orbits and a cyclic shift on each matched pair. Since m is odd, the product of entries on that shift equals its common entry. Summing shifts yields the row-sum quotient B. The transposed matrix has quotient Bᵀ: equal orbit sizes give equality by summing the whole matched block. Restriction of HᵀH=nI to orbit-constant vectors then gives BᵀB=nI over the integers, even when m itself is divisible by 3. The quotient order n/m is prime to 3, so the obstruction applies.

## Two Paley tori, two zero mechanisms

On projective lines in F_q² choose a nonzero representative v_i for each line, and put S_ij=χ(det(v_i,v_j)), with χ quadratic and χ(0)=0. Then H=I+S is the skew Paley I matrix: q≡3 mod 4 gives skewness, each row has squared norm q for S, and off-diagonal dot products vanish because the ratio of the two independent determinant linear forms runs over the nonzero field elements on the remaining lines. Thus SᵀS=qI. Changing representatives is conjugation by a diagonal sign matrix and does not change the permanent. Every determinant-one action preserves the entries if the representatives are equivariant; representatives on fixed lines can also differ by scalars whose quadratic characters are 1.

* If q≡1 mod 3, choose the split order-three action diag(u,u⁻¹), where u has order three. Its only fixed lines are the two eigenlines, whose scalars have quadratic character 1. On the other lines take equivariant representatives. A fixed matching cannot pair a fixed vertex to a three-cycle, so its fixed-point contribution factors through the principal two-by-two block on the eigenlines. That block has permanent 1−1=0, independently of the signs. Hence the whole permanent is zero mod 3.

* If q≡−1 mod 3, identify F_q² with F_(q²). In its norm-one multiplication group take the cyclic subgroup of order m equal to the full 3-part of q+1. Its representing matrices have determinant one. No nonidentity element of this odd-order subgroup is an F_q scalar (the norm-one scalars are ±1), so it acts freely on the lines. Choose equivariant representatives on every orbit. Here n=q+1 and r=n/m is prime to 3, so the isotropic quotient obstruction proves the zero residue.

For example direct integer permanents at q=3,7,11,19 are −8, −384, 46080 and 219414528, respectively. The last three exhibit the two blind mechanisms even when the integer permanent is manifestly nonzero. No nonvanishing conclusion is asserted for either zero residue branch.
