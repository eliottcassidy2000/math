# All height gaps contribute exactly one determinant character

Extend [Weil's exact two-height seam](weil-two-height-cross-shear-determinant-and-center-map.md). Let p be odd, 0=a₀<a₁<⋯<a_k, and E=⊕_i (C_(p^(a_i)))^m_i with every m_i>0. Set d_i=a_i−a_(i−1), M_i=Σ_(j≥i)m_j, and U_d=(Z/p^d)^×. Let Q=(E[p])^r⋊Aut(E), with the natural action and r≥1. Then
```
Q_ab = ∏_i U_(d_i).
Z(Q) = {x∈U_(a_k): x≡1 mod p}, acting as common scalars.
The center map is x ↦ (x^(M_i) mod p^(d_i))_i.
```
In particular the image of the center has order p^D where D=max(0,max_i(d_i−1−v_p(M_i))), and the kernel has order p^(a_k−1−D). This is one character per *gap*, not per individual height difference or unordered pair.

## The suffix charts exist on the actual automorphism group

Represent endomorphisms by matrices of integer blocks, with row modulus p^(a_i); from a shorter column j to a taller row i entries are divisible by p^(a_i−a_j). The suffix i,…,k reduced modulo p^(d_i) is a multiplicative matrix read: omitted intermediate rows j<i contribute a factor divisible by p^(a_i−a_(i−1)) in every retained target row. The read is well defined despite the varying row moduli, which all dominate d_i on this suffix. Its determinant Δ_i is thus an actual character. On a block-diagonal automorphism with determinant units u_j, it is ∏_(j≥i)u_j mod p^(d_i). These characters are jointly surjective: choose u_k first, then descending choose u_i to correct Δ_i without disturbing already assigned higher suffixes.

## No extra characters survive

Invertibility on E/pE makes each same-height diagonal block invertible by its mod-p reduction. Eliminate the tallest block by two triangular shears, then proceed down the heights; corrections to the remaining diagonal blocks vanish mod p. The off-diagonal shears are derived (conjugate by a sign on one participating coordinate, and use that 2 is invertible). The same holds for transvections in each diagonal block, which generate the determinant-one subgroup by elimination over the local ring. Only diagonal determinants remain.

On adjacent heights a_i and a_(i−1), for any u≡1 mod p^(d_i) in U_(a_i), opposite elementary shears identify the diagonal unit u on the taller block with u on the shorter block reduced modulo p^(a_(i−1)). Explicitly for the two coordinates use an upper entry x=u−1 and a reverse entry 1; factoring their product into reverse shears and a diagonal gives determinant pair (u,u⁻¹). This is valid with mixed moduli: x is divisible by the required height difference, and u is a unit in both rows. These relations eliminate every digit above the gap d_i of the current tallest unit and fold its residue into the immediately shorter block. Starting at the top yields at most ∏|U_(d_i)| diagonal classes. The suffix characters already attain that number, proving equality. In Q, translation coinvariants vanish by the common scalar −1, so this also gives Q_ab.

A central element of Q has no translation component by −1. Within Aut(E), the independent signs make a central map block diagonal, and commuting with elementary transvections makes each block scalar. The cross-height maps equate scalars modulo the lower row heights, so they are reductions of a common scalar x. Its action on the translation bank is trivial precisely for x≡1 mod p. Evaluation of the suffix determinants now gives the stated center formula.

## Design rule: the smallest multiplicity budget that hides the whole center

The whole center dies in abelianization exactly when p^(d_i−1) divides every suffix count M_i. The minimum possible total multiplicity is therefore computed from the top down:
```
M_(k+1)=0,
M_i=p^(d_i−1) * ( floor(M_(i+1)/p^(d_i−1)) + 1 ).
```
Indeed positivity of m_i forces M_i>M_(i+1); the least admissible multiple above a smaller number never increases when that number decreases. The greedy choices consequently minimize every suffix sum, including the total M_1. For example p=5 and heights (2,4,6) require multiplicities (5,5,5) to hide the whole center, while p=5 and heights (1,3,6) require only (1,5,25). The centers have the same order 5^5. This is a Ferrers staircase with local precision tied to gaps and global visibility tied to cumulative multiplicities. The calculation concerns the affine piece, not its characteristic installation or the next ordinary rung of a coupled timer.
