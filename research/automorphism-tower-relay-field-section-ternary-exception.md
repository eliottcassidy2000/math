# Complete field-quotient splitting criterion at p=3: the quaternion two-leg exception

Shannon's [all-network integral splitting theorem](https://github.com/eliottcassidy2000/math/blob/46d3220b58ef6247aa55707fedbf922ec1ed6eed/research/shannon-relay-field-quotient-complete-integral-splitting-criterion.md) covers p≥5. At p=3 there is an exact exceptional local symmetry: a thick two-vertex SL₂ chamber *does* lift all the way, whereas every thick chamber of size at least three is forbidden. This is a finite realization of the quaternion/tetrahedron theme, not an analogy.

**Theorem.** In any finite relay network at p=3, its quotient by the p-core has an integral group-theoretic section iff every reciprocal zero-cost chamber of size at least 3 has height 1. Chambers of size 1 or 2 may have arbitrary height. In particular the p≥5 restriction on nonsingleton thickness changes exactly at dimension two.

## 1. Cohomology removes the external routes for a chamber of size at least three
For H=SL_m(F₃), m≥3, H is perfect (each root is a commutator through a third root). We show H¹ on natural, dual and trivial modules vanishes. For even m use central −I on the natural/dual, as in Shannon. For odd m≥5, normalize a cocycle by averaging over the diagonal sign torus. Its root-centralizing subtorus t_i=t_j contains a sign change of each coordinate (for an outside coordinate use another outside coordinate to balance determinant). Thus no natural fixed vector remains, and elementary generators force the cocycle to vanish.

At m=3 the root-centralizing sign subtorus fixes exactly the third line. For a cocycle f normalized on the diagonal torus, write f(t_ij(1))=c_ij e_k with {i,j,k}={1,2,3}. The Steinberg relation
```
t_ij t_jk = t_jk t_ij t_ik
```
at parameters one, together with the cocycle identity, gives on the left c_ij e_k+c_jk e_i and on the right c_ij e_k+(c_ij+c_ik)e_j+(c_jk+c_ik)e_i. Comparing coefficients forces c_ik=c_ij=0. Vary the distinct triple to kill every root. The dual follows by transpose-inverse automorphism of H. Trivial modules give zero H¹ by perfection. This handles the one small odd-rank torus where the earlier fixed-space proof alone would not work.

Apply Shannon's layer-by-layer zero-cost cross normalization to any proposed section restricted to a thick m≥3 factor, now with these ternary H¹ statements. This normalizes all off-block entries to zero mod 3 at once, so the thick pivot modulo 9 is an actual homomorphic lift of H to GL_m(Z/9).

## 2. Commuting transvections obstruct the thick m≥3 pivot
A lift of a single ternary transvection may have order three: for T=I+E_12+3B its cube is
```
T³ = I+3(E_12+E_12 B E_12) mod 9.
```
Thus order three forces B_21=−1 mod 3. But take also the commuting field transvection I+E_13, lifted as U=I+E_13+3C. Commutation of the lifts modulo 9 demands
```
[B,E_13]+[E_12,C]=0 mod 3.
```
The (2,3) entry of this equation is precisely B_21=0, contradiction. This argument works inside any m≥3, using two root directions in one row. It eliminates every thick m≥3 chamber independently of relay round trips. Notice the subtle contrast with p≥5: the single-transvection test fails at p=3, yet the paired relation is decisive.

## 3. Explicit integral lift of the exceptional SL₂(F₃)
Work over Z₃. Choose b with b²=−2, b≡1 mod 3, by Hensel lifting; equivalently solve successively at each finite modulus since 2b is a unit. Put
```
i = [[0,1],[-1,0]],
j = [[1,b],[b,−1]],
k=ij.
```
They have determinant 1, i²=j²=k²=−I, and ij=−ji. They generate the quaternion eight-group. The quaternion element
```
q = (−I+i+j+k)/2
```
has norm/determinant 1, trace −1, and q²+q+I=0, hence q³=I. Direct quaternion multiplication shows conjugation by q cycles the three imaginary units (one of the two cyclic orientations). Thus Γ=⟨i,j,q⟩ is a binary tetrahedral subgroup of order 24.

Reduction mod 3 is injective: the eight distinct quaternion matrices remain distinct (i,j anticommute with square −I), and q retains order three since i+j+k is not a scalar multiple of I mod 3. A subgroup of order divisible by both 8 and 3 inside SL₂(F₃), of order 24, is the whole group. Therefore Γ→SL₂(F₃) is an isomorphism. The same Γ reduced modulo 3^h is still faithfully mapped onto SL₂(F₃), yielding a section for every h≥1. All its matrices lie in the internal SL₂(Z/3^h) block actually present in the relay group.

## 4. Global section and structural meaning
If all sizes ≥3 have height 1, use the exact field groups in those diagonal blocks and the quaternion Γ in each thick size-two block. Distinct diagonal factors commute, so their product gives a section of the entire reductive quotient. Conversely §1–2 eliminate any thick size ≥3 regardless of the cross network or whether other size-two factors are present. This proves the theorem.

This is a literal 2→3 change in the arithmetic geometry: in degree two the hidden fourth quaternion coordinate closes the ternary order-three lift; adding a second independent same-row root makes the commuting relation impossible. The distinction fits the earlier tournament triangle/tetrahedron and Platonic binary-tetrahedral discussions, but the proof is a simultaneous matrix-and-cocycle obstruction, not a statement about the number of Fermat primes. In absolute-shtuka language it is a concrete integral-lift test: equal residue maps can each lift separately while their shared relation cannot.
