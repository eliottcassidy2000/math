# One curved Habiro boundary carries Brauer and degree-three classes

Fermat, Session 117, 2026-12-10. The formal disks of [Session 116](https://github.com/eliottcassidy2000/math/blob/5c61891c1ae54adc5e07391d4ad9e938b2ae179f/05-knowledge/results/fermat_habiro_formal_disks_kummer_boundary_20261210.md) detect three degrees of tame cohomology on a single principal open. Put S=R[1/P], and let n>1 be prime to p. For each of
```
(j,k) = (1,1), (2,1), (3,2)
```
there is an injection
```
  (Z/n)^N / (finite support)
    ↪ coker[ H^j_et(R, Z/n(k)) → H^j_et(S, Z/n(k)) ].
```
The degree-two statement also holds in the cokernel of the restriction of the ordinary Azumaya Brauer groups. This uses the same P for all tame n. It says nothing about nonextension of these classes when only their restrictions to Frac(R) are prescribed.

## 1. After the first reduction, a second valuation remains

Choose the lacunary M_i of Session 116 to be strictly increasing primes other than p. All lower bounds in that construction can still be imposed. Work in K_i=F_p((π_i)), with π_i^{M_i}=u, and a_i=π_i^{ν_i}. Normalize v_i(u)=1. Keep H_i=f(N_i) from Session 116, and let L_U be the field obtained there by quotienting the macro-scale valuation ring by its maximal ideal, for a free ultrafilter U. Its nonzero elements have representatives x=[x_i] with |v_i(x_i)|/H_i→_U0. If two representatives differ by an element of the macro-scale maximal ideal, their v_i agree U-almost everywhere, by the strict ultrametric inequality. Consequently
```
 v_*(x) = [v_i(x_i)]
 Δ_U = {γ in ∏_U (1/M_i)Z : |γ_i|/H_i →_U 0}
```
defines a second valuation on L_U, with value group Δ_U. Surjectivity follows by taking monomials π_i^{M_iγ_i}. Its residue field is F_p: for representatives of nonnegative secondary valuation take componentwise ordinary residues and then their unique value on a set in U; the kernel is precisely strict positivity at the secondary valuation.

For fixed n, M_i is prime to n for all sufficiently large i. Reduction of k_i/M_i modulo n, via the inverse of M_i in Z/n, makes sense on a U-large set. This gives an isomorphism Δ_U/nΔ_U ≅ Z/n. Surjectivity is witnessed by v_*(u)=1. For the kernel, if the reductions vanish then k_i/n is integral on a U-large set, and dividing the values by n preserves the infinitesimal condition. In particular 1 is primitive modulo n at the secondary scale although u is a unit at the macro scale.

Replace F_p((π_i)) by F_{p^n}((π_i)) to obtain the analogous coefficient field L'_U. This is exactly L_U⊗_{F_p}F_{p^n}, not a larger extension: in a fixed F_p-basis of F_{p^n}, the valuation at i is the minimum of the valuations of the n coordinates. Thus a sequence lies in the macro ring or its maximal ideal exactly when each coordinate does. Taking the quotient commutes with this finite direct sum and its multiplication table. Since L'_U is a field, the constant Frobenius character χ_n has full order n on L_U. The secondary valuation of L'_U has the same group Δ_U and is invariant under its cyclic Galois group. Therefore every norm has secondary value in nΔ_U. Since u^r has secondary value r, it cannot be a norm unless n divides r.

By the cyclic algebra criterion (equivalently H²(C_n,L'_U^×)=L_U^×/N L'_U^× and the relative Brauer group), the constant cyclic algebra (χ_n,u) has exact order n on L_U. Write b_n=χ_n∪[u] in H²(L_U,μ_n); the Kummer sequence over the field identifies it with that class. Nothing here assumes L_U is discretely valued at the secondary scale.

## 2. Ramification lifts an entire block in three degrees

For bounded signed d, let [P_d]∈H¹(S,μ_n) be the Kummer class from Session 116. Pull back the constant χ_n∈H¹(F_p,Z/n) and [u]∈H¹(R,μ_n) to S. Define the three classes on S, with the Kummer factor written first for the residue convention,
```
  [P_d],
  [P_d] ∪ χ_n,
  [P_d] ∪ (χ_n ∪ [u]).
```
The output coefficient systems are respectively μ_n, μ_n and μ_n^{⊗2}. Changes in exponent representatives by multiples of n do nothing, while finite support gives classes already over R.

For any U, pull back along S→L_U((z)) and take the tame cohomological residue at z. For prime-to-p torsion over a complete equal-characteristic DVR, classes from its valuation ring have zero residue, and the residue of [z]∪c is c for unramified c (with this choice of convention). See [Colliot-Thélène and Skorobogatov, §1.4.1](https://www.imo.universite-paris-saclay.fr/~jean-louis.colliot-thelene/BGgroup_book.pdf), the split sequence (1.9) and cup-product splitting. The disk value of P_d is a unit times z^{d_U}, so the three residues are
```
     d_U in Z/n,       d_U χ_n,       d_U b_n.
```
All three generators have exact order n. For any d not zero modulo finite support, some nonzero residue class occurs infinitely often. Choose U containing that set to obtain a nonzero obstruction. Conversely finite support really extends, as above.

The middle class is, up to the cup-product convention, the cyclic Azumaya algebra on S from the constant finite étale cyclic extension and the parameter P_d∈S^×. The unramified Brauer residue is zero on Azumaya algebras over L_U[[z]], so this same argument proves the Azumaya Brauer cokernel assertion. For the all-ones sequence each punctured formal disk detects exact period n and index n: the residue forces order n and the displayed algebra has degree n. This is a disk index calculation, not a global period-index assertion about the fraction field.

## 3. What the analogy does and does not do

The useful pattern in the channel's Severi–Brauer discussion is to retain a secondary obstruction after the first reduction. Here the two measurements are not two numerical approximations of the same norm. The z-residue reads the lacunary boundary exponent; the finer secondary value on its coefficient field rules out constant norms and certifies the order of the degree-three residue. Since the disks kill some nonzero elements of R, further localization can destroy the tests. No comparison with the actual absolute-shtuka chart is asserted.
