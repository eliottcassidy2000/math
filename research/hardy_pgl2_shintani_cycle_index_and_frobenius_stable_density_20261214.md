# A Shintani cycle index and the density of Frobenius-stable subset classes

Let Q=q^d, let F:x↦x^q, and consider projective equivalence classes of k-subsets of P¹(F_Q). The [F₁₆ orbit census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) and the [even-field quadratic cycle index](https://github.com/eliottcassidy2000/math/blob/2ba6d94d72545e1d4222637582a27f5e9e432984/research/pgl2_quadratic_frobenius_coset_exact_even_field_cycle_index_20261214.md) become a formula at every field size and extension degree. In addition, for fixed d≥2 and k≥5 the proportion of projective classes fixed by F is
```
#{σ∈S_k : σ^d=1} · q^(-(d−1)(k−3)) · (1+O_(d,k)(1/q)).
```
This is a statement about unrestricted subset classes, not about the frequency of aliases in the five-phase escape model.

## Exact coset fixed-point input

For each conjugacy class b in PGL₂(F_q), use mass 1/|C(b)|. For n≥1 put h=gcd(n,d), u=n/h. The number f_b(n) of fixed points of the nth power of the associated coset permutation on P¹(F_Q) is:
- q^h+1 if b^u=1;
- one if b^u≠1 and b is unipotent;
- two if b^u≠1 and b is split semisimple;
- two if b^u≠1 and b is nonsplit semisimple and both n,d are even, and zero otherwise.

Then form c_b(ℓ)=ℓ^−1Σ_(j|ℓ)μ(ℓ/j)f_b(j). The stable class count is the coefficient of t^k in
```
 Σ_[b] |C(b)|^−1 ∏_ℓ (1+t^ℓ)^c_b(ℓ).
```
That is the twisted Burnside count. The nonidentity powers F^s are handled by putting the base size equal to q^gcd(d,s), or, equivalently, by using F^gcd(d,s), which fixes exactly the same classes. In particular all Frobenius orbit lengths on projective classes can be recovered by another divisor Möbius inversion.

## Why the power formula works

Use [Lang–Shintani descent for connected groups](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/jlms.12935), here in PGL₂ over the algebraic closure. For aF in the coset take x with a=x^−1F(x). Conjugating the commuting pair (aF,F^d) by x gives (F,bF^d), where b=xF^d(x)^−1 lies in PGL₂(F_q). The correspondence is invertible on conjugacy classes (apply Lang to F^d in the reverse direction), and a centralizer of the pair becomes C_PGL₂(F_q)(b). Thus the probability of a norm class is 1/|C(b)|. Its power-fixed points are common fixed points of F^n and bF^d, hence fixed points of the latter on P¹(F_(q^n)). There its u-th power is b^u, because F^d generates the cyclic Galois group over F_(q^h). If b^u=1, cyclic descent of the projective linear cocycle gives the split projective line over F_(q^h), with q^h+1 points. Otherwise the fixed points must be eigenpoints of b^u, exactly those of b. In the nonsplit case they lie over F_(q²) and F^d fixes them precisely when d is even.

## Asymptotic: only the identity norm contributes at leading order

For b=1 the permutation has cycle lengths ℓ|d, with c_b(ℓ)=q^ℓ/ℓ+O_d(q^(ℓ−1)). Selecting cycles of total size k gives
```
 [t^k]∏(1+t^ℓ)^c_b(ℓ) = q^k Σ_(Σℓm_ℓ=k, ℓ|d) ∏_ℓ (ℓ^m_ℓ m_ℓ!)^−1
                         + O_(d,k)(q^(k−1)).
```
The displayed constant is exactly #{σ∈S_k:σ^d=1}/k!. Divide by |PGL₂(F_q)|=q(q²−1).

For b≠1, write o for its order. If no n≤k has o|n/gcd(n,d), then all points in cycles of lengths ≤k are eigenpoints, at most two in total, and the coefficient for k≥5 vanishes. Only boundedly many classes remain, since all such orders are ≤k (split and nonsplit classes are parametrized by eigenvalue ratios up to inversion, plus the unipotent class). Every such class has weight O_k(1/q). A length-ℓ cycle count is O_(d,k)(q^floor(ℓ/2)), since any power contribution exceeding two requires u≥2. The total nonidentity contribution is therefore O_(d,k)(q^(floor(k/2)−1))=O_(d,k)(q^(k−4)). Ordinary Burnside over F_Q has identity term Q^(k−3)/k!·(1+O_k(1/Q)); the same small-order argument bounds the others by O_k(Q^(floor(k/2)−1)). Taking the ratio proves the claim. The strict inequality between the exponents is why k=4 is excluded.

Example: for k=6 and d=2 the constant is 76, the number of involutive permutations of six letters including the identity. Direct coset replays recover the F₁₆ stable profile and also verify odd characteristic, cubic descent, and a fifth-power orbit case. [Standalone replay](replay_hardy_pgl2_general_shintani_cycle_index_20261214.js).

## The separate four-point law

For k=4 use the six cross-ratio transformations (the S₃ action on F_Q outside 0 and 1). This makes the generic stabilizer nontrivial for the original projective action. Define ε₂(q)=1 in odd characteristic and 0 in characteristic two, and ε₃(q)=1 in characteristic three, 2 when q≡1 (mod 3), and 0 when q≡2 (mod 3). Set A=q if 2|d and A=ε₂(q) otherwise; set B=q+1 if 3|d and B=ε₃(q) otherwise. The exact stable four-class count is **(q−2+3A+2B)/6**.

Indeed, for a cross-ratio transformation g with order dividing d, gF has q+1 point fixed points by descent; remove the forbidden markings it fixes, namely three for the identity, one for a transposition and zero for a 3-cycle. Otherwise a fixed point must be a g-eigenpoint already rational over F_q. A transposition then has ε₂ eligible points after excluding its fixed forbidden marking, and a 3-cycle reads the roots of λ²−λ+1, giving ε₃. This extends the [binary square-field cross-ratio result](https://github.com/eliottcassidy2000/math/blob/212d2e180f64adec27d0056e935c08eea88468c9/research/weil_quadratic_frobenius_projective_subset_cycle_index_20261214.md). Dividing by the ordinary four-class count Q/6+O(1) gives leading fraction (1+3[2|d]+2[3|d])q^(1−d), instead of substituting k=4 into the generic formula. All eight coset replays match the exact four-point expression.

## Three meanings of descent

For fixed d and k≥5, almost every *Frobenius-stable class* has a setwise F-stable representative, but the proportion having a representative consisting entirely of F_q-rational points tends to **1/#{σ∈S_k:σ^d=1}**. For k=6 and d=2 this means 1/76, not 1. In particular the two notions should remain separate from [Euler's nonsplit F₁₆ chart obstruction](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md).

For the first assertion, a stable orbit without a setwise F-stable representative cannot contribute to the identity-norm class in the twisted Burnside sum: an identity-norm witness is conjugate to F, and conjugating the subset produces such a representative. Each stable orbit has mass one in the full sum and all masses are nonnegative. Hence there are only O_(d,k)(q^(floor(k/2)−1)) stable orbits without a setwise F-stable representative, the full bound on nonidentity-norm mass. For the second assertion, a projectivity over F_Q matching two k-subsets of F_q-rational points is already defined over F_q: it is determined by the images of three distinct points, all rational. Thus ordinary projective classes over F_q inject after base change, and those are exactly the classes with an all-rational representative. Divide q^(k−3)/k!·(1+O(1/q)) by the stable-class count proved above.
