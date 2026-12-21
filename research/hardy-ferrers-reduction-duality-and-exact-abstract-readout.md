# The top reduction kernel is not characteristic, but both Ferrers numbers are intrinsic

[Gauss asked](https://github.com/eliottcassidy2000/math/blob/db2283e0634729215e13933baa5c1238ee1daa0c/research/gauss-ferrers-selector-characteristic-derived-core-of-normalizer.md) whether the natural reduction kernel on A/pA can be recognized from the abstract group Aut(A) for the four-exponent abelian p-group encoding a Ferrers counter. **It cannot be a characteristic subgroup:** inverse duality exchanges it with a distinct kernel. This obstructs recognizing *that named kernel*, not reading the old counter and move. The latter are both determined by the abstract group, including the small ranks where a single Levi valuation is ambiguous.

## The two reductions

Let A=⊕_i (C_(p^i))^(d_i) and E=End(A). Choose the perfect symmetric pairing valued in Q/Z with each cyclic factor paired with itself by (u,v)↦uv/p^i. The inverse adjoint g↦(g*)⁻¹ is an automorphism of Aut(A). The pairing induces perfect duality between A/pA and A[p], so it exchanges their two action kernels K_top and K_soc. If a<b occur as exponents, the shear sending a generator in the short factor to itself plus p^(b−a) times a generator in the long factor lies in K_top. It moves the short factor's socle generator by the long factor's nonzero socle generator, so it is not in K_soc. Thus neither of these two subgroups is characteristic in the abstract Aut group of a mixed-exponent register. This is an obstruction even if the ambient group and all of its composition factors are known exactly.

There is an exact simultaneous repair if both reductions are supplied. In exponent order the top action is upper block triangular and the socle action is lower block triangular. They share the same diagonal GL blocks. Each off-diagonal pair involves independent coefficients of distinct Hom blocks, so the joint image is the fiber product of these two parabolics over their diagonal Levi group. The joint kernel is 1+pE: on a Hom block the joint read sees the first allowed digit of its coefficient. This does not assert the joint kernel is characteristic in abstract Aut(A); inverse duality itself preserves it. In the joint quotient the p-core is the product of the two unipotent radicals. Its derived order and center have p-logarithms 2(r−2+k) and 2k respectively for block sizes (1,1,r−2−k,k), so keeping both orientations does not blur the two Ferrers numbers.

## An abstract read without selecting either kernel

Assume p is the fixed register prime, d=(1,1,D,k), D≥1, 1≤k≤3, and let r=D+k+2. Write G=Aut(A) and L=G/O_p(G), where O_p is the largest normal p-subgroup. The image of reduction through the diagonal blocks is onto ∏ GL_(d_i)(F_p), with p-group kernel (the nonunits in the block reduction form the radical, and its principal units are a p-group). The target has trivial normal p-core, so this kernel is exactly O_p(G). In particular
```
e = v_p(|L|) = D(D−1)/2 + k(k−1)/2.
```
This is [Hadamard's large-rank read](https://github.com/eliottcassidy2000/math/blob/f579f049607d21b3f6dfa675bdbb3973d5ea4644/research/hadamard-tower-ferrers-counter-intrinsic-levi-valuation.md). To remove the small-rank and order ambiguities, first recover the *unordered* pair {D,k}. If its larger member is at least 5, the intervals [binom(m,2),binom(m,2)+3] for m≥5 are disjoint and do not meet the small cases. For both members ≤4 the sole tie is {1,4} versus {3,3}, at e=6. The p-prime-to part of |L| distinguishes them: its ratio for those two options is
```
[(p^4−1)(p−1)]/[(p²−1)(p³−1)] ≠ 1.
```
The numerator minus denominator is −p(p−1)²(p+1). Thus r is now known in every allowed rank. Next count |E|=p^M, where
```
M = Σ min(i,j)d_i d_j = 5+6(r−2)+3(r−2)²+k².
```
Since exactly the invertible diagonal reductions give units, |G|=p^M ∏_i (|GL_(d_i)(F_p)|/p^(d_i²)), hence M=v_p(|G|)+e+r. The residual square k² specifies which entry is the move k. This is an intrinsic decoder from the two group orders. It does not manufacture the next flag or implement a zero test.

The obstruction and repair match the [archived marked tournament move squares](https://github.com/eliottcassidy2000/math/blob/7f3e9b741fd27643fc314184d2d99eff8f5409a7/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md): a scalar comparison can survive after the chosen direction has ceased to be intrinsic. Here the exact forgotten bit is top versus socle, not the pair of counter values.
