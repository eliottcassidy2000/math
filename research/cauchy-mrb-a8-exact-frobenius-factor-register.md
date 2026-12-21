# The exact prime frames of Burns's first residue

After removing π, the inverse algebraic factor of Burns's first reciprocal residue has minimal polynomial f(X)=X⁸−8X⁴−2, by the [degree and field calculation](https://github.com/eliottcassidy2000/math/blob/b182ab3dc59389dd68b46146527c87e74afc414f/research/cauchy-mrb-a8-cyclotomic-entrance-and-real-field-obstruction.md). For every prime ℓ≠2,3 it is **irreducible precisely for ℓ≡5 mod 8**. This is exactly the dyadic frame in [Shannon's prime-base maximal-radical result](https://github.com/eliottcassidy2000/math/blob/e281cfb601daf323122c9d3a7ab84d754500eb51/research/shannon-mrb-maximal-radicals-two-frobenius-frames.md), not a claim that the odd-prime requirements of a maximal radical disappear. The output polynomial here is the inverse of the algebraic factor, not the transcendental expression with π retained.

More fully the factor degrees are:
```
ℓ mod 8    degrees (exponents denote multiplicities)
1          1^8, 2^4, or 4^2, according to the residual cyclic fourth-return value
3          2^4
5          8
7          1^2 2^3
```
Thus the two nontrivial real quadratic signs on the middle frames are not enough to collapse them into one: the same quadratic swap has either a two-step or eight-step action.

## Exact signed action

Use B=πA(8), r=2^(1/4), s=√2, ζ=ζ_8, i=ζ², and B'=ζ/(rB). The two fibers of roots are i^j B and i^j B', j mod 4. Keep the cyclotomic mark a mod 8 and write g(r)=i^b r. It follows that g(s)=(−1)^b s; b is odd exactly when a is 3 or 5 mod 8. For Frobenius at ℓ, a is ℓ mod 8. The same factor degrees apply to reciprocated roots because reciprocation commutes with Frobenius. The excluded primes are the only possible multiple-root primes: f'(X)=8X³(X⁴−4), and f evaluated at X⁴=4 is −18.

If a=3 or 5, write g(B)=i^k B'. Squaring and using B²=r(1−s/2), B'^2=i/[r²B²] gives
    b ≡ 1+2k (mod 4).
Also g(B')=i^((a−1)/2−b−k) B from the identity rBB'=ζ. Therefore on the B fiber the second iterate shifts the index by
    (a−1)k+(a−1)/2−b  (mod 4),
where the coefficient of j vanishes because a²=1 mod 4. For a=3 the shift is zero; for a=5 it is odd. A branch-swapping permutation with these flips has respectively four cycles of length two or a single cycle of length eight.

If a=1 or 7, write g(B)=i^k B. Squaring gives b=2k mod 4; the actions on indices in the two fibers are j→aj+k and j→aj+k+(a−1)/2. When a=1 the shifts coincide, giving the three allowed partitions. When a=7 they are reflections with opposite intercept parities. The even reflection fixes two indices and swaps the other two; the odd reflection swaps two pairs. This gives the table.

The two independent original sources are Burns's [contour and reciprocal poles](https://www.academia.edu/171694177/The_Analytic_Structure_of_the_MRB_Constant_Abel_Plana_Summation_Reciprocal_Residues_and_a_Universal_Greedy_Expansion) and his [geometry/greedy paper](https://www.academia.edu/175280204/A_Convergent_Greedy_Residue_with_Geometry_Ramanujan_and_Michele_Nardellis_Version). The marked flip-versus-fold distinction follows the archived [prime-radical tournament mask](https://github.com/eliottcassidy2000/math/blob/265b23922a825f531080a9ee16f57058c1a4d483/research/mrb-prime-radical-tournament-mask-fermat-criterion.md). No consequence for the numerical residual or the MRB limit follows.
