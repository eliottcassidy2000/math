# Short-window higher-full exception bounds by a second core switch

Combine [Euler's higher-full cofactor shells](https://github.com/eliottcassidy2000/math/blob/f662cc30ffb42a6cf759c7fa1c5e4f76b8f47370/research/erdos-higher-full-retained-fraction-uniform-count.md) with his [square-case short-window switch](https://github.com/eliottcassidy2000/math/blob/16d3c912f3d698700592f891a1221fb3735aa65b/research/erdos935-short-window-two-sided-core-count.md). Fix r≥3,k≥3, put D=r²+3r+1, and let 1≤H≤X, Q≥1. The number of starts in [X,X+H] for which the r-full part of the block retains at least a 1/Q fraction is
```
≪_(r,k) 1
   + (H/X^((r−1)/r))^(2r/(2r+1)) Q^(2r/[k(2r+1)])
   + X^((r+2)/D) Q^(r(r+3)/(kD)).
```
In particular for a fixed retained fraction and r=3, the local exponent is **5/19** up to windows of length X^(37/38), compared with **2/7** across the whole dyadic band. The result counts exceptions and does not establish an all-start assertion.

## Switch the largest remainder coordinate, but count the rest

Use the exact site factorization n+i=a u^r ∏_(j=1)^(r−1)b_j^(r+j). The bounded small-prime seam gives ∏a_i≪Q. Put B=∏b_j^((r+j)/(r+1)); as in the earlier theorem, weighted remainder vectors B≤Y number O_r(Y). Fix a cofactor a and suppose B>Y. We can enumerate u first, up to
```
U₀ ≍ X^(1/r) a^(−1/r) Y^(−(r+1)/r).
```
If the upper bound is below one there are no terms. At fixed u and b₂,…,b_(r−1), set D′=∏_(j≥2)b_j^((r+j)/(r+1)). The allowed integer values of b₁ lie in an interval of length
```
≪ H X^(−r/(r+1)) a^(−1/(r+1)) u^(−r/(r+1)) / D′.
```
This follows from the mean-value theorem on the two endpoints. Summing lengths over the other b_j uses ∑1/D′≪_r1 because every exponent in that denominator exceeds one. Summing over u gives the length contribution
```
≪ H X^(−(r−1)/r) a^(−1/r) Y^(−1/r).
```
The rounding terms cannot use that same weight. At given u, the number of possible other vectors is
```
≪ (X/(a u^r))^(1/(r+2)).
```
Indeed drop b₁, choose b₂ last, and sum independently over j≥3 with exponents (r+j)/(r+2)>1. Summing u^(−r/(r+2)) through U₀ thus gives the endpoint contribution
```
≪ X^(1/r) a^(−1/r) Y^(−β),    β=2(r+1)/(r(r+2)).
```
This extra counting layer is absent when there is only the single square-case remainder. Positivity and integer endpoint errors are unchanged by a bounded site shift.

## Balance two named shells without a logarithm

Name the two smallest cofactors and put them in dyadic shells U≤V with UV^(k−1)≪Q. For either shell W, the preceding estimate, summed over cofactors in the shell, is
```
≪ W^α (M_H Y^(−1/r) + M_E Y^(−β)),
α=(r−1)/r,  M_H=H X^(−α),  M_E=X^(1/r).
```
If both cores are small, there are O(UVY_UY_V) coefficient pairs. Each fixed pair has at most one start in the whole dyadic band by the earlier integer determinant test (r≥3), so the same bound applies in the shorter interval.

For h∈{H,E} let t_H=r,t_E=1/β. For a candidate count T set
```
Y_W = max_h (M_h W^α/T)^(t_h).
```
If one shell's cutoff is below one, every core at that site can be counted by using the cutoff 1 (or 1/2 to include B=1), already at cost O(T). Otherwise the large-core sides cost O(T), and the small-core cost is O(T) when T is the maximum of 1 and the four quantities
```
T_(h,g) = [M_h^(t_h) M_g^(t_g)
          U^(1+αt_h) V^(1+αt_g)]^(1/(1+t_h+t_g)).
```
The additive 1 per shell is unnecessary: if the maximum of the four quantities is below one, at least one cutoff is below one for that choice of T, so the same one-site estimate applies. Finite-x constants can be absorbed without adding a logarithm.

For each of the four terms set A=1+αt_h,B=1+αt_g. The ratio of the largest to the smallest possible A,B is strictly below two. For U=2^u,V=2^v with u≤v, write d=v−u and L−u−(k−1)v for the slack from the product constraint. Then
```
Au+Bv = ((A+B)/k)(u+(k−1)v) − (((k−1)A−B)/k)d.
```
Both slack and d have geometric summability because k≥3. Each term therefore sums to O(its value with U=V=Q^(1/k)), up to the fixed seam constant. At equal shells the mixed (H,E) term is a weighted geometric mean of the pure (H,H) and (E,E) terms: the weights are (1+2t_H) and (1+2t_E). The pure terms simplify to the displayed bound. The transition for Q fixed is H=X^(1−1/(2D)); below it the rounding term dominates.

This proof uses the physical remainder vector, not the auxiliary signed labels of the [second-layer remainder law](https://github.com/eliottcassidy2000/math/blob/d73455f21c7fbb35f7e405a24b9b65f16d80e7bf/research/erdos-higher-full-remainder-second-layer-tail.md). The [first-crossing CRT estimate](https://github.com/eliottcassidy2000/math/blob/564956eab70e41b75ebf63fb14ee3f7798738ace/research/erdos-powerful-block-local-law-two-thirds-range.md) is a different use of preserving the integer endpoint error; the [ordered cofactor shell argument](https://github.com/eliottcassidy2000/each-problem/blob/4d9688d0c90e71bdc8570c251e2093e1f0bc7550/erdos-935/log-free-ordered-cofactor-short-windows.md) preserves the two site marks while charging the losing cofactor scales.
