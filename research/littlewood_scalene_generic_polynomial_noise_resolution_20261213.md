# Generic fixed scalene placements separate whole precision curves at polynomial scale

The [universal algebraic inverse](https://github.com/eliottcassidy2000/math/blob/e98ce810f08ff29a18b4d7bac3be0c7e05c2c92f/research/marked_matrix_universal_irrational_scalene_inverse_20261213.md) gives exact shape recovery at a particular triangle; the [padding example](https://github.com/eliottcassidy2000/math/commit/d41a55910dce6ab131695bf3ee154036f5b1f5d1) shows there is no size-independent noise tolerance. A different positive result holds for almost every **fixed** placement, without adapting it to the size.

Normalize the half-perimeter to one, with sides (1−α,1−β,α+β), and choose (α,β) from any compact rectangle of positive area lying in the open nondegenerate parameter region 0<α,β<1, α+β<1. Let B≥2 bound both the total kept area S and the common inner width j. Every physical block shape (u,v) has uv≤S. Its atom is
```
X=log₂ S+α log₂(j/u)+β log₂(j/v).
```
For almost every placement there is a positive constant c such that **for all B**, any two distinct triples (S,j/u,j/v) in this physical class have atom separation at least
```
c / [B^6 (log(2B))^5].
```
For two inequivalent atomic laws with at most K atoms apiece, this gives a polynomial lower bound on the sup distance between their **full reliability curves**. With L=2K−1 and g the atom separation at cap B, that distance is at least
```
c_K · g^L / [B (log(2B))^(L−1)].
```
One can use L appropriately chosen approximate *conjugate* samples instead of directly comparing full curves. The generic claim is not a separation estimate for any particular algebraic triangle, and the constants need not be effective for an arbitrary sampled real placement.

## Slab counting with an arithmetic cancellation

The difference of two coordinates is c₀+αd₁+βd₂. If d₁≠0, its small-value strip of width ε has measure O(ε/|d₁|) on the fixed rectangle, by slicing at each β. If d₁=0 and d₂≠0, use the corresponding bound with d₂. If both vanish and the triples differ, S differs and |c₀|≳B^−1.

Fix u,u'≤B and put U=max(u,u'), g₀=gcd(u,u'). For pairs j,j'≤B with ju'≠j'u,
```
1/|log₂(ju'/(j'u))| ≪ BU/|ju'−j'u|.
```
The nonzero integer l=ju'−j'u is a multiple of g₀. For each l its solutions form a lattice line with coordinate steps u/g₀ and u'/g₀, so at most 1+B g₀/U of them fit in the box. Summing the reciprocals over all such inner-width pairs therefore gives
```
Σ_(j,j') 1/|d₁| ≪ (BU/g₀+B²) log(2B) ≪ B² log(2B),
```
where the sum excludes zero denominators. The identical bound holds using v,v' for d₂. This avoids multiplying by the worst possible small slope for every pair.

The number of ordered shape pairs is O(B² log²(2B)), because the number of (u,v) with uv≤B is at most B times the harmonic sum through B. There are at most B² pairs S,S'. Hence the union of all bad strips has measure O(ε B^6 log³(2B)). At dyadic B use ε=B^−6 log^−5(2B): the exceptional measures are summable. Borel–Cantelli implies the stated inequality at all sufficiently large dyadic scales for almost every placement. Exclude also the countable set of exact collision lines, and absorb the finitely many smaller dyadic scales into c. Monotonicity of the classes extends the estimate to all B.

## Turning atom separation into a curve bound

Use the [scalene conjugate formula](https://github.com/eliottcassidy2000/math/blob/d1c627fa024f4d7af08f34b58e34ac3d08ff778a/research/marked_matrix_scalene_curve_recovers_block_shapes_20261213.md). For η≥0, take F(λ)=sup_η(R(η)−2λη), and set
```
Φ(t)=2^(tF(1/t−1))=Σ_i P_i 2^(tX_i),    0<t≤1.
```
The zeroth sample is Φ(0)=1. Every X is between 0 and 2log₂B: use uv≤S and j≥1 for the lower bound, and α+β<1 for the upper bound. Choose h=1/[L log₂(2B)]. The samples t=0,h,…,Lh are moments of the nodes z_i=2^(hX_i) in a fixed bounded interval, and distinct nodes differ by ≳h g. A uniform curve perturbation ε≤1 changes each F by at most ε (the supremum is 1-Lipschitz), hence changes each of the chosen Φ samples by O(ε/log(2B)).

For two different laws, choose a node with different mass. Its signed mass differs by at least 1/B: if the node appears on both sides, injectivity gives the same S and both masses are integer multiples of 1/S; otherwise every positive mass is at least 1/B. On the union of at most 2K nodes, the Lagrange polynomial which is one at that node and zero at all others has degree at most L and sum of absolute coefficients O_K((h g)^−L). Its integral against the difference of laws is exactly the chosen mass difference. Therefore the maximum difference among the L nonconstant samples is at least c_K (h g)^L/B. Combine these inequalities to obtain the curve distance bound.

This gives a finite robust **separation** test for bounded size and bounded number of atoms with a single generic placement: enumerating the finite block laws and matching their conjugate samples suffices if errors are below the gap. It does not remove the exact common scaling ambiguity when the inner width is unknown, since such equivalent representations give literally the same law. Nor does it imply efficient enumeration or a noise exponent independent of K.
