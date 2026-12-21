# A seven-probe rank-six bank would need three nonlinear kernel pairings

For the [open rank-six probe case](https://github.com/eliottcassidy2000/math/blob/ed35ceeb06d28e3a52a722a7f9a043fea59ccfdc/research/erdos-automorphism-tower-uniform-displacement-probe-budget.md), write the map at bank value v as an invertible matrix M(v):A→Z for v≠0, with dim V=6 and dim A=dim Z=7. Its rank-one seam is zφ, with z≠0 and φ≠0, and M(v)+zφ must also be invertible. Write X=ker φ and Y=Z/⟨z⟩. Then the complementary bilinear map
```
β: V×X → Y,   β(v,a) = M(v)a mod z
```
has rank five under contraction by **every nonzero vector in any of the three legs** V, X, Y*. In each of its three two-leg pairings, the zero relation on the 63 nonzero labels is a perfect matching.

First, M(v)⁻¹z lies in X by the determinant lemma, so the V-contractions of β have rank five. For each nonzero a∈A the map v↦M(v)a is injective, so if a∈X the contraction of β has at most one nonzero kernel vector. Counting the 63 matched pairs from the V side shows every nonzero a∈X has exactly one. For the third leg let λ be a nonzero element of Y*, a form on Z vanishing at z. The map v↦λ M(v) is injective (each M(v≠0) is invertible), so the rank after restricting to X drops by at most one. Counting the 63 unique annihilators of the V-contractions shows every nonzero λ drops by one. This proves rank five on the last leg too; applying the same counting using the X-contractions proves the remaining perfect matching. This is a necessary tensor criterion, not just a condition on one choice of basis.

The V-to-X and V-to-Y* matching maps must be *nonlinear*. For the V-to-X map, a linear null partner a(v) would make M(v)a(v)=z for every v≠0. Reading a functional taking z to one says a quadratic Boolean function is the indicator of v≠0, impossible in dimension six. For V-to-Y*, use α∈A with φ(α)=1. For the unique nonzero annihilator λ(v), invertibility forces λ(v)M(v)α=1; a linear λ(v) gives the same contradiction. The third matching is nonlinear too, by an intrinsic test which also proves the first two facts without using the borders: if a matching were a linear map between two legs, use its invertibility to identify those legs. Every contraction on the remaining leg would then be an alternating bilinear form, because a vector paired with itself is a zero under the matching. Alternating forms have even rank, contrary to rank five. This argument applies to all three matchings.

## No binomial field multiplication pencil at rank six

In particular β cannot be of the form of two nonzero Frobenius monomials over F₆₄ after arbitrary changes of the three linear coordinates:
```
β(u,v) = a u^(2^i) v^(2^j) + b u^(2^k) v^(2^l),   ab≠0.
```
By Frobenius changes on u and v and overall scaling normalize to uv+c u^(2^r)v^(2^s), where r,s are residues modulo six. Rank five in each input leg forces gcd(r,6)=gcd(s,6)=1: the equation v^(2^s−1)=c⁻¹u^(1−2^r) must have exactly one nonzero solution for every u≠0, and likewise with u and v reversed. Thus r,s are 1 or 5. Rescaling one input absorbs c, since the relevant power is invertible on the 63 nonzero field elements. If r=s, then β(u,v)=w+w^(2^r), w=uv. All images lie in one fixed trace-zero hyperplane, contradicting the third-leg test. If r≠s, the null partner v is a Frobenius power of u: for (r,s)=(1,5), it is v=u², and for (5,1), v=u³². Either contradicts the quadratic-border test above. Therefore a potential seven-probe bank at rank six is not hidden in a two-monomial field pencil of this kind. The general seven-versus-eight question remains open.
