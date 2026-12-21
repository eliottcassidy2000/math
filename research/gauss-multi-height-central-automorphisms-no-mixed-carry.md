# Multiple height gaps do not interact inside the central-automorphism group

Use the [many-height determinant seam](gauss-multi-height-affine-determinant-seam.md). Write k for the number of heights, d_i for adjacent gaps, l_i=d_i−1, L=a_k−1, and M_i for suffix multiplicities. For k≥2, the group of central automorphisms of Q (those inducing identity on Q/Z(Q)) is abstractly
```
Aut_cent(Q) ≅ ∏_i C_(p^(l_i)).
```
In the named determinant coordinates its law is coordinatewise, with possibly nonlinear *single*-coordinate corrections. In particular, no mixed height carries survive in this group, even if the ambient affine group itself has powerful mixed shears. This is not a claim that all central automorphisms lie in Z(Aut Q).

## Proof and precision reason

A central endomorphism is g↦g f(g) for f∈Hom(Q_ab,Z(Q)). The restriction to the center is 1+f i, where i is the center map. Such an endomorphism is an automorphism exactly when this restriction is invertible: it is already identity on the central quotient. At p, identify Q_ab,p with ⊕ C_(p^(l_i)) and Z(Q) with C_(p^L) by compatible principal-unit generators. The given center map sends 1 to the coordinates M_i. The i-th homomorphism coordinate is f_i mod p^(l_i), meaning the source generator is sent to p^(L−l_i) f_i. Thus f i acts by the scalar
```
λ(f)=Σ_i M_i p^(L−l_i) f_i mod p^L.
```
For k≥2 all L−l_i≥1. Consequently 1+λ(f) is always a unit and every central endomorphism of this form is invertible. Composition is f+g+λ(f)g. In coordinate j, the contribution from i≠j vanishes because
```
L−l_i−l_j = (k−1)+Σ_(h≠i,j) l_h ≥ 1.
```
Hence the j-th law is
```
x ⋆ y = x+y+M_j p^(L−l_j)xy mod p^(l_j).
```
This local group is cyclic of order p^(l_j): if the correction coefficient vanishes, it is additive; otherwise write that coefficient p^c u with u a unit and c≥1, and use x↦1+p^c u x modulo p^(c+l_j). The target is the cyclic depth-c subgroup of principal units, and the formula is multiplicative there. This proves both the group type and the absence of mixed terms without assuming the chosen coordinates are characteristic under every automorphism of Q.

For k=1 exactly the same chart gives the cyclic group C_(p^L) when p divides M_1, and U(p^L) otherwise (taking the trivial group when L=0). In the latter case the valid x are precisely those with 1+M_1x a unit. The k≥2 argument shows why this extra tame factor cannot arise when there are several height gaps.

## Consequence for the whole next center

Every member of Z(Aut Q) centralizes Inn(Q), so it lies in Aut_cent(Q). Thus Z(Aut Q) is the invariant subgroup of the cyclic-coordinate group above under the actual action of Aut Q. In particular, its exponent is at most p^(max_i(d_i−1)), and it is trivial if all adjacent gaps are one. If all gaps are one, **the next ordinary Aut is centerless** even though Q can have a center of order p^(a_k−1). No characteristic installation is needed for the standalone Q, but applying it to a component of a larger coupled timer still requires a factor-separation proof.

This is an exact limit on the tetrahedral mixed term: it exists for opposing affine shears, but disappears from the central correction law because the distinct Ferrers gaps cannot simultaneously pay the precision budget.
