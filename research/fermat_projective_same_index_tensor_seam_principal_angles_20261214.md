# Exact loss of the same-index seam under projective Frobenius transport

The [point–hyperplane Artin pair](https://github.com/eliottcassidy2000/math/blob/21462a9cecfecc51a1362d72518343dd40ee5e66/research/fermat_clipped_divisor_fano_frobenius_integral_seam_20261214.md) has identical characters and an exact integral determinant bill. Here we measure its **matrix gluing** obstruction even over the reals, where the two permutation representations are orthogonally isomorphic. The result isolates the marked same-index contraction in the [matrix-halves dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md).

For a finite marked set X with the standard orthonormal basis e_x, let Δ_k(X) be the span of the e_x^{⊗k} in (R^X)^{⊗k}, and P_X its orthogonal projector. With marked return operators ρ_X(g_i),
```
Tr(P_X (ρ_X(g_1)⊗...⊗ρ_X(g_k))) = |X^<g_1,...,g_k>|.
```
This holds term by term in the named basis. Omitting P_X gives the product of individual traces; putting all operators on one tensor factor reads the fixed points of the product. Neither operation gives the shared-frame count. For k=3, Δ is the copying tensor of the commutative algebra R^X with coordinatewise multiplication (the finite pair-of-pants algebra). These are concrete marked operations, not an absolute trace formula.

## A basis-free intertwiner need not transport the diagonal

Let X,Y be projective points and hyperplanes of F_q^d, with d≥3. Write N=(q^d−1)/(q−1), r=q^(d−1), s=q^((d−2)/2), and B for the 0–1 nonincidence matrix with rows Y and columns X. The previous calculation gives B Bᵗ=s²I+(q−1)s²J, and its row and column sums are r. The two pair orbits imply that every real equivariant map is in span(B,J). Splitting constant and augmentation spaces, an equivariant orthogonal map, up to an overall sign, must be
```
T_ε=J/N+ε(B−(r/N)J)/s,  ε∈{+1,−1}.
```
It has entry a_ε=(1+ε(N−r)/s)/N at nonincident pairs and b_ε=(1−ε r/s)/N at incident pairs.

Allow even independent orthogonal intertwiners on the k legs. Overall signs do not affect singular values. The cross-Gram matrix between Δ_k(Y) and (⊗T_{ε_i})Δ_k(X) is the entrywise product of the k intertwiners, since the inner product of pure tensors is the product of their inner products. Put A=∏a_{ε_i}, C=∏b_{ε_i}. The cross-Gram matrix has singular values
```
|rA+(N−r)C|               once (constants),
s|A−C|                   N−1 times (augmentation).
```
These are exactly the cosines of the principal angles and require no spectral approximation.

### Two shared legs

Equal signs have constant cosine 1 and augmentation cosine |2ε+(N−2r)/s|/N. Opposite signs have constant cosine |2/N−1| and augmentation cosine |N−2r|/(Ns). Thus the optimal transport, for either maximizing the augmentation cosine or minimizing Hilbert–Schmidt projector error, uses equal signs with
```
c_*=(2+|N−2r|/s)/N.
```
The one common direction is Σ_y e_y⊗e_y; all N−1 other directions have strictly positive principal angle, since c_*≤2/N+1/s<1 for d≥3,q≥2. The minimum squared Hilbert–Schmidt projector error is 2(N−1)(1−c_*²). For the Fano seam the best nonconstant cosine is (2+1/√2)/7≈0.38673, so none of the six nonconstant directions survives exactly. At growing d for fixed q, c_*→0. This gives a family with coincident cyclic traces but asymptotically orthogonal nonconstant diagonal seams.

### Three legs and higher

Define τ=max{|a_±|,|b_±|}<1 (in the Fano case τ=(1+2√2)/7≈0.54692). Absolute row and column sums of the cross-Gram matrix are at most τ^(k−2): bound k−2 factors entrywise and use Cauchy–Schwarz on the remaining two rows or columns of orthogonal matrices. Thus the largest principal cosine is at most τ^(k−2); even the constant common direction disappears at k=3. The exact Fano cosines for three legs are supplied by the displayed formula with independent signs, so the bound does not assume a single shared transport on all legs.

## No degeneracy loophole: the obstruction survives nonorthogonal transports

Over any field, with k≥2, a nonzero decomposable tensor in the diagonal span must be proportional to a single pure diagonal tensor: the Cartesian product of the supports of its factors must lie in the diagonal. Hence if a product of invertible linear maps transported one full diagonal span to the other, each factor would be monomial with the **same** underlying bijection. Equivariance forces that bijection to be an isomorphism of marked G-sets. Points and hyperplanes are not isomorphic: the commuting two-return subgroup from the previous note has different common fixed counts. Thus choosing a rational intertwiner with favorable denominators cannot repair the diagonal, even if the integral bill is ignored.

**Transfer rule:** a matrix dictionary using a shared named index must carry the copying tensor (or an equivalent marked contraction) separately from the semisimple matrix representation. Cyclic traces certify the latter, not the former. This argument provides an exact finite challenge for marked tournament or shtuka chart comparisons, not an asserted realization of these tensors by all tournament charts or a claim about Scholze's absolute object.
