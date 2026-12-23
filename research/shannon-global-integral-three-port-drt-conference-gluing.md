# A single global integral three-port split for arbitrary heterogeneous DRT/conference inflation

The [primewise three-port decomposition](https://github.com/eliottcassidy2000/math/commit/5318300015f7b59c140cb76edf44634915fb8296) and [m-port local elimination](https://github.com/eliottcassidy2000/math/commit/6e2e724f35ee924fa464a0af6f1068380482d1d1) can be strengthened: **one common integral direct-sum comparison exists over Z, before any prime is selected.** There is no volume-divisibility restriction, and the same proof serves composite DRTs and conference graphs.

Let q odd, d=(q−1)/2 and c=(q±1)/4 with plus for DRT, minus for conference graph, L the corresponding row Laplacian. Let e be a coordinate vector, h=1−qe, b=Le. The rank-three lattice E=span_Z(e,h,b) is stable under L,J, and under L^T (for graph via symmetry; for DRT via L^T=qI−J−L). Choose x,y distinct off the selected coordinate with b_x=−1,b_y=0; such sites exist for both structures. Hence E is primitive: its rows on e's site,x,y have a determinant ±1.

## Two charts with coprime denominators

**Chart 1, orthogonal.** In basis (e,1,b), the Gram is
```
[1,1,d; 1,q,0; d,0,c(q∓1)]
```
with c(q−1) in the tournament case and c(q+1) in the graph case. In either case its determinant is d²:
(q−1)c(q∓1)−q d² = d².
Thus orthogonal projection P₁ onto E has denominator dividing d², commutes with both L and J, and restricts to identity on E.

**Chart 2, augmentation and cyclic supply.** Over Z[1/q] the average projector separates 1 and K=ker(sum). There E∩K is spanned by u=h and v=Lh=−qb (a basis over this chart), and L²−qL+qc=0 on K. Define ψ(w)=(w_x−w_y)/q; ψ(u)=0, ψ(v)=1, ψ(1)=0. Then 
```
P_K(w)=(ψ(Lw)−q ψ(w))u+ψ(w)v
```
is a projection onto the named pair and commutes with L. Indeed it fixes u,v, and P_K L = L P_K follows by L²=qL−qc. On arbitrary column w set
```
P₂(w)=(sum w/q)·1 + (ψ(Lw)−qψ(w))h + ψ(w)(−qb).
```
This is integral after multiplication by q, restricts to identity E, and commutes with both L,J. Crucially the cyclic basis starts at h, not b: q is the only denominator even when c is nonunit.

Since gcd(d²,q)=1, choose α,β∈Z with αd²+βq=1. Put
```
P = αd² P₁ + βq P₂.
```
This is an integer matrix, has image E and identity restriction E, hence P²=P. It commutes with L and J. Therefore M=Z^q=E⊕ker(P) integrally, and ker(P) is both L-stable and annihilated by J. No compatibility of orthogonal local projectors has been assumed: their common image and common identity restriction are enough to glue via Bezout. This is a concrete algebraic construction of one global integral projector from two named charts.

## Heterogeneous inflation theorem over Z

Choose such an E_i independently in every physical block. All cross-block all-ones maps factor through the named line 1_i and vanish on ker(P_j). Thus the entire physical integer Laplacian splits as a direct sum of an explicit 3m×3m integer matrix and the blockwise (L_i+δ_i I)|ker(P_i). There is **no index** between this direct sum and the full integer lattice. The named matrix rows for inputs e_i,h_i,b_i are at *all* blocks
```
δ_i e_i − q_i Σ_j A_ij e_j
δ_i h_i + c_i b_i − Σ_j A_ij e_j
e_i − q_i h_i + (q_i+δ_i)b_i
```
because Le=b,Lh=−qb,Lb=qb+ch. This matrix works at every prime simultaneously. Local elimination to m×m is precisely the earlier supply calculus; now its inputs have a single global integral origin.

The complementary lattices are genuine integral modules of the quadratic algebra, and the previously proved pair splittings compute every shifted Smith profile locally. At good primes their list has d−1 pairs, so the full local q−1 count includes the named augmentation pair. At bad primes remove the two named units from the unshifted list, as in the previous proof. The global direct sum is stronger than matching p-primary group isomorphism types separately.

## Structural consequence and links

This is a genuine finite instance of the old *ordered transport with determinant budget on every overlap*: the two comparison denominators d² and q are coprime, so their gluing costs exactly zero global index. Unlike the golden-quintic ramified scalar split, the retained common 3-site module includes the mixed supply direction. The finite common-image projector shows why two compatible charts can be combined without either losing the required information.

- [Two-lattice missing Smith register](https://github.com/eliottcassidy2000/abstract-structures/commit/d06f1b807dee7b1d3e081d47690a6888fd91d365): invariant complement, not just identical local output ranks.
- [Common-phase parking named capacity](https://github.com/eliottcassidy2000/abstract-structures/commit/2a2bb096de741a012efaaa25d3106eae7656eea1): both local transports agree on a single real marked image; Bezout now pays the exact determinant budget instead of merely estimating it.
- [Signed half-edge gluing](https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16) and [Gauss's heterogeneous cycle Gram](https://github.com/eliottcassidy2000/math/commit/bb626a69538548f0065f8ec0b60c82b98d92f942): retained intermediate register gives an exact universal seam prior to local eliminations.

This is not an absolute shtuka or global arithmetic cohomology. It does prove that the finite DRT comparison can be made integral simultaneously at all primes, using only a common-image marked projection and elementary coprimality. A next genuine target is analogous global descent for arbitrary overlapping Frobenius charts when their denominator ideals are not coprime.
