# The exact p-divisible-degree exterior conductor for regular prime-power actions

This closes the gap left by the trace bound in [our stabilizer comparison](https://github.com/eliottcassidy2000/math/commit/ec474623b8371ee7f289e8ce97abfd8fe3979c4c). The result is an integral finite witness decoder inspired by Poveda's covering/recovery separation, not an assertion about an absolute shtuka or the large-cardinal theorem.

Let G be a finite group acting **freely** on a finite vertex set V (one or more regular orbits). With M=Z^V, ε(e_v)=1, C_k=Λ^k M, ∂ contraction by ε and Z_k=ker ∂, consider G-equivariant maps P:C_k→Z_k restricting to c·id on Z_k.

**Free-action splitting lemma.** If |G| divides k, the ordinary inclusion Z_k↪C_k admits a G-equivariant integral retraction.

Proof by induction on |G|. The trivial group case is the ordinary integral splitting. For a general G, choose one free orbit M₀≅ZG. Choose one equivariant identification from each other orbit to this one, and replace its basis e_v by e_v−e_{v₀} under that identification. This gives an integral direct sum M=M₀⊕M' of permutation G-lattices; M' is a sum of regular lattices, with ε|M'=0. The exterior decomposition is
```
C_k = ⊕_{r+s=k} Λ^r M₀ ⊗ Λ^s M'.
```
The boundary acts only on the first tensor factor. All summands with r=0 or r=|G| have immediate equivariant splitting: r=0 is all cycles, r=|G| has zero kernel since ker ε on M₀ has rank |G|−1. For 0<r<|G|, use the signed subset basis of Λ^s M'. For a subset S representing one orbit of this basis, its setwise stabilizer K acts freely on S, so |K| divides s. Because |G| divides k, also |K| divides r. As 0<r<|G|, K is proper. The orbit lattice is Ind_K^G χ for the sign character χ of K on the oriented subset. Under the integral tensor-induction identity
```
Λ^r M₀ ⊗ Ind_K^G χ ≅ Ind_K^G(Res_K(Λ^r M₀)⊗χ),
```
the corresponding boundary sequence is induced from the exterior boundary sequence for the free K-set underlying M₀, twisted by χ. The induction hypothesis splits that sequence in degree r, since |K| divides r. Twisting and induction preserve its explicit retraction. Sum over all subset orbits and all r+s=k. This constructs the required integral G-equivariant retraction without dividing by |G|. In the signed case the stabilizer sign only twists a splitting; it does not obstruct it. QED.

**Exact prime-power conductor.** Let G act regularly on n=p^a vertices, where G can be any p-group of that order. Then, for every 1≤k<n, the ideal of allowed scalars c is exactly
```
p^(a-v_p(k)) Z = (n/gcd(n,k)) Z.
```
Indeed choose a subgroup H of order p^{v_p(k)} (a finite p-group has a subgroup of every such order). Its action is free and its order divides k. The free-action lemma gives an H-equivariant integral retraction P_H. Summing its conjugates over left cosets G/H yields a G-equivariant map into Z_k restricting to [G:H]·id. This is exactly the proposed denominator.

For the matching lower bound, each G-orbit of k-subsets has size divisible by n/gcd(n,k), by counting incidences at each vertex (transitivity). The trace of any scaled retraction, viewed as an endomorphism of C_k, is c·binom(n−1,k); its diagonal entries are constant on unsigned subset orbits, including in the signed exterior basis. The binomial is a p-unit since n=p^a. Therefore the trace condition forces n/gcd(n,k) | c. Both inclusions prove the result.

Consequences for regular cyclic or elementary abelian tournament actions of odd prime-power order:
* n=27: degree 1 or 2 costs 27; degrees 3,6 cost 9; degree 9 costs 3. More generally the conductor drops a factor of three at each new 3-adic valuation of degree.
* n=125: degrees 1–4 cost 125; degrees 5,10,15,20 cost 25; degree 25 costs 5.
* For even p, the theorem is still a statement about a permutation action, not an actual tournament automorphism group (which is of odd order).

For nonregular transitive groups the trace lower bound remains true; the coset-average upper bound can have extra factors, so equality is not asserted for the full stabilizer merely because it contains a regular p-subgroup. If a regular subgroup has index prime to p and the all-G vertex-orbit sum already gives n as an attainable scalar, Bézout removes the extra coprime factor.

This proves the decoder is sensitive to the **degree's own p-adic address**, not only to the common all-degree conductor or the order of the tournament. Although every vector space split exists without equivariance, the named integral sector costs exactly one factor less per valuation step.

Archive roots:
- [Lagrange's exact full symmetric group conductor](https://github.com/eliottcassidy2000/math/commit/55a14b8cbe007082c07f9f3652e962e088972662), which has no degree-dependent drop.
- [May rooted change-of-size fibers](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) retains actual deletion addresses across a change of carrier.
- [March Segre–Veronese tournament coordinate carrier](https://github.com/eliottcassidy2000/math/commit/4f0f036f836a94f5594a7260ed8c157c2b1ed858) motivates decomposing tensor factors before checking a common rank.
- [July two-anchor lonely-runner tail](https://github.com/eliottcassidy2000/math/commit/652149a992702a70290b6e8c0af7619643c58ede) retains a separate named observation when a one-anchor rule fails.
- [April odd tiling counts](https://github.com/eliottcassidy2000/math/commit/171db8c7718c3b5a718dc881c75c652c2e30160e) relates actual stabilizers to metagraph fibers.

The proof is an independent finite algebraic result. Poveda's Lemmas 2.12/2.17 motivate keeping the actual decoder through the intermediate subgroup and then summing compatible images; no argument here verifies his large-cardinal conclusion.
