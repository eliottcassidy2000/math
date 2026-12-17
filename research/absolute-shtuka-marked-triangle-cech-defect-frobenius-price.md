# Marked triangle gluing: bounded-height torsion, and its Frobenius price

This pass treats the [linked elliptic preprint](https://github.com/kzoacn/math/tree/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026) as a prompt to work with one elliptic local frame, not as a premise about its algorithm or an independent audit. The results below concern integral comparison lattices and their decorated overlap complex. They are not a construction of an absolute shtuka.

## An integral hyperedge, not just three local passes

Let A,B,C be lattices in the same rational vector space, and put their actual intersections on the edges and face of a named triangle. Form the augmented chain complex
```
A∩B∩C → (A∩B)⊕(A∩C)⊕(B∩C) → A⊕B⊕C → A+B+C ,
```
with alternating inclusions and summation on the right. Pairwise orientation is sign convention (one can use a transitive three-vertex subtournament); the result is independent of flipping edge orientation and simultaneously correcting the matrix column sign. The underlying triangle is contractible, but the integral coefficient complex need not be exact.

The homology at A⊕B⊕C is naturally
```
D(A;B,C) = (A∩(B+C)) / ((A∩B)+(A∩C)).
```
Indeed project (a,b,c) with a+b+c=0 onto a. Every a in the numerator lifts; two lifts with the same a differ by a B∩C boundary. The other two edge boundaries give exactly the denominator. The preceding homology is zero: an edge cycle has the same signed lattice value on all three edges and therefore comes from the triple intersection. This is a derived obstruction, not an extra graph edge counted without its coefficients.

## Exact rank-two local formula

Over a DVR R with uniformizer π, normalize S=B+C. If B,C are nested then D=0. Otherwise use simultaneous elementary divisors to write B=R e₁+π^b R e₂ and C=π^c R e₁+R e₂ in S, with b,c>0. Let A'=A∩S. Suppose its coordinate-image ideals are π^u R and π^v R. After removing these two factors, its normalized lattice projects onto both coordinates. It has the form
```
y ≡ λ x (mod π^d),   d = v_π(det_S A')−u−v ,
```
with λ a unit if d>0. To see this, write the normalized lattice as the span of (1,λ) and (0,π^d), and use surjectivity to the second coordinate. Membership in A'∩B and A'∩C is respectively y≡0 mod π^max(b−v,0) and x≡0 mod π^max(c−u,0). Projecting the joint condition to x shows that the sum of these sublattices cuts it at exactly
```
D(A;B,C) ≅ R/π^min(d,(b−v)_+,(c−u)_+) R.
```
In that calculation the full kernel of the relevant x projection lies in A'∩C; the x-image of A'∩B has exponent min(d,(b−v)_+) when d>0, and no constraint when d=0. This explains why taking only support at a prime misses the actual overlap.

Example over Z, for any N≥2:
```
A = Z(e₁+e₂)+N Z²,   B = Z e₁+N Z²,   C = Z e₂+N Z².
```
All pair sums are Z², all pair and triple intersections are N Z². The marked relation (e₁+e₂,−e₁,−e₂) has order exactly N in the homology. The vector and its Euclidean norm 2 in the product frame are independent of N. This realizes arbitrary integral overlap multiplicity **at fixed marked-vector height**. It does not bound the size/covolume of the coefficient lattices, which are changing; it is not an inequality for elliptic discriminants.

## A strong obstruction: one unchanged elliptic Frobenius kills this mechanism

Let T be a linear operator on Q_p², preserving at least one Z_p lattice, with valuation of det(T) equal to one. This is the determinant scale of a rank-two elliptic Frobenius over the prime field. The entire collection of T-stable lattices is distributive under intersection and sum:

* If tr(T) is a unit, the characteristic polynomial has two distinct roots modulo p, namely 0 and tr(T). Hensel lifts them to the base. Each eigenprojection is an integral linear polynomial in T (the eigenvalue difference is a unit). Every stable lattice splits into its two projected rank-one lattices. In each coordinate those lattices are a chain.
* If tr(T) is not a unit, the characteristic polynomial is Eisenstein of degree two. Then Z_p[T] is the DVR of the ramified quadratic extension, with T a uniformizer. For completeness the two coefficients in a+bT have valuations in different residue classes modulo two in the extension, so an integral element has a,b integral. Every T-stable lattice is a fractional ideal in this DVR; they form a single chain.

Thus D(A;B,C)=0 whenever all three comparands are stable under that same T. More generally the augmented complex of any finite family of such lattices is exact: for a chain contract onto its largest member using the cone homotopy, and for the ordinary case do that separately in the two invariant coordinates. A decorated nerve made from invariant lattices alone therefore cannot retain the desired torsion, regardless of how much hypergraph incidence it remembers.

## Allow a leg, keeping one mark in the frame

Keep B,C stable but let A move. In the ordinary case the exact invariant above is a **subquotient** of (A+TA)/A. To prove it, set A₀={a∈A: Ta∈A}. If a∈A₀∩(B+C), the integral eigenprojections of a are in A. The two coordinates of B+C are each supplied by B or by C, whichever is larger in that coordinate. Assign the coordinate pieces to those two lattices; then a is in (A∩B)+(A∩C). Thus the map from A∩(B+C) to A/A₀ kills only already trivial representatives, giving a surjection from its image onto D. Finally T induces A/A₀≅(A+TA)/A. In the Eisenstein case B,C are nested and D is zero even if A moves.

The estimate is sharp. In the diagonal example with N=p^h and T=diag(1,p), both axis lattices are T-stable. On A, the map to the ambient quotient is y−x mod p^h, and its value on T(e₁+e₂) is p−1, a unit. So the mark still has bounded Euclidean height, while the moving leg pays exactly h powers of p. In a diagonal chart T=diag(α,β) with α,β integral, defect of that moving lattice is max(h−v_p(α−β),0). The unit gap shows why “stationary Frobenius with free integral thickness” fails at this scale. A viable model has to remember a modification/leg or a richer realization (e.g. marked monodromy or a derived comparison), not just preserve the same three lattices. It must account separately for this local cost and an archimedean height bound.

## Archive lineage and scope

- [April tournament simplicial proof attempt](https://github.com/eliottcassidy2000/math/blob/9a5848fba28263fd902363ab51d3f37856d4488d/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md): use the explicit transitive-face selection as a geometry prompt, not the claimed identification with the entire path-chain space. Linear combinations of directed paths can cancel a missing face. Here the alternating inclusion complex is defined directly and its relation is visible as a marked cancellation.
- [Nim's tournament endpoint topologies](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/nim39_fraction_dynamics_20261210/TOURNAMENT-TOPOLOGY.md): reversing arrows changes an endpoint convention but summation relations can survive. The triangle orientation here is likewise not the carrier of torsion; its lattice coefficients are.
- [Artin–Hasse mixed grades](https://github.com/eliottcassidy2000/math/blob/aa9a1284b2d25cf8019d0dc133cce0e9bf92e691/research/project03-artin-hasse-generic-smith-and-grade-clearing-defect.md): a quotient lost under coordinatewise clearing is already part of Project 03. The new transfer is to retain that quotient as a triangle relation **and** compare its length with the Frobenius modification. This proof concerns linear T over Q_p, not a general semilinear isocrystal over arbitrary residue field.
- [Exact cubic replay frame](https://github.com/eliottcassidy2000/math/blob/e65c138ecabad9e009441a7bfcf1dff8b74fcb3d/research/lonely-runner-integral-cubic-frame-kleene-replay.md): the common certificate needed both named lattice coefficients and a test after localization. Here a single integral relation gives all local lengths by base change, while the unmarked combinatorial triangle gives none.

## One elliptic curve and a companion triangle test

Take E:y²=x³−x (good at 3 and 5). Point counts are 4 and 8 respectively, so the Frobenius polynomials are T²+3 and T²+2T+5, using the [usual elliptic Frobenius polynomial](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=159). These exercise the two distinct cases on the same fixed elliptic curve. At 3 the linear rank-two stable charts form a chain. At 5 the eigenvalues λ,μ lie in Q₅ with unit difference. In that local eigenframe the marked diagonal comparison x≡y mod 5^h has defect R/5^h, and its actual Frobenius leg has the same length h by the unit value μ−λ. This does not identify the local eigenframe with a common rational or Betti frame for E. The fixed Euclidean lift example above is a separate global integral toy chart.

[Euler's concurrent six-chart obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/0680fa87aabfbfa2a24926eb326507535a51b40f/research/arithmetic-overlap-complex-tournament-bockstein-test.md) uses an additive mod-4 lifting class over a specified nerve; our class lives in integral coefficient-module homology on a contractible triangle. The two obstructions should not be identified. Together they suggest checking *both* the compatible-map lift and the module saturation after an independent third arithmetic comparison has been fixed.
