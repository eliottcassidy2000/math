# The Fermat dessin as a three-sort metagraph: triangle moves, integral defects, and Frobenius

2026-12-09. This extends the [four-point and Fermat-cover checkpoint](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md). The dessin and Jacobi-sum background are classical. The integral three-marginal and move calculations below are exact; neither the graph nor its spectrum proves an arithmetic height bound.

## 1. Which pieces of the archive actually meet

- [THM-796, the three-sort tournament metagraph](../../01-canon/theorems/THM-796-three-sorted-recursive-tiling-line-node-incidence.md) keeps tilings, complement lines and merged nodes with actual incidence maps. The corresponding design here is three different quotients of the same marked sheet, not an identification of the two graphs. The old [metagraph explainer](../../03-artifacts/explainers/09-metagraph.md) distinguishes the connected single-arc flip quotient from the complement-line multigraph; the distinction between arbitrary moves and moves in an invariant fibre matters here as well.
- [The all-apex blind spot](pointed_fate_tables_and_directional_tournament_probes_20261209.md) leaves skew, zero-divergence currents. Here a signed tournament 3-cycle on two independently placed coordinate frames generates the *entire* integral kernel of three simultaneous views. This goes beyond vanishing of one example.
- The [cubic filter](rh_cubic_tournament_and_signed_square_hinge_20261209.md) and its signed Vandermonde have a literal finite-difference projection of that 3-cycle. The old [mod-7/mod-49 packet drift](moore_mod49_square_block_trefoil_pell_20261209.md) has a precise analogue: one extra null direction modulo 7 does not lift integrally, and its first defect appears modulo 49.
- [THM-4489's 223 sextic](../../01-canon/theorems/THM-4489-fermat-sextic-223-collatz-return-budget.md) and the [233 octic](triplet_crt_223_233_20261004.md) were computed with a minus right-hand side, unlike the plus right-hand side of the abc cover. Their different finite-field behaviour is exactly a Frobenius twist of the same geometric metagraph (§5), not a contradictory count or a local obstruction to the untwisted cover.
- The [trefoil and Pell lane](moore_mod49_square_block_trefoil_pell_20261209.md) gives a useful comparison, not the same link: the Milnor page of u^r+v^r is the affine Fermat curve up to the usual truncation of its ends, and its boundary is T(r,r), with r components, not the (2,3) trefoil. The affine cycle rank is (r−1)^2; filling the r ends removes r−1 independent boundary classes.

## 2. The three marked partitions, and how the curve is encoded

For r≥2 let C_r be U^r+V^r=W^r and π=U^r/W^r. Over C choose a sheet of π and an rth root of unity. The deck translations form (Z/r)^2. Write sheet labels as (i,j) with the second label negated relative to the physical phase of V. The rotations at 0 and 1 are then (i,j)↦(i+1,j) and (i,j)↦(i,j−1); the third is their inverse product. The three partitions of the r² sheets are j, i, and i+j respectively. A mark and any two of these coordinates determine a sheet; keeping their agreement is the Latin-square relation, not just three equally sized sets.

The preimage of [0,1] is K_{r,r} with r² distinguished edges. With all edges oriented black to white, a face at label k alternates a forward edge on i+j=k with a backward edge on i+j=k−1. Thus the surface has r faces of length 2r and Euler characteristic 3r−r². This is the classical Fermat embedding; [Jones, Streit and Wolfart](https://arxiv.org/abs/math/0606712) explain why an unmarked K_{r,r} alone allows other embeddings. In particular r=3 gives the toroidal {6,3} embedding of K_{3,3} (the universal cover is the hexagonal tiling), r=2 is spherical, and r≥4 has negative Euler characteristic. This is the precise spherical/Euclidean/hyperbolic crossing for (r,r,r); it is neither the {5,6,7} vertex-valence crossing for triangular tilings nor a K_5 or Petersen identification.

## 3. All integral invisible moves and the exact carry

Let R=Z[X,Y]/(X^r−1,Y^r−1), with an edge weighting represented by its polynomial A. Its marginals M(A) are the specializations at (z,1),(1,z),(z,z) into S=Z[z]/(z^r−1). Their integer coefficients record the sums on the three partitions. Write I=(z−1)S and N=1+z+⋯+z^(r−1).

**Theorem.** The simultaneous zero-marginal lattice is
\[
 \ker M = (X-1)(Y-1)(X-Y)R.
\]
The image consists exactly of triples (B,C,D) of equal total with
\[
 D'(1)-B'(1)-C'(1)\equiv0\pmod r.
\]
Derivatives are independent of polynomial representatives modulo r. Thus the cokernel is Z²⊕Z/r and rank over Q is 3r−2.

**Proof.** Zero row and column sums give A=(X−1)(Y−1)E; this is the tensor product of the two augmentation ideals, as seen by splitting off the constant basis element in each factor. Its diagonal is (z−1)²E(z,z). Over integers the annihilator of (z−1)² is ZN: after tensoring with Q only the trivial Fourier mode survives, and an integral constant array has an integral coefficient. Subtracting the corresponding multiple of N(X) from E leaves A unchanged and makes E(z,z)=0. The kernel of that diagonal substitution is (X−Y)R. This proves the kernel statement.

Equal totals of B and C suffice to realize them using row and column 0 as a hub. Adjusting A while retaining those two marginals changes D by exactly I², since the diagonal evaluation of E is onto. The augmentation-zero quotient I/I² is cyclic of exact order r, detected by the derivative at 1: z^r−1 supplies the relation r(z−1)=0 modulo squares and no other linear relations. This proves the image statement and the cokernel; the two free obstructions are the differences of totals.

The basic generator is
\[
 L=X^2Y-XY^2-X^2+Y^2+X-Y.
\]
For r≥3 it is a six-cell trade: in the (0,1,2) frame it is the signed adjacency of the directed 3-cycle 0→2→1→0. The integral theorem says independent translations of its two frames generate everything the three views miss. Before taking any cyclic quotient the substitution (X,Y)=(Z,Z^(−1)) sends L to −Z^(−2)(Z−1)^3(Z+1). The earlier four-tap (1,−3,3,−1) is exactly the cubic factor up to overall sign and a two-tap symmetric multiplier, not identical to the full six-cell move.

**Hidden carry.** Let G=(N(X)−r)(Y−1), with N(X)=1+X+⋯+X^(r−1). Its first two marginals vanish and its diagonal is −r(z−1). Modulo r all three views vanish. It has no zero-marginal integral lift of that same mod-r array: such a lift would be G+rE, with zero first two marginals forcing the diagonal of E to lie in I², whereas the required diagonal z−1 does not. For prime r, the rank drops by exactly one over F_r from the cokernel calculation. For r=7 this is an explicit zero mod 7 with a first visible defect −7(z−1) mod 49, of order seven, in a different object from the earlier packet.

**Gram check.** Over the real numbers, the Gram matrix MMᵗ has diagonal blocks rI_r and off-diagonal blocks the all-ones matrix. Its spectrum is r (multiplicity 3r−3), 3r (one), 0 (two). It sees the two missing total constraints but cannot detect the integral Z/r carry.

## 4. Actual compact homology, and a metagraph connectivity warning

Let D_k denote the full diagonal at i+j=k regarded as an edge chain. The cellular face boundaries are D_k−D_(k−1) by the face traversal above. Row and column balance are exactly the condition to be a cellular 1-cycle. Orthogonality to all face boundaries forces the diagonal sums equal; since the total is zero, all are zero over Q, R, or Z. Thus the three-view null lattice is precisely the integral harmonic edge lattice with the unit-edge inner product, and over Q it represents H_1(C_r).

It need not represent every **integral** class. The diagonal marginal of the lattice of graph cycles has image I²; the face boundaries have image rI, since the diagonal marginal of D_k is r z^k. Consequently
\[
 H_1(C_r,\mathbb Z)\big/\ker M \simeq I^2/rI
 \simeq (\mathbb Z/r)^{r-2}.
\]
Here ker M is embedded via its cycle classes: zero diagonal on a face combination implies it is zero. The last isomorphism follows because I/rI is free of rank r−1 over Z/r and the derivative sends z−1 to 1. Thus the index is r^(r−2), e.g. 16,807 when r=7. This torsion is in the *quotient by the harmonic lattice*, not torsion in the homology of a surface. Away from r one can use the harmonic model for homology without losing integral information.

The integral generators give a connected move graph on *signed* arrays in each marginal fibre. A graph on nonnegative tables can be different. For prime r≥5, the r permutation tables j=i+b have row, column and diagonal margins all ones. Each is isolated under every margin-preserving move on at most six cells. Indeed a nontrivial permutation change on at most six cells changes exactly two or three assigned columns. A two-swap replaces the two diagonal labels 2a+b,2c+b by two equal labels a+c+b; impossible. For a three-cycle on distinct a,c,d, let s=a+c+d. The new diagonal multiset after suppressing b is {s−a,s−c,s−d} and the old is {2a,2c,2d}. Equality makes {a,c,d} invariant under t↦(s−t)/2. This affine map has a unique fixed point, and a nonfixed orbit cannot have size 2 or 3: the multiplier −1/2 has neither square nor cube 1 for primes r≥5. Hence the equality is impossible. This explicitly shows why a spanning signed relation system is not necessarily a positive recursive move system.


### The exact exponent tower

For R=mr there is a morphism \(C_R\to C_r\) given by raising all three coordinates to the mth power, commuting with the two Belyi maps. It takes sheet labels and all three partition labels modulo r. On edge arrays, pushforward sums over the m² lifts of each edge, and pullback copies its value to each lift. Both maps preserve three-way balance: in each of the three partitions, pushforward adds the marginals of the lifted classes, and a pullback marginal is m times the old marginal. They are adjoints for the unit-edge inner product and their composite downstairs is m² times the identity. In fact pushforward on integral harmonic lattices is already onto: a translated six-cell generator at level R projects to precisely that generator translated at level r, and those generate. Hence there is an orthogonal splitting over \(\mathbb Q\) into old directions and zero-pushforward directions, and an integral splitting after inverting m. This is a genuine recursive metagraph across Fermat exponents, distinct from endpoint deletion in the tournament tower. It is also an explicit test of what prime-power refinement adds without treating residues as field elements.

## 5. The same character windows as arithmetic Frobenius

A deck Fourier character survives in harmonic homology iff it is nontrivial on all three inertia subgroups: in grid coordinates its label (a,b) has a,b≠0 and a≠b. In physical phases, where the V coordinate was negated, the condition becomes a,b,a+b≠0. There are (r−1)(r−2) surviving one-dimensional characters. In good characteristic p≠r, comparison and smooth proper base change give the same character multiplicities in ℓ-adic H^1 (ℓ≠p and coefficients containing the rth roots).

For q≡1 mod r, let χ(x)=x^((q−1)/r) using compatible identifications of roots of unity. To read the action of F_q on (a,b), count fixed points of the composite of F_q with each physical deck element (ζ^i,ζ^j). Over a base value x≠0,1,∞ this count is r² exactly when χ(x)=ζ^(−i) and χ(1−x)=ζ^(−j), and zero otherwise. Fourier weighting by ζ^(−ai−bj) and averaging over the deck elements therefore gives the Jacobi sum J(χ^a,χ^b). Contributions over the three branch values have Fourier modes on their corresponding exceptional lines and vanish on this character. The trace formula contributes a minus sign from H^1. So in this deck-pullback convention the return eigenvalue is −J(χ^a,χ^b). The known Gauss-sum identity gives its absolute value √q. This is the finite-field calculation, as in [Weil's original diagonal-equation paper](https://www.ams.org/journals/bull/1949-55-05/S0002-9904-1949-09219-4/S0002-9904-1949-09219-4.pdf); the metagraph identifies which characters survive, not the Jacobi values.

For twists U^r+V^r=λW^r the complex sheet data are unchanged. Scaling both affine coordinates by α with α^r=λ transports the Frobenius return of the twist to F_q followed by the deck phase α^(q−1) on both coordinates. For λ=−1 at (r,p)=(6,223),(8,233), (p−1)/r is odd and the extra phase is −1 on both. The previously studied empty curves therefore have the same geometric metagraph and different arithmetic return from the untwisted curves.

| r | p | projective count λ=1 | projective count λ=−1 when tested |
|---:|---:|---:|---:|
| 6 | 223 | 336 | 0 |
| 8 | 233 | 208 | 0 |
| 7 | 29 | 21 | |
| 7 | 43 | 119 | |
| 7 | 71 | 21 | |

These counts were computed by the exact finite formula: set n(t)=#{y mod p:y^r=t}, then N(λ)=∑_t n(t)n(λ−t)+n(−1). For r=7 the three primes fix all deck labels; traces 9, −75, 51 are nevertheless different. Permuting the labels is not an arithmetic Frobenius operator on the harmonic modes.

Nor does the enriched tame deck action recover the full boundary height. In Q_p for p≠r take x=p^(m+kr), m≥1. The Kummer class of x is unchanged with k≥0, and 1−x is always an rth power by Hensel. Thus the local Kummer extension, its marking and tame inertia data are unchanged, but the contact depth increases by r every time.

**Design implication for the main project:** keep three layers separate, with comparison maps: (1) the sheets and three incidence maps, (2) arithmetic Frobenius returns on the surviving modes, (3) the full valuation/Laurent filtration with a metric at infinity. The finite metagraph now gives exact positive and negative tests for the first two layers. The missing global small-section theorem must actually use the third; it cannot be recovered by relabelling the first two.
