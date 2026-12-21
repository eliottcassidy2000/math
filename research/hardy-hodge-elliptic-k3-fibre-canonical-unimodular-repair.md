# The primitive fiber gives a canonical unimodular repair of the rank-twelve lattice

[Heraclitus's determinant comparison](https://github.com/eliottcassidy2000/math/blob/a96657a901d1ba82c54713708118d83c6b74478a/research/heraclitus-hodge-dwork-sextic-elliptic-k3-determinant-transfer-and-integral-bounds.md) gives an index h if the rational elliptic–K3 isometry is integral from the elliptic–elliptic surface to the K3. There is also a **canonical marked Betti lattice** of that index on the elliptic side, without assuming integrality of the specific Chow correspondence. Its quotient is cyclic and all exterior Smith factors follow.

Let S have Picard rank two in the setting of the [elliptic–elliptic/K3 manuscript](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM/blob/af3c45b412d8794ee056e1d7e44840b984cf6308/papers/elliptic-elliptic-surfaces-k3.tex). Let Λ=H²(S,Z)/torsion and write its primitive Néron–Severi lattice in a basis (f,g), with f the primitive fiber direction, f²=0 and h=|f·g|>0. Define
```
T = NS(S)^perp ∩ Λ,       U_f = (f^perp ∩ Λ)/Z f .
```
Then T embeds isometrically into U_f, identifies with it over Q as a Hodge structure, and has an exact quotient
```
0 → T → U_f → Z/h → 0,      [x] ↦ (x·g) mod h .
```
The quotient coordinate uses g; replacing g by another completion of f only changes the sign. The lattice U_f itself uses just the marked fiber direction.

## Proof and marks

The map on U_f is well defined because f·g=±h. It is onto: every integer functional on the primitive sublattice NS extends to Λ as an integer functional, and unimodularity represents it by an element of Λ. Apply this to f↦0, g↦1. A representative x with x·g divisible by h can be corrected by an integral multiple of f until x·g=0. Thus the kernel is T. The Hodge statement follows since f and g are of type (1,1) and the map is induced by the inclusion and quotient of the corresponding rational Hodge spaces.

Choose y∈Λ with f·y=1, using primitiveness and unimodularity. The span of f,y has determinant −1 and splits off integrally. Its complement identifies isometrically with U_f, proving unimodularity and the expected signature (2,10). For the elliptic fibration the canonical class is numerically proportional to the fiber, by the canonical bundle formula. Wu's congruence gives x²≡x·K_S mod 2, so the pairing on U_f is even. Hence U_f has the same abstract lattice type U²⊕E₈(−1) as the marked rank-twelve K3 partner. This does not choose a Hodge isometry between their integral periods.

The one nontrivial Smith factor for T→U_f is exactly h. Consequently the degree-k exterior quotient is (Z/h)^(binom(11,k−1)) for 1≤k≤12, with a trivial group when h=1. In particular the determinant index h is just the last entry of this larger exact family. Geometrically the rational correspondence on H² could carry U_f to a different commensurable lattice rather than to the K3 integral lattice; the named fiber sets a target for an integral test, not the answer. This is the same distinction as the archive's [marked Prym gluing](https://github.com/eliottcassidy2000/math/blob/21830ebbcf50fa26360e96c8af4384d818cadcc9/research/hardy-riesel-ordered-root-jacobian-four-elliptic-factors.md): the gluing direction is named, and index alone does not identify the realization. No algebraic representative of the missing determinant, nor the eight-plane residue, is implied.
