# Direct all-orders Gowers bound for tournament score-fiber waves

Circular pass 39/223. [Source 210](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse): read intro, entropy preliminaries, matrix variable exchange, cubic integration section. Rather than needing its inverse theorem, the triangle packing of pass207 gives an exact directional-to-global Gowers upper bound for a specific family.

Let X be uniform on any affine score parity fiber, viewed as a translate of cycle group Z. Let f_θ(x)=exp(2πiθ wt x), where wt counts deviations from a fixed arc reference. Pack M disjoint triangles with connected complement, as in pass207; let W be their toggle span. For every k≥1,
```
||f_θ||_(U^k(Z))^(2^k) ≤ [ 1−2^(−k)·(
 (3/4)(1−cos(2π·2^(k−1)θ)) +
 (1/4)(1−cos(2π·3·2^(k−1)θ))
 ) ]^M .
```
At θ=1/3 this simplifies to (1−9/2^(k+3))^M. In particular ||f||_U4≤(119/128)^(M/16), exponentially small in n² for fixed k. This is a direct bound against ALL nonclassical cubic phases by repeated Cauchy–Schwarz, with no invocation of quantitative inverse. The 119/128 factor is a numerical echo of the thick-octahedron protected-lamp proportion, not an equality of underlying theories.

Proof.
(1) For any splitting Z=W⊕V, and any bounded f, the global Gowers power is at most E_v ||f|_(v+W)||_U^k(W)^(2^k). Indeed decompose each cube direction into its W and V parts. For a fixed cube in V the W-average is a mixed Gowers cube of the 2^k slice functions. Repeated Cauchy–Schwarz (Gowers–CS) bounds its absolute value by the product of their U^k norms. Hölder on the V-cube average bounds that product by E_v ||f_v||_U^k(W)^(2^k), since every cube vertex has the uniform marginal v. This proves the restriction-to-global inequality in the stated direction; no artificial independence between V-cube vertices is required.

(2) In a fixed W-coset, each triangle toggle contributes a separate single-bit wave with frequency ±θ or ±3θ according as the original triangle weight is1/2 or0/3. For a single bit with wave a(x)=exp(2πiκx), the k-fold multiplicative derivative is 1 unless all k direction bits are1, which occurs with probability2^−k. In that case its two possible values are exp(±2πi 2^(k−1)κ). Hence ||a||_U^k^(2^k)=1−2^−k(1−cos(2π·2^(k−1)κ)). Product over independent triangle toggles multiplies the Gowers powers, since each cube coordinate separates.

(3) Across uniform W-cosets the two triangle types occur independently with probabilities 3/4,1/4, because connected complement makes projection onto packed edges surjective and uniform, as previously proved. Average the product, using this independent type count. This is exactly the bracket formula. For θ=1/3, the first cosine is −1/2 and the second is1 for every k≥1. On n=3^a, M=(n−1)(n−3)/6, so at 27 the U4 upper bound is (119/128)^(104/16). For any k, elementary monotonicity of Gowers norms and Parseval give ||f||_U^k≥2^(−dim Z/4) for k≥2 since |f|=1. Thus fixed-order mod3 Gowers norm is exp(−Θ(n²)).

Dyadic exceptional frequencies are structural: if 2^(k−1)θ integer, the bracket is 1 and indeed the wave is a phase of nonclassical degree≤k−1 (an affine bit lifted to integer has nonclassical degree at most its denominator depth; sums preserve that degree). More generally the bracket is strict exactly when that condition fails. This makes the odd-versus-dyadic distinction explicit on the entire score fiber.

Archive:
- [commutator-motif-decks-versus-named-collatz-descent.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/commutator-motif-decks-versus-named-collatz-descent.md)
- [chan-pak-mirror-cycle-orbit-signed-component-factorization.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chan-pak-mirror-cycle-orbit-signed-component-factorization.md)
- [center-in-the-residue-class-before-cut-charging.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/center-in-the-residue-class-before-cut-charging.md)
Commutator motif packets: local views can agree while a global signed difference persists; here the Gowers cube inequality explicitly transports the local slice bound without assuming global independent blocks. Mirror-cycle factorization: disjoint cycle supports multiply signed factors, which is exactly why the single-bit derivative power is multiplicative. Centered mod-four charge: the exact coset type must be recorded before summing the charge; this gives 3/4 and1/4 instead of worst-branch averaging. This extends pass207's [low-degree mod3 transfer](https://github.com/eliottcassidy2000/math/commit/d4d0ae5eafa7212c90f3e10a5953028ce3ba7941) to nonclassical phases and all Gowers orders. It does not establish any arithmetic prime-tuple cancellation.
