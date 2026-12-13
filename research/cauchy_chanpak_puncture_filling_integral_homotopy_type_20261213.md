# Homotopy type of the fixed-edge puncture filling at 7·9,960,169

Take the filled quotient Q of the sixteen-vertex upper flag, and let R⊂Q be its all-moving subcomplex quotient. By the [puncture certificate](https://github.com/eliottcassidy2000/math/commit/7b8742aa3dd2574f0a6f9facbb2dff396370aa91), R is a deformation-retract model for the punctured quotient, Q is simply connected, and C=Q/R has reduced integral groups H₂=Z/7, H₃=Z, H₄=Z² and no others. We determine the **homotopy type**:
```
Q/R ≃ M(Z/7,2) ∨ S³ ∨ S⁴ ∨ S⁴.
```
Here M(Z/7,2)=S²∪_7 e³, not the degree-four Moore space that arose as [the different cofiber of X→Q](https://github.com/eliottcassidy2000/math/commit/4183e71827a696cefb3404f332756afc0899f5d9).

**Why the possible Hopf attachment is absent.** The generator u of H²(C;F₇)=H²(Q,R;F₇) comes from the connecting homomorphism on H¹(R;F₇), because Q has H¹=H²=0 over F₇. Thus its image in absolute H²(Q;F₇) is zero. A relative cup product can be computed as the cup product of a relative class with the absolute image of the other; hence u²=0. This uses the actual inclusion, not just the homology table.

**Why this suffices.** Van Kampen gives π₁(C)=0, and π₂(C)=H₂(C;Z)=Z/7 by Hurewicz. Classify u by a map f:C→K(Z/7,2), inducing an isomorphism on π₂ after choosing generators. Use the [Whitehead exact sequence and its quadratic functor](https://pi.math.cornell.edu/~hatcher/AT/ATch5.pdf):
```
π₄(C) → H₄(C) → Γ(π₂(C)) → π₃(C) → H₃(C) → 0.
```
For K=K(Z/7,2), its H₄ is Γ(Z/7)=Z/7, and the square of its canonical mod-seven degree-two class detects all of H₄. Indeed the map CP²→K classifying reduction modulo seven of the integral generator pulls back that square to a class pairing nontrivially with [CP²], and H₄(K) is cyclic of order seven. Naturality and u²=0 therefore give f_*H₄(C)=0. Since f induces an isomorphism on Γ(π₂), the map H₄(C)→Γ(π₂(C)) is zero. The Hurewicz maps in dimensions 3 and 4 are now surjective.

Take an S² map representing the π₂ generator. Its sevenfold multiple is null, so it extends over M(Z/7,2). Choose a sphere representative for the H₃ generator and for both H₄ generators. The wedge map to C is an integral homology equivalence between simply connected CW spaces and hence a homotopy equivalence. This also makes the two puncture fillings transparent: the 9,777,541 relative cofiber is S²∨S², whereas the 9,960,169 cofiber has the degree-two Moore summand and two independent top spheres. Neither identification classifies the unpunctured flag by its mod-two Euler characteristic alone.
