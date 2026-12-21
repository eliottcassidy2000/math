# The dyadic swap's exact integral lift criterion

The [characteristic-two invariant gluing](./shannon-characteristic-two-swap-gluings-even-odd-bernoulli-legs.md) records a symmetric bilinear form b on the isotropic image P of the swap difference. We now restrict to transverse gluings, i.e. graphs of symplectic isometries g of V, and ask precisely which order-two residue isometries lift to an integral involution. Take V symplectic over F_q, q=2^a, and the complete unramified DVR O over Z_2 with residue F_q; a symplectic lattice lifting V is fixed.

**Theorem.** A symplectic involution g in characteristic two lifts to a symplectic involution over O iff the associated nondegenerate symmetric form b on P=im(g−1) is alternating. In particular r=dim P must be even. For each even r the fraction of invariant graph gluings of that type admitting a lift is exactly q^{-r}; for odd r it is zero.

Proof. Let N=g−1. Then N²=0 and N is self-adjoint for the symplectic form, so P⊂P^⊥=ker N. For each p=Nx let b(p,p')=B(x,p'); this is well-defined, symmetric, and nondegenerate. Conversely any isotropic P with a nondegenerate symmetric form defines such N by the map V/P^⊥≅P* followed by b^{-1}:P*→P. Now an integral symplectic involution G satisfies B(v,Gv)=B(Gv,v)=−B(v,Gv), so B(v,Gv)=0 integrally, since the DVR is torsion-free. Reducing gives B(x,Nx)=0, exactly b(p,p)=0. Necessity is therefore the absence of the diagonal seam, not merely the even rank.

For sufficiency let r=2s. Choose two orthogonal free symplectic summands each of rank r inside the lifted lattice and swap them by an isometry G, fixing the complementary summand. This is possible since r≤m in a rank-2m space. Its reduction has P a diagonal r-space and b alternating nondegenerate. All such pairs (P,b) of fixed r are conjugate by a symplectic map: Sp acts transitively on isotropic r-spaces, and the pointwise choice of a basis of P extends to a symplectic basis, realizing any prescribed GL(P) basis change. A symplectic matrix over the residue field lifts to O by lifting a symplectic basis and correcting its pairings (successive unit pivots). Conjugating G by that lift realizes the given g.

## Count the liftable residues

Let S_r and A_r count nonsingular symmetric and alternating r×r matrices, respectively. The subspace Möbius inversion formula is
S_r=Σ_{d=0}^r [r choose d]_q (−1)^d q^{d(d−1)/2} q^{(r−d)(r−d+1)/2}.
For A_r change the final exponent to (r−d)(r−d−1)/2. This is because matrices with kernel containing a specified d-plane descend to the quotient.

Set u=q^{-1}, H_r(t)=Σ_d[r choose d]_u t^d. The two formulas normalize to
S_r/q^{r(r+1)/2}=H_r(−u),
A_r/q^{r(r−1)/2}=H_r(−1).
For odd r the latter is zero by symmetry of Gaussian coefficients. The two Gaussian Pascal recurrences give H_r(−u)=H_(r−1)(−u)−u^r H_(r−1)(−1) and H_r(−1)=H_(r−1)(−u)−H_(r−1)(−1). Thus for even r the normalized counts agree (both equal ∏_{1≤j≤r, j odd}(1−u^j)). Exactly A_r/S_r=q^{-r}. There are I_r(2m) choices of P, so the lift probability across all transverse swap-fixed residue graphs is
[Σ_{even r≤m} I_r(2m) S_r q^{-r}]/[Σ_{r≤m} I_r(2m) S_r].
For m=42, q=2 this is 0.803085221832…×2^{-42}; for q=4 it is 0.941190828500…×4^{-42} (integer product evaluation).

This is an unusually direct instance of the earlier missing-bit principle: the r quadratic diagonal coordinates decide integral liftability completely. A rank-even test alone is insufficient. The 42-dimensional mark can require 42 independent zero conditions. No assertion about arithmetic height bounds or full absolute shtukas is made.
