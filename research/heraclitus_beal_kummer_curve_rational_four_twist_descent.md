# Beal's two cubic directions over Q: four twists, not four identical factors

[Beal preprint, §3.1](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=8). The separate [cover ledger](https://github.com/eliottcassidy2000/math/blob/a6f779cceab7d07b4d1b2d8d0f5135b11efb3465/research/beal-six-flag-integral-symmetry-and-twelve-cover-monodromy.md) identifies two cubic directions behind the twelve-sheet cover. [Fermat's genus-four calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/e16bab78b0f7f8b79c9792abb5c4ccf1afaf2e04/concepts/guarded-computation/beal-twelve-sheet-cover-jacobian-and-equation-numbers.md) splits the Jacobian over Q(i,zeta_3). What is lost when we forget that extension field? There is an explicit rational model, and its Jacobian over Q is isogenous to **four different quadratic twists of one elliptic curve**. The same descent predicts the exact point count at *nonsplit* good primes, not just split-prime checks.

## A rational model of the Kummer curve

Use the paper's fourth-root coordinate t. Over F=Q(i), write the two cubic directions as
\[
 A^3=\frac{1+t}{1-t},\qquad B^3=\frac{1+it}{1-it}.
\]
The omitted multiplier i in the first equality is already a cube in F. The zeros and poles are in disjoint pairs {1,−1} and {i,−i}, so the two classes are independent modulo cubes (read the relevant valuations). After adjoining the cube roots of unity this is the nine-sheet cover of the t-line that occurs in the 36-sheet normal closure of X. At each of four branch points three points have index 3. Riemann–Hurwitz gives 2g−2=−18+4·6=6, so g=4.

Put B=(Y+i)/(Y−i). The two equalities above become
\[
 t=\frac{A^3-1}{A^3+1}=\frac{3Y^2-1}{Y^3-3Y}.
\]
Their fiber product in (A,Y), with projective coordinates understood, is a smooth curve C over Q. Smoothness follows locally because the degree-three maps are tame and their branch sets are disjoint. Complex conjugation on the F-coordinate representation fixes A and sends B to 1/B (as a semilinear map on rational functions). It therefore swaps the two mixed cubic directions Z=AB and Z=A/B. Those are not separate rational summands on this model.

## The two mixed quotients and their descent

For Z=AB the equation for t is quadratic:
\[
 i(Z^3-1)t^2-(1+i)(Z^3+1)t+(Z^3-1)=0.
\]
Its discriminant is (1+i)^2 times −Z^6+6Z^3−1. Since i is available over F, the quotient is F-isomorphic to the rational genus-two curve H: y²=Z^6−6Z³+1. The conjugate mixed quotient is its complex conjugate. Over Q(i,zeta_3), the two degree-three maps correspond to different order-three subgroups of the Kummer deck group (Z/3)^2. Their pullback differential spaces intersect in the invariants of the whole group, which come from the t-line and are zero; each space has dimension two. Consequently the two pushforward maps give an isogeny from Jac(C) to the product of the two mixed Jacobians. Crucially, the map pair is conjugation-equivariant over F. Equivalently, by the adjunction of restriction of scalars, it gives an isogeny over Q
\[
 \mathrm{Jac}(C)\ \sim_{\mathbf Q}\ \operatorname{Res}_{F/\mathbf Q}\mathrm{Jac}(H_F).
\]

For the splitting of H, take u=Z+1/Z and v_\pm=y(Z\pm1)/Z². The two elliptic quotients are v_\pm²=(u±2)(u³−3u−6). The involutions are (Z,y)↦(1/Z,±y/Z³). Their invariant differential lines are distinct since their product is hyperelliptic, so the pair splits the Jacobian over Q. By moving the rational root u=∓2 to infinity and depressing the cubics, the resulting models are
\[
 E_+: y²=x³+21x-26,\qquad E_-: y²=x³-51x+142 .
\]
They have j-invariants 21³/8 and −51³/2, respectively. These are not the same rational isomorphism class.

There is an explicit rational 3-isogeny from E_+ to the −3 twist of E_-: put
\[
 R(x)=x+\frac{96}{x-3}+\frac{256}{(x-3)^2}.
\]
The identity (x³+21x−26)R'(x)²=R(x)³−459R(x)−3834 proves that (R(x),yR'(x)) is the map. Its three inverse images of infinity are the origin and (3,±8), all with the double x-pole appropriate for an unramified morphism there. Thus the map has degree 3 and, taking origins to origins, is an isogeny. The coefficients −459 and −3834 are 9·(−51) and −27·142, the quadratic twist by −3.

Restriction of scalars of an elliptic curve defined over Q from Q(i) splits up to Q-isogeny into the curve and its −1 twist (use the sum and difference under the quadratic involution). Combining the two descents gives
\[
 \boxed{\mathrm{Jac}(C)\sim_{\mathbf Q} E_+\times E_+^{(-1)}\times E_+^{(-3)}\times E_+^{(3)}.}
\]
In fact the factors are pairwise nonisogenous over Q. The j-invariant 21³/8 is rational nonintegral, so E_+ is non-CM (CM j-invariants are algebraic integers); then its rational endomorphism algebra over the algebraic closure is Q, and the Hom space between two differing quadratic twists has the nontrivial difference character, no rational invariants.

## A new numerical prediction and a group check

For every p>3 both covers have disjoint tame branch sets even after reduction. With a_p=p+1−#E_+(F_p),
\[
 p+1-\#C(\mathbf F_p)=(1+\chi_{-1}(p))(1+\chi_{-3}(p))a_p .
\]
Hence C has exactly p+1 points unless p≡1 mod 12; at those split primes the trace is 4a_p. This was independently checked at **every prime 5 through 97** by counting the two rational-map value sets with multiplicities over P¹(F_p), including infinity. Representative counts are 6 at p=5, 8 at p=7, 30 at p=13, 30 at p=37, and 102 at p=73. This clarifies when the chapter's geometrically identical factors are visible as identical arithmetic counts.

For the same marked U on the two covers, [the degree-24 common quotient](https://github.com/eliottcassidy2000/math/blob/149f905a3762d5e88ed46005d40a65e958084544/research/beal-two-cover-shared-dihedral-quotient.md) is governed by t↦it and t↦1/t. On (A,B) these lift as (B,A^{-1}) and (−A,−B^{-1}), respectively. The lifts satisfy the order-four/order-two dihedral relations, and normalize the cube-root multipliers. Thus over Q(i,zeta_3) the normal closure of this **shared quotient** has degree 72, with group (Z/3)^2 semidirect the dihedral group of order eight acting by signed axis permutations. Its curve is the same genus-four curve. This is *not* the degree-108 construction [adjoining the two covers over an equal base value](https://github.com/eliottcassidy2000/math/blob/b1f6676e97af5c473bbb77fae8473a54ae718e91/research/beal-order-three-six-flags-local-and-galois-ledger.md): the equal-argument and equal-base gluing problems have different function fields.

**Scope.** The geometry answers why 3, 4, 9, 12, 24, 36 and 72 occur in these selected cover readings; it does not independently justify the spectral-height theorem or Beal's conclusion. The companion equation audit separates these structural numbers from norm budgets and finite counts.
