# A common curve for the icosahedral tiling, the Petersen edges and elliptic 3-torsion

**PROVED over the complex numbers unless a field is specified.** Pull either of the two degree-fifteen Petersen covers of the modular j-line back to the equilateral torus branched above its three distinguished values. Both give the same surface of genus seven: the quotient of the unfolded icosahedron by a Klein four-group of rotations. Over the intermediate five-label surface the five triples become an everywhere unramified cyclic cover of degree three. Its defining torsion class comes from an explicit elliptic quotient of a genus-three Picard curve over the rationals.

## The base change that identifies the two geometries

Write J=j/1728. The torus B given by v²=u³−1 maps to the J-line by J=u³. Its degree-six deck group over the complex numbers is cyclic. The ramification indices above 0,1,∞ are 3,2,6. Deleting the cusp and viewing 0 and 1 as orbifold points gives the commutator subgroup of the modular group Γ=C₂*C₃, since its abelianization is cyclic of order six. Equivalently B is a torus tiled by two equilateral triangles, with the marked lattice point above the cusp.

The regular icosahedral rotation quotient of Γ is A₅: impose a fifth power on the cusp in the triangular flag presentation. The restriction to the commutator subgroup has full image since A₅ is perfect. This is the regular degree-60 icosahedral unfolding over B. One construction takes the connected common cover of the icosahedral rotation quotient and the equilateral directions quotient of Γ. This gives the same kernel as unfolding the equilateral faces until the linear holonomy vanishes. The covering over B has twelve points of ramification index five, hence genus 25. [Geometric construction](HOLONOMY-PLATONIC-COVERS.md) · [Athreya, Aulicino and Hooper on Platonic unfoldings](https://arxiv.org/abs/1811.04131)

In either [modular edge action](OGG-PETERSEN-TORSION.md) the Γ-image is C₃×A₅, and the C₃ factor is the abelian character supplying the simultaneous rotation of the five triples. On the commutator the image is exactly A₅, acting on its fifteen cosets of a Klein group V. This restriction removes the distinction between the two marked rotations. In the quotient of the unfolding by V, a small loop about the marked point has action T⁶, where T originally acted as a 15-cycle. Now it has three cycles of length five. The degree-five quotient by N(V)=A₄ has one cycle of length five. Riemann–Hurwitz on the two covers of the torus gives genera 7 and 3. The map between them has deck group A₄/V=C₃. The ramification index on top and bottom is five over the sole possible branch value, so this intermediate map is unramified. The fifteen sites of a generic fiber are the actual Petersen edges, and the map forgets their pairings down to the five omitted labels. This identifies covers with a specified action on the fiber. It makes no claim that an affine motion of an individual solid has order fifteen.

## An explicit Picard curve and its two elliptic maps

The five-label map on the j-line is J(t)=−t³(2t²−5t+20)/108, with J(t)−1=−(2t+3)(t²−2t+6)²/108. On its torus base change put s=6v/(t²−2t+6) and y=−6u/t. The smooth projective normalization is
$$
                Y:\quad y^3=9s^4+33s^2+64.
$$
Indeed t=−3(s²+1)/2, u=−ty/6 and v=s(t²−2t+6)/6 give the inverse in the function field. The quartic is separable and has degree coprime to three. Its four zeros and the unique point at infinity are totally ramified in the y-cube cover of the s-line, giving genus three independently. The map f=(u,v) to B has degree five.

The involution σ(s,y)=(−s,y) fixes the functions X=4y and Z=4(6s²+11). They generate the fixed field and satisfy
$$
          E':\quad Z^2=X^3-2160.
$$
Indeed (6s²+11)²+135=4y³. Thus π=(X,Z) has degree two. The torus map intertwines σ with elliptic negation, whereas π is fixed by σ. Both maps and both elliptic curves are defined over the rationals.

In particular the Jacobian of Y is geometrically isogenous to **three elliptic curves of j-invariant zero**. The elliptic subvarieties pulled back along f and π are independent, since σ acts by opposite signs. Their complementary elliptic factor is defined over the rationals up to isogeny, using the connected kernel of the pair of pushforwards. Over the complex numbers the order-three automorphism y↦ζ₃y preserves all three factors, since it descends through both maps. It has no fixed differential on Y: the quotient is the s-line. Its restriction to the complementary elliptic factor is therefore a group automorphism of order three, forcing j=0.

The complementary elliptic curve is explicitly $E_{337500}$ over the rationals. Its optimal quotient has degree ten and ramifies simply at precisely the four finite quartic roots. Thus the three elliptic quotient degrees are two, five and ten. [Explicit third map and exact split Jacobian](PICARD-RESIDUAL.md)

## The torsion class that supplies the three edges

Let r±=(5±3√−15)/4 be the two simple zeros of J(t), and O the unique point at infinity on Y. Over t=r± there are two points P±,₁ and P±,₂, with y=0 and opposite s. The deck rotation on fifteen cards is recovered by adjoining a cube root of t−r±. The divisor is
$$
    \operatorname{div}(t-r_\pm)=3D_\pm,qquad
    D_\pm=P_{\pm,1}+P_{\pm,2}-2O.
$$
At the zeros this follows from the simple quartic roots in s; t has pole six at O. Since (t−r₊)(t−r₋)=−54(u/t)³, the two divisor classes are negatives. The constant −54 matters over a number field; the identification of the two covers asserted above is geometric.

Their order is exactly three. Under π their two points have common image Q±=(0,∓12√−15) on E', and O is the sole point above the elliptic origin with multiplicity two. Thus D± is the pullback of Q± minus the origin. Q± has exact order three by its horizontal flex tangent. Pullback of degree two is injective on elliptic 3-torsion because the norm after pullback is multiplication by two. This also proves that adjoining the cube root yields a *connected* unramified cyclic cover. Galois exchanges the two nonzero classes exactly by the character of the field of discriminant −15.

More concretely, over the algebraic closure the genus-seven cover is the pullback along π of the rational 3-isogeny
$$
             E_{80}: z^2=x^3+80\quad\longrightarrow\quad E_{-2160}: Z^2=X^3-2160 .
$$
For the curve with constant b the formulas are X=(x³+4b)/x², Z=z(x³−8b)/x³ with target constant −27b. Its dual kernel consists of the origin and the two Q±. The associated character group of the covering is exactly that dual kernel in the Picard group. Equivalently the tangent function Z−Z(Q±) has divisor three times Q± minus three times the origin; its pullback is −16(t−r±). Adjoining a cube root gives the same geometric cyclic cover. This is the cubic twist by 4 of the isogeny E₂₀→E₋₅₄₀ over the modular line. Together these formulas identify a specific piece of Jacobian torsion, a degree-three map of actual surfaces, and the five three-element fibers on the Petersen edges.

This genus-seven curve has degree fifteen over the marked torus. The other genus-seven curve in the [full four-point modular tower](OGG-PETERSEN-TORSION.md) is a degree-180 cover of the j-line with different marked ramification. Genus equality alone gives no identification of those two curves.

Run `python3 05-knowledge/results/nim39_fraction_dynamics_20261210/petersen_picard_curve.py` for an independent exact function-field verification.
