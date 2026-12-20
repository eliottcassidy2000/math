# Rational translation removes all exceptional pencils outside a finite set

The [odd-dihedral ceiling](https://github.com/eliottcassidy2000/math/blob/2698c1aaaf7872eb33b8183740099bec9ebede2a/research/bsd-all-odd-dihedral-pencil-coprime-fourier-cube.md) chooses a good direction for a fixed supported point. If the arithmetic comparison can instead be transported by a rational translation, there is a stronger geometric option: for any affine point P on a short Weierstrass curve E/Q of coordinate-field degree D>3, **all but finitely many rational translates S+P have no exceptional rational pencil at all**. More precisely the exceptional set has at most 12 times the number of involutions of Aut_Q(Q(P)), plus D² if 3 divides D. This does not show that the manuscript's marked kernel or its local sector inequality is invariant under these translations.

## Secant functions distinguish unordered pairs

For distinct points U,V write f_(U,V)(S) for the slope of the secant through U+S and V+S, a rational function on E over the algebraic closure. At −U and −V it has a simple pole with residue −1 against the invariant differential ω=dx/(2y): in the standard parameter t=−x/y at O, ω=(1+O(t))dt, and y/x=−1/t. The other poles occur where 2S=−U−V. These four points are distinct in characteristic zero and are distinct from −U and −V because U≠V. At such a pole put W=U+S, so V+S=−W and y(W)≠0. In a local parameter with differential ω at the point, the numerator y(V+S)−y(U+S) has value −2y(W), and the denominator x(V+S)−x(U+S) has derivative −4y(W). The residue against ω is therefore +1/2. There are no other poles: on a Weierstrass curve equal x-coordinates mean equality or negation. Thus the secant slope has degree six and its two poles of residue −1 recover the **unordered pair** {U,V}. In particular unequal pairs give unequal rational maps to the projective line. Two such maps of degrees six agree at at most 12 geometric points, by pulling back the diagonal of bidegree (1,1). This bound includes coincidences at infinity (vertical secants).

## Exclude quadratic and cubic fibres separately

Put F=Q(P). For rational S, translation and its inverse are over Q, so Q(S+P)=F. Any rational linear pencil at S+P has relative degree at most three by the line intersection; a vertical line has degree at most two on affine points.

A bad relative-degree-two pencil gives a nonidentity involution g of F over Q, and its line through S+P and S+gP has rational direction. Since D>2, choose an embedding σ of F into the algebraic closure with σP outside {P,gP}. A rational direction implies
```
f_(P,gP)(S) = f_(σP,σgP)(S)
```
as projective values. The unordered pairs differ, so this happens at most 12 times per g, independently of which rational direction was bad.

A relative-degree-three pencil gives a full nonvertical line section, so the sum over its three embeddings fixing the pencil value is O. Taking the trace over all embeddings yields D S + Tr_(F/Q)(P)=O. There are at most D² possible S, and this lane is absent unless 3 divides D. This argument does not require F/Q to be normal.

Consequently, if E(Q) is infinite, one can choose S outside the finite set, at which point **every** rational pencil direction is primitive on the translated point. For an arithmetic transfer that pins a specific point and does not allow rational translation, use the fixed-point bounds instead. The new diagnostic is geometric: the polar residues, not a pooled trace magnitude, identify exactly which two conjugate arcs a pencil could be comparing.
