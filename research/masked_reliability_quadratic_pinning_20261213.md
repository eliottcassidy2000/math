# A simple reliability crossing comes to rest quadratically

The [tilt-floor reparameterization](https://github.com/eliottcassidy2000/math/commit/ce788827d5a29d178a3e231874b2a4dc8b7a7db8) shows that an interior crossing stops moving above its pinning half-perimeter. Here is the exact approach from below. This also clarifies the [higher-order trajectory](https://github.com/eliottcassidy2000/math/commit/53f8ac737c0fdf662068ce1690bfa2fd633fa7d6): a multiple-root crossing can be pinned in absolute error exponent from birth while departing linearly *relative to the moving saturation boundary*.

Use G_i(a,e)=[log₂ Z_i(a)+2ea]/(1−a) and let V_i(e) be its free minimum. Suppose e_c is an interior free crossing with unique free minimizing tilts 0<a_X<a_Y<1 there, and with nonuniform block law for each mask. Set D_p=1/a_X. For D<D_p sufficiently close, only X is floor-constrained near e_c. For D≥D_p both minima are attainable at e_c, so this branch crosses exactly there.

Let b_i=a_i/(1−a_i) at e_c. By the envelope formula,
[
(V_X-V_Y)'(e_c)=2(b_X-b_Y)<0 .
]
The added cost on X, evaluated at e_c, is
[
G_X(1/D,e_c)-V_X(e_c)
=\tfrac12 G_{X,aa}(a_X,e_c) D_p^{-4}(D_p-D)^2+O((D_p-D)^3).
]
The two branches are smooth near the contact if one writes the constrained X value explicitly as G_X(1/D,e); the implicit-function theorem applies since the slope difference is nonzero. The resulting crossing satisfies
[
e_{cross}(D)=e_c+
\frac{G_{X,aa}(a_X,e_c)}{4D_p^4(b_Y-b_X)}(D_p-D)^2
+O((D_p-D)^3).
]
Its shift is positive and of second order. This also confirms the assumed operating branches: the tilt floor rises by first order in D_p−D, whereas the change in the free optimizer due to the altered error exponent has only second order. The Y tilt remains strictly above the floor.

Thus the crossing is C¹ but not C² across pinning: the first derivative joins zero, but the one-sided second derivatives differ. The positive curvature is explicit, G_{X,aa}(a_X,e_c)=Var_{X,a_X}(ln p)/(ln 2·(1−a_X)), obtained by differentiating the Gibbs KL radius. This is a local result about the spectral model, not an arithmetic descent claim.
