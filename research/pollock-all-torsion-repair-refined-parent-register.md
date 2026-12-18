# Repairing torsion at 2 and 3 by retaining a higher parent register

The [torsion-neighborhood theorem](https://github.com/eliottcassidy2000/math/blob/874a1421963bfb40148865eab2102589ad621f2b/research/pollock-torsion-root-neighborhoods-uniform-dyadic-phases.md) requires prime-to-six torsion when the parent modulus is exactly the coordinatewise maximum of the physical bank. Allow one extra choice: retain a parent comparison at higher precision than any physical center. Then the repair extends to **every prescribed finite set of rational phases**, including the dyadic and ternary ones, with no enlargement of the physical center list needed for these primary denominators.

Let d=2^u 3^v d₀ with (d₀,6)=1. Use an existing bank for all d₀-torsion phases on a fixed compact positive height band K, with parent moduli B₀,D₀. Increase the parent moduli to B=2^u B₀, D=3^v D₀; do not increase the physical center moduli B_i,D_i. At each parent take the single dyadic inverse w=O⁻¹(N) mod B and the three individually marked ternary roots x_j mod D. Define z_j=(B⁻¹(x_j−w) mod D)/D as in the linked theorem. Reducing w modulo B₀ gives w₀, and reducing the root modulo D₀ keeps its label. The two normalized reports then satisfy, exactly on the unit circle,
```
z_j,old = 2^u 3^v z_j,new + (B₀⁻¹(w−w₀) mod D₀)/D₀ .
```
The second term is O(1/D₀) **in circular distance**: w−w₀ is an integer multiple of B₀ with quotient bounded by 2^u−1. To verify the identity, multiply the new residue by 2^u, reduce it modulo D₀, and add (w−w₀)/B₀. Normalizing by D₀ accounts for 3^v.

Thus if a new reported root is within η₀/(2·2^u3^v) of any d-torsion point, its old report is within η₀ of a d₀-torsion point for all sufficiently large s. Here η₀ is the original repair radius. The existing physical bank therefore works for all those new marked neighborhoods, uniformly in K and in the dyadic class. The old theorem used exactly the parent maxima, but the same physical chart works with this higher-precision test by literal projection on the named register.

This distinguishes adding actual centers from increasing the precision of their common reference. The extra primary torsion requires only the latter. It still does not imply global covering: the radii shrink under projection and different menus may use different registers. There is no compactness argument from density of repaired torsion alone.
