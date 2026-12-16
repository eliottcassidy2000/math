# A multitime Gilbreath filter that cancels the early slab over the integers

The [sparse dyadic filter](https://github.com/eliottcassidy2000/math/blob/e0936f0611f1ddfc1eee5fcb7a9adb66ecf380fe/research/gilbreath-multitime-carry-early-blindness-all-dyadic-precisions.md) trades additional times for a prescribed binary precision. At fixed half-time step h there is also a finite **exact integral** filter. Its maximum extra time is h², independent of precision, and this is minimal in the stated equally spaced sampling model. This is an observable of the late slabs; it deliberately kills the seed contribution too.

Write E for the forward position shift and L=(E−1)^h. Set (x_j) to be the actual row at depth jh, (j≥1), so (x_{j+1}=Lx_j+U_j) with (U_j) the exact comparison correction on the j-th late slab. We use only time slots (jh) and spatial offsets having the form ih. Set (u=E^h), and put
```
P_h(u,T) = Res_X(X^h−u, T−(X−1)^h)
         = sum_(j=0)^h p_j(u) T^j.
```
The filter applied at any fixed grid position is (\sum_{j=0}^h p_j(E^h)x_{j+1}). It is exactly
```
sum_(a=1)^h [sum_(j=a)^h p_j(E^h) L^(j−a)] U_a.
```
Indeed the coefficient on the whole first observed row is (P_h(E^h,L)=0). No choice of sign pattern, residue, or array height is involved.

The resultant lies in ℤ[u,T], is monic in T, and deg p_j≤h−j. To see the latter, compute the product over X=ζE before replacing E^h by u. The coefficient of T^j has E-degree at most h(h−j), and is invariant under E↦ζE. Thus all its exponents are multiples of h. This gives at most ((h+1)(h+2)/2) named reads, each in the triangular aperture with end depth (h+1)h. The last term is exactly the apex at that depth.

## Examples and minimality

Let (Z=T−u−1). For h=2,
```
P_2 = Z²−4u.
```
For h=4 the two pairs of fourth roots give
```
P_4 = (Z²+4u)² − u[12Z+16(u+1)]².
```
So 15 reads or fewer already cancel the entire first four-fold slab *over the integers*, using depths 4, 8, 12, 16, and 20. These are coefficients in the displayed operators, not independent flags. The result remains subject to the late-slab term and gives no wall-height bound.

For any polynomial filter on these offsets, exact independence from an arbitrary first-row state requires (Q(E^h,(E−1)^h)=0) as a polynomial in E. The field extension ℚ(E)/ℚ(E^h) has degree h. Over the field with roots of unity, the h conjugates ((ζE−1)^h) are distinct: their linear coefficients in E already differ. Thus the minimal polynomial of L over ℚ(u) has degree h and is (P_h). An exact nonzero filter needs time span at least h in the block index (remove an initial power of T if omitted times leave leading zeros). If the first observed block is depth h, it must reach at least depth (h+1)h. This is not a lower bound on dyadic-only filters or on adaptive queries in a restricted class of prime arrays.

An exactly blind operator must erase the seed as well: it annihilates the whole first observed row, not just its even perturbation. That is why the finite-precision filters can give a surviving seed bit that this characteristic-zero construction does not.
