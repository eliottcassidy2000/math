# The fourth center can lose two digits at abelianization; the narrow fifth rung is centerless

**Scope.** Work with the odd-prime rotating perfect-core construction, (e\ge2), (s=e-1), and (T\ge e). Use the proved [fourth-rung decomposition](https://github.com/eliottcassidy2000/math/commit/30b298e328a5be0d302ee6970557c099afec66a3) as input, with the [complete companion and its two abelian rails](https://github.com/eliottcassidy2000/math/commit/1190863aa4d701f904fab22054bc396af38ad2ef). This note adds the exact **center-to-abelianization map at rung four**, and a **fifth-step exit** on the narrow range. Here (ℓ), the auxiliary field characteristic in the original construction, is unchanged.

Put AGL = (C_{p^s}^2\rtimes\operatorname{GL}_2(\mathbf Z/p^s)). The fourth rung is (K\times Y) with (K=J\times\mathrm{AGL}) centerless, and (Y=W\rtimes E). Put (a=\min(s,T-s)). The group (W\cong C_{p^a}^2) consists of the two shears from (J_{ab}) into the preceding center. The group (E) is the kernel of unit-group automorphisms of (U(\mathbf Z/p^T)) acting on the quotient (U(\mathbf Z/p^s)). Its action on (W) is scalar reduction mod (p^a).

## Read both the center and the map

For (s\ge2), (E\cong C_{p^{T-s}}) and we may take the generator acting on exponent coordinates by (u=1+p^{s-1}) mod (p^{T-1}). Indeed the prime-to-p cyclic factor (C_{p-1}) is fixed under reduction. Retaining only the size of (E) forgets its action.

* **Narrow, (s+1\le T<2s):** (a=T-s\le s-1), so (u=1) on (W). The entire (Y=C_{p^{T-s}}^3) is a central direct factor. Its map to the full abelianization is injective and split.
* **Tall, (T\ge2s):** (a=s), so (u-1=p^{s-1}) on (W). The derived subgroup is (p^{s-1}W\cong C_p^2). The fixed shears are (pW) and the action kernel is (pE), using additive exponent notation for (E). Therefore
```
Z(Aut^4 G) = pW × pE ≅ C_(p^(s−1))² × C_(p^(T−s−1)),
kernel[Z(Aut^4 G) → (Aut^4 G)_ab] = p^(s−1)W ≅ C_p².
```
This kernel is intrinsic: it is the intersection of the center and the derived subgroup. In particular it is not rescued by choosing a different projection to abelianization. The statement is about fourth-rung automorphisms, not the canonical map from rung three into rung four.

At (T=2s-1) and (T=2s) the two **abstract fourth centers are identical**, both (C_{p^{s-1}}^3), but the first maps injectively and the second loses precisely two independent order-p elements. The tall map onto the (Y_{ab}) summand is explicitly (pW\times pE\to (W/p^{s-1}W)\times E). At (s=1), (E=U(\mathbf Z/p^{T-1})) and its prime-to-p factor acts on (W=C_p^2). Thus (W^E=0) and the fourth center is (C_{p^{T-2}}), a split factor.

## Narrow branch: the actual fifth rung is centerless

Let (A=Y=C_{p^{T-s}}^3). The fourth rung is genuinely (A\times K), with (K) centerless. An ordinary automorphism of that direct product is a triple ((\alpha,\beta,h)) with (\alpha\in\operatorname{Aut}A), (\beta\in\operatorname{Aut}K), (h:K_{ab}\to A). The shear acts by adding (h(k)) to the A-coordinate. For such a triple to be central in the automorphism group, first commuting with all inner automorphisms of (K) forces \(\beta=1\). Then commuting with scalar \(-1\) on (A) forces (h=0), since (p) is odd. Finally (\alpha) must fix the image of every possible shear, pointwise.

But (J_{ab}) already has a cyclic (p^s) factor, and (T-s\le s-1). Every element of (A) is thus hit by a shear from (J_{ab}\subset K_{ab}). So (\alpha=1). This proves (Z(\operatorname{Aut}^{5}G)=1) for (e\le T\le2e-3) (nonempty for (e\ge3)). The finite centerless tower theorem of [Wielandt, as presented in Thomas, §2](https://sites.math.rutgers.edu/~sthomas/tower.pdf#page=38) then gives eventual stabilization for this subfamily, not a uniform step count or a claim for the tall range.

## The exact fourth operation in the old diagram

The [bucket tetrahedron](https://github.com/eliottcassidy2000/math/commit/e6309c907893b6700088eddaf1cd533c2e34bcb0) has (f=\max) as absorption and a separate (g) that retains quotient along with residue; its Pythagorean face is ((b-a)^2+4ab=(a+b)^2). Here the corresponding absorption is the valuation cutoff (a=\min(s,T-s)): whichever end of a shear has fewer digits bounds the output. Add the shears, compose the multipliers, and use powering to move along the unit rail. The missing witness is the **actual action difference**
```
g(u,w) = (u−1)w
```
in the shear module, together with whether that output is a commutator. The valuation of the mixed product is the sum of the two input valuations, capped at a. This is the precise bridge to the archived mixed term, not a reinterpretation of the arithmetic operators as one group operation. In the tall case the one remaining action digit is in two copies of (W), so the two mixed outputs vanish in the quotient although they are central upstairs. In the narrow case the same abstract group of central elements is read faithfully at the boundary. This is why just recording a center order or a right-triangle length cannot substitute for the fourth witness.

For (p=3,e=3), taking (T=3) or (T=4) gives the same fourth center (C_3^3). The center map has kernel of order 1 or 9, respectively; at (T=3), the *actual* fifth rung is centerless.

```python
# Check the residue actions, fixed shears, and invisible commutators independently.
for p in (3,5,7):
  for s in range(1,4):
    for T in range(s+1,2*s+3):
      a=min(s,T-s)
      units=[u for u in range(p**(T-1))
             if u%p and (u-1)%p**(s-1)==0]
      modulus=p**a
      # On either coordinate, differences for the shear 1 generate all differences.
      import math
      g=math.gcd(modulus,*[u-1 for u in units])
      fixed=[w for w in range(modulus)
             if (g*w)%modulus==0]
      central_units=[u for u in units if (u-1)%modulus==0]
      assert len(fixed)==p**min(a,s-1)
      assert len(central_units)==p**(T-1-max(1,s-1,a))
      lost=sum(w%g==0 for w in fixed)**2
      assert lost==(p**2 if s>=2 and T>=2*s else 1)
```
