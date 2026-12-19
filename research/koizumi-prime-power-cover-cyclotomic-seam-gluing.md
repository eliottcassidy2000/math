# Prime-power circumference covers glue by one named cyclotomic jet

Extends the [double-cover fiber product](https://github.com/eliottcassidy2000/abstract-structures/blob/f0577f8ba4e4559880f79691e74c9634bf13c0d0/abstract-concepts/signed-cycle-double-cover-exact-integral-gluing.md) using the [universal Laurent seam module](koizumi-universal-twisted-seam-smith-module.md). Fix half-circumference m and height n, and put d=gcd(m,n), r=n/d. Enlarge the circumference by v=p^k, and set u=v/p. Each integral checkerboard class on the v-cover is uniquely the compatible pair of its class on the u-cover and its class in the new primitive vth-root seam. Compatibility is on a *named mod-p jet*, not just on a total count.

Work over Λ=Z[t,t⁻¹]. For each cyclic component Q=t^r−1 (d−1 such slots) or Q=N_r(t) (one slot), the canonical evaluations in the original shift variable give
```
Λ/(Q,t^v−1) ≅ Λ/(Q,t^u−1) ×_{Λ/(Q,t^u−1,p)} Λ/(Q,Φ_v(t)).
```
Indeed t^v−1=(t^u−1)Φ_v and Φ_v equals p modulo t^u−1. This is not CRT over a field, and simply applying right-exact specialization to a fiber product would not prove it.

### When v divides r

Before imposing Q, the usual integral exact sequence for two monic factors gives the fiber product (their ideals intersect in their product). If Q=t^r−1 it is already zero on the v-cover. If Q=N_r it vanishes in the new primitive branch and on the old branch it reduces to (r/u)N_u, a multiple of p. Its relation in the unspecialized fiber product is exactly ((r/u)N_u,0), and all multiples of the old relation lift because projection to the old ring is onto. Quotienting therefore preserves the displayed fiber product. The compatibility modulus for every slot is the full u-term jet F_p[t]/((t−1)^u).

### When v does not divide r

Let s=p^v_p(r)≤u. The v-cover and u-cover branches coincide canonically. For Q=t^r−1 they are both Λ/(t^s−1) by the binomial Euclidean identity. For Q=N_r first deduce the same binomial via (t−1)N_r=t^r−1, then reduce N_r to (r/s)N_s. The new primitive branch coincides with the common mod-p quotient. For the power slot the latter has p^s elements and jet length s; for the norm slot it has p^(s−1) elements and length s−1. The primitive branch surjects onto this common quotient. To check equality use the norm in Z[ζ_v]: 1−ζ_v^r has absolute norm p^s (ζ_v^r has prime-power order v/s and 1 at that cyclotomic polynomial gives p); division by 1−ζ_v lowers the norm by p for N_r(ζ_v). The equal orders prove the claimed isomorphism, including the zero jet at s=1 in the norm slot.

Thus the number of independent agreement coordinates on each checkerboard is d·u when v|r, and d·s−1 otherwise. In the second case the primitive branch adds no independently selectable class; it only reads those overlap coordinates. At the first step p=2 this recovers the already known positive/negative agreement rule. Higher prime-power steps require the genuine nilpotent jet (t−1)^u, not u separate evaluations at t=1. This is a finite integral model of the earlier mixed-lattice gluing principle, not an arithmetic Frobenius descent theorem.
