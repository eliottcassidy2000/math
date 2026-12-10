# The pinned planar lift tree above every intermediate digit

This extracts the actual relative-closure Smith module from [Shannon's mod-p pinned rank census](https://github.com/eliottcassidy2000/math/commit/b3ff3b5207661fd932f4222352aed1124bd77357). Unlike a census of reductions to the first digit, it tests a specified pinned lift at any later precision. The setting remains formal mixed coordinates, distinct transverse line reductions, and fixed zero boundary conditions after subtracting the chosen base extension.

Let O be the unramified p-adic coefficient ring, with residue field of cardinality q, and let there be s marked lines. Put N≥2s−1, v=v_p(N), and R=N+1−2s. The homogeneous coefficients of a relative form vanish on each marked line iff both are multiples of Δ, the product of the lifted line equations. This stays true over O/p^k: divide successively by a linear equation, and upon restriction to a different line the earlier factors are units times powers of its parameter, which are not zero divisors in the coefficient-polynomial ring of that line. Thus the closure equation is one fixed rectangular integral map
`D:(A,B) ↦ ∂_y(Δ A)−∂_x(Δ B)`
from two homogeneous coefficient spaces of degree N−1−s to the degree N−2 space. It is surjective rationally: a relative closed form integrates over the fraction field and its potential, after normalizing the homogeneous constant away, is divisible by Δ²; the kernel therefore has dimension R. In particular its cokernel over O is finite.

Write M_k=ker(D mod p^k). From the prior rank census, the mod-p image of M_j has dimension R+h_j, where
`h_j = max(N/p^j−1,s−2) for 1≤j≤v, and 0 for j>v.`
For an integral diagonal entry p^e, the mod-p image of its kernel at depth j is nonzero exactly for j≤e. Free kernel slots always contribute R. Therefore **D has positive Smith exponents with multiplicity h_j−h_(j+1) at j**. All its other nonzero entries are units. This gives the entire finite obstruction module, not just the final missing rank on mod-p forms.

## Fiber formulas

Let e_1,…,e_t be these positive exponents. For ℓ≥k≥1 the number of distinct k-jets extendable to precision p^ℓ is
`q^[ kR+Σ_i min(k,max(0,k+e_i−ℓ)) ].`
Every extendable k-jet has exactly
`q^[ (ℓ−k)R+Σ_i min(ℓ−k,e_i) ]`
lifts at precision p^ℓ. Indeed a nonfree coordinate x in the Smith frame must satisfy p^e x=0, so at depth ℓ it lies in p^max(0,ℓ−e)O/p^ℓ. Reducing to depth k counts its available coordinates in the first formula. The space of choices above one successful lift is p^k M_(ℓ−k), proving the second. A uniformly chosen pinned k-jet has an integral lift with probability q^(−Σ_i min(k,e_i)); exactly the R free coordinates can be nonzero in an integral kernel.

For an individual Smith coordinate already pinned at depth k, let its visible valuation be t<k if it is nonzero. Its first failed precision is **ℓ=e+t+1**. Higher digits cannot change that leading valuation. A coordinate zero at the pinned precision can instead be lifted as zero and introduces no obstruction. Consequently if e_max>0, among pinned k-jets the latest possible first failure is k+e_max, attained by prescribing p^(k−1) in a coordinate of exponent e_max. This can occur despite the original mod-p datum having an integral lift: for k≥2 the displayed hostile jet reduces to zero mod p.

**Example.** In the p=3, N=9, s=5 example over F₉, R=0 and the positive exponents are (2,2,2). There are 9⁶ pinned jets both mod 9 and mod 27, but only 9³ of the mod-9 jets extend to mod 27, and only the zero one extends integrally. A nonzero divisible-by-3 pinned jet mod 9 can still lift mod 27 and then first fail mod 81, although its own mod-3 reduction lifts integrally. The extra loss is in the *chosen later lift*, not the mod-3 boundary or initial reduction.

Formal linear closure only; no polynomial Jacobian or Habiro identification is claimed.
