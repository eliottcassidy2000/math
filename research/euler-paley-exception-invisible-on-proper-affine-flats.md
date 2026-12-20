# The Paley integral defect is invisible on every proper affine flat

The [digitwise integral formula](https://github.com/eliottcassidy2000/math/blob/d5c6ae882c8389547f6e40471c247971d6c0a869/research/paley-trace-exception-formal-integral-and-line-rank.md) extends its line statement to a stronger comparison on flats. Let q=p^r≡3 mod 4 and consider the exceptional case 2^r≡−1 mod p. Write V for the full digit-degree box, and V°=ker Λ for the actual trace image before evaluation. Set μ=1/2. Then:

- For p≥7, V and V° induce exactly the same functions on every proper affine F_p-flat (including hyperplanes).
- For p=3 the same holds on any proper affine flat omitting μ. On a flat containing μ, the only difference is the condition that the restrictions vanish at μ. After removing μ, the allowed-point restrictions agree again, provided one can interpolate a midpoint indicator on that flat; the comparison before removing μ does not require such interpolation.

The first point is equality to the full *digit-box* restriction, not a claim that arbitrary functions on every higher-dimensional flat can be interpolated. In fact on a hyperplane there are p^(r−1) sites, and the full box dimension ((p+1)/2)^r can be smaller.

## A vanishing polynomial with nonzero integral

Let W be the k-dimensional linear direction of the affine flat, k<r. The monic subspace polynomial G_W(x)=∏_{w∈W}(x−w) is additive, hence has the form Σ_{j=0}^k a_j x^(p^j) with a_k=1. One proof adjoins an independent vector v: if G is the old additive polynomial, the new one is
```
∏_{t∈F_p} (G(x)−tG(v)) = G(x)^p−G(v)^(p−1)G(x).
```
Thus g(x)=G_W(x)−G_W(a) vanishes exactly on a+W, where a is any base point. It belongs to the digit box since k<r. The integral on every digit variable has mean μ, so Λ(g)=g(μ). If μ is outside the flat, that is nonzero.

If μ lies on the flat, set y_j=x^(p^j)−μ. Then g=Σ_j a_j y_j. For p≥7 take y_k g, which is still in V since its digit-degree is at most two in each variable. It also vanishes on the flat. Under Λ, mixed products of different centered digits vanish and Λ(y_k²)=1/12. Therefore Λ(y_k g)=1/12≠0. For any f∈V, subtract its integral times this correcting polynomial divided by the correcting integral. The new function agrees on the whole flat and lies in V°.

If p=3, Λ(f)=f(μ) because each digit has degree at most one. This proves the stated exact restriction comparison on a flat containing μ. For a singleton or a line, full interpolation (as in the linked proof) makes the midpoint deletable without changing the other values; for higher dimensions the statement deliberately does not assume full interpolation.

This uses the same marked boundary idea as the line proof, but the vanishing correction is constructed functorially from the linear direction W, not from a preselected coordinate hyperplane. The result is about local finite trace tables only, not elliptic rank.
