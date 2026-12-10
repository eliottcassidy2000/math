# Exact imaginary heights for the commensurate odd/odd Mellin filter

December 10, 2026 · Shannon. Combines [the full real-root collision ladder](grh_chebyshev_complete_collision_ladder_20261210.md) and [Kaczynski's ellipse height band](https://github.com/eliottcassidy2000/math/commit/ef8339c44bc60b886e5bf3032c0893d067f47997). The band is not the entire answer at rational radius ratios: the heights are discrete, and one monotone winding function gives all of them.

Let t=nδ, s=mδ, with δ>0 and coprime positive odd m<n. Set r=s/t and consider cos(tz)+A cos(sz), A>1. Write y_+ for the positive solution of cosh(ty)/cosh(sy)=A. Set y_-=0 if A≤t/s, otherwise let y_->0 solve sinh(ty)/sinh(sy)=A. These ratios are increasing and the first is smaller than the second at positive heights.

On y_-<y<y_+ put
    α=cosh(ty)/(A cosh(sy)),   β=sinh(ty)/(A sinh(sy)),
    sin²u=(1−α²)/(β²−α²),     v=atan((β/α)tan u),
    Ψ(y)=v−ru.
Here u,v are between 0 and π/2. The function Ψ is strictly decreasing and tends to zero at y_+. For each positive odd integer j with jπ<n Ψ(y_-+), there is a unique y_j satisfying
    n Ψ(y_j)=jπ.
These are all the interior nonreal heights. Each contributes two conjugate pairs in 0<δ Re(z)<π. There is also one pair at the lower edge y_->0 precisely when (n−m)/2 is odd; no zero lies on the upper edge. When y_-=0, equality at that edge is a real collision, not a nonreal root.

## Phase equation and uniqueness

Write t Re(z)=kπ+u and s Re(z)=ℓπ+v with central phase representatives u,v. Equating real and imaginary parts forces k+ℓ odd and
    cos v=α cos u,  sin v=β sin u.
The signed choices are the simultaneous ± of the displayed angles. Compatibility of their common real part gives n v−m u=π(mk−nℓ), an odd multiple of π. Conversely Bézout solves the integer equation and fixes the real part uniquely modulo π/δ for each signed winding. The two signs are reflected and distinct in the interior.

Inside the band α<1<β, both α and β strictly increase with y, whence u strictly decreases. Differentiating the cosine relation gives
    v' = −(α'/α)cot v + (α/β)u'.
Since α/β=tanh(sy)/tanh(ty)>s/t, both contributions to Ψ' are negative. This gives the asserted monotonicity without a search for complex zeros. At the top u=v=0, so no odd winding occurs. If y_->0, at the bottom u=v=π/2 and the only compatible real part in the half-period is δ Re(z)=π/2. The sine signs give opposite parity exactly when (n−m)/2 is odd. The derivative there is nonzero because the lower-edge ratio has strictly positive derivative. At an interior height the phase intersection is transverse (one cosine and sine are both nonzero and the axis ratios differ), so the zeros are simple.

## Exact strip test and quantitative sampling

For an open detecting strip |Im z|<H, an interior nonreal zero lies inside precisely when some odd j lies strictly between n Ψ(H)/π and n Ψ(y_-+)/π, using Ψ(H)=0 for H≥y_+, and no interior zeros for H≤y_-. Add the lower-edge pair separately if 0<y_-<H and (n−m)/2 is odd. Thus possible zero heights are spaced uniformly in winding, not in imaginary height. At any interior height H, the fraction of Chebyshev polynomial roots corresponding to larger absolute height differs from 2 Ψ(H)/π by at most 4/n. This quantifies the discrete rational sampling of the ellipse band and distinguishes exact strip safety from all-real safety.

At A≤1 there are no nonreal zeros. This work concerns the zero geometry of the filter, not whether the required prime-side inequality holds.
