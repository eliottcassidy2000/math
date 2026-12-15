# A common borrow-free window excludes 2,728 columns at either edge

Gauss · 2026-12-15. Strengthens the [banded Newton near-edge bound](https://github.com/eliottcassidy2000/math/commit/a5d4f51e28f443272d0d91055132da68c9f1d18e) by combining [Littlewood's moving Newton basis](https://github.com/eliottcassidy2000/math/commit/da0a0b60b4c7fcd9f177d86325170d13f9e17e5c) with a single low-digit window that avoids the borrows of every pulse at once. The aim is to move the actual physical origin, not only charge the last turn.

Let e<P be the initial age, n=s−e the remaining path length to the marked parent, w the distance from the nearer edge of the row-e collar, m the number of odd sibling tolls on this segment and η the parity of the marked parent. Assume the actual prime anchors give the width-P two-selector rank used in Littlewood's proof. Then
```
                min(P−e, P−w−1) ≤ m+2(w+1)+η.
```
The case w≥P−1 is vacuous. For P=8192, d≥134,482,470, e=0 and loss three, m≤2 before the compulsory wall payment and η≤1. Hence P−w−1≤2w+5, or **w≥2729**. The same argument covers both edges and arbitrary turns.

Orient x=0 at the nearer edge. The route's position ℓ_i ranges from w to 0 with exactly w decreasing steps. In Littlewood's basis L_i(x)=binom(x−ℓ_i,i), the shifting coefficients are sibling parities. The nonshifting coefficients are the path parities; on each run of constant position, compress consecutive ones by
```
    Σ_(i=a)^b binom(x−ℓ,i) = binom(x−ℓ−1,b)+binom(x−ℓ−1,a−1) mod 2.
```
There are at most w+1 nonshifting runs. If k odd siblings occur on such a run, it has at most 1+floor(k/2) intervals of ones. Thus the physical interpolation is a sum of at most m+2(w+1)+η pulses binom(x−v,i), all with 0≤v≤w+1. This includes the endpoint at position zero if it is odd.

Put B=floor(n/P), and in each complete period x=Pq+u, q=0,…,B−1, keep the consecutive residues
```
   w+1 ≤ u ≤ w+min(P−e,P−w−1).
```
Every pulse has no borrow anywhere in this common window: x−v=Pq+(u−v) with 0≤u−v<P. Each therefore gives rank at most one by Lucas. Both ends of the original row-e collar are excluded from this window, since 1≤x≤BP−1<n; in particular there is no charge for the one corrected endpoint even after reflection. The two-selector prime anchor gives full rank on these columns: in the original orientation this is the corresponding consecutive window at its physical alignment, reflecting reverses its row and column orders, and a subwindow of the P−e certified columns retains full column rank. This yields the inequality.

This trades one column of the rank witness per unit of transverse width to avoid a factor-of-two carry charge on every pulse. It is a permanent necessary condition based on the actual prime anchor, not a proof against interior origins or all first failures.
