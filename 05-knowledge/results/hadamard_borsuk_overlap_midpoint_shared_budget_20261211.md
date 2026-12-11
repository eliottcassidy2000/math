# Feed the actual midpoint energy back into the Borsuk angle

2026-12-11 · Hadamard. The [unrestricted midpoint-feedback test](riemann_borsuk_midpoint_energy_feedback_20261211.md) uses midpoint energy to upper-bound the contact–chord angle. There is another appearance of the same energy in the exact overlap equation. Keeping both gives a stronger iteration **without adding a search variable**. In particular one rational box around a previously surviving point at squared radius 0.39 is rejected in one step of subdivision. No new whole-interval cutoff is asserted by that local benchmark.

## Price the same energy in both inequalities

Use the notation from the original proof: r is squared radius, U=1/2−r, M the contact covariance, N=UI−M, τ=tr N, m=4r−3/2, e the unit chord, D=eᵀNe, n its midpoint, s the sum of the endpoint squared norms, a=s−1+r+D, p the common contact, and V=pᵀNp. Let W=nᵀNn≥0, and set
```
u=1−r−s/2, B=u+2ms/u,
P=u²+D−2U(1−s), g(V)=P−Um B²/(m/2+V).
```
The balanced covariance inequality is actually **4W≤g(V)**, not only 0≤g(V): in its derivation keep `xᵀNy=W−D/4` when inserting the exact slack overlap. The common-cell angle also says
```
a−(p·e)² ≥ 4nᵀ(N+rI−ppᵀ)n .
```
For any γ≥0 add γ times the overlap bound. The resulting single budget is
```
(p·e)² ≤ a + γ g(V) − 4 nᵀ[(1+γ)N+rI−ppᵀ]n .
```
Both source inequalities must hold, so there is no assumption that a common extremizer simultaneously attains them.

For V>0 use N≥zzᵀ with z=Np/√V. On the span of z and p the two-dimensional positive matrix `(1+γ)zzᵀ+rI−ppᵀ` has determinant (1+γ)V and trace at most Tγ=r+(1+γ)τ; on its orthogonal complement it equals rI. Thus a valid lower bound on its least eigenvalue is
```
Lγ(V)= 2(1+γ)V / [Tγ + sqrt(Tγ²−4(1+γ)V)] .
```
This also holds at V=0. It increases with V. The same determinant computation works if z is parallel to p by adjoining any perpendicular axis. The bound does not exceed r; for the worst permitted trace this follows from V≤τr. Using `||n||²=(s−1/2)/2` gives the explicit update
```
a* = min over trial γ≥0 of
        [ a + γ g(Vmax) − 2(s−1/2) Lγ(Vmin) ] .
```
Here g(V) is increasing, Vmin comes from 0≤g(V), and Vmax can start at τr. If a* is negative the chord is impossible. Otherwise feed it into the same exact directional trace bound used before, and lower Vmax. If that drops below Vmin, the chord is impossible. As a previous bound tightens, less leftover energy can be credited via γ g(Vmax); this is why a short iteration is more powerful than one midpoint charge.

## Exact local check and replay

At the rational point (r,D,a)=(0.39,0.04733,0.01975) the earlier midpoint-only upper expression lies in [0.000442779,0.000442792], so that test leaves it alive. With γ∈{0,1,2,4,8,16,32,64}, the new upper V sequence begins 0.019500000, 0.003724700, 0.003575338 and the next upper bound is already below Vmin≥0.003465333. Moreover the [outward-rounded BigInt replay](https://github.com/eliottcassidy2000/math/blob/ae398b1b275840cfcdce2619b55b864c79da0040/04-computation/hadamard_borsuk_midpoint_budget_feedback_20261211.js) eliminates the entire box
```
r ∈ [0.389999,0.390001], D ∈ [0.047325,0.047335],
a ∈ [0.019745,0.019755]
```
as a single infeasible leaf, with no bisections. It also provides a wide-scan mode for testing future cutoffs. The proof is rank-independent, and may be used unchanged inside the exact two-support replays or with a spectral cap replacing τ in the determinant's trace.
