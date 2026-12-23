# 000103 — cross the monotone quarter ceiling by buying a small opposite-sign budget

Cycle 170/223. Pure analytic prime-gap research. The previous result excluded reaching the ideal 1/4 upper coefficient within the monotone derivative class. The next alternative is to price negative and positive zero sums separately, not optimize the same kernel again.

## Exact sign-budget relation
Use the even normalized Hann density w(v)=(1+cos πv)/2 for |v|≤1, zero outside. Its Fourier transform K(u)=π²sin u/[u(π²−u²)], with removable values at 0 and ±π. Define B=∫₀∞ u max(K'(u),0)du and A=∫₀∞ u max(−K'(u),0)du. Integration by parts and inversion give A−B=∫K=π. Both converge because K,K'=O(u⁻³). Thus for a signed bound −bT≤S_x(T)≤cT the middle-band cost is at most πc+B(c+b).

## Certified variation
B<.63. Here is a reproducible bound rather than an unchecked quadrature.
On [0,10] midpoint step .001 yields .2865383456913066. On [10,256] step .01 yields .27117861184486214. For the first interval |K'|≤1, |K''|≤1/3 (variance bound), so uK' and its positive part have Lipschitz constant ≤13/3 and midpoint error ≤10(13/3)(.001)/4<.010834.
For u≥10 write K=−H sin u with H=π²/[u(u²−π²)]. The elementary rational bounds H≤11/u³, |H'|≤36/u⁴, |H''|≤156/u⁵ follow by logarithmic differentiation and π²<10. Thus |(uK')'|≤11/u²+83/u³+192/u⁴. The integral of this decreasing majorant from 10 to infinity is 1.579. Its left Riemann sum with spacing .01 is at most 1.579+.01·.2122, so midpoint error <.004. The tail beyond 256 bounded by ∫(11/u²+36/u³)du is <.043244. Their sum is <.616, hence B<.63.

Replay integer arithmetic: Q=10³⁵, π≈314159265358979323846264338327950288/Q (within 1/Q). Midpoints represented exactly at this scale. Reduce angles mod 2π to [−π,π]. Compute sin and cos by 30 Taylor recurrences, with each multiplication and division truncated at Q. Put P=π², z=u(P−u²); evaluate K'=P[cos(u)z−sin(u)(P−3u²)]/z². The midpoints avoid u=π and have |z|>.001, so each rounded derivative error is <10⁻¹⁸ using the accumulated polynomial error (30 terms and |angle|≤π). The given decimals rounded upward to .286539 and .271179 suffice. No endpoint evaluation at the removable singularities is required.

## Conditional Andrica with asymmetric constants
Assume RH and −T/50≤S_x(T)≤13T/50 throughout √x/log x≤T≤√x log³x, x=p+√p, p≥4·10¹⁸. Then central harmful term ≤(13/50)π+(.63)(14/50)<.993214.
As in cycle 099, the lower trivial zero-count band costs at most 4(1.001)³/(9L²)<.000254, ignoring the additive 24. Since derivative is no longer monotone, the additive term costs ≤24a∫|K'|. On [0,10] use |K'|≤1 and beyond 10 use 11/u³+36/u⁴; total <11, so this is <.000001. High band with U=.999L³ has cost at most (11L/U+18L/U²)/2<.003123. Total <.996592. Main >.999999, prime powers <.000006, trivial zeros negligible and the verified prefix overlaps as before. Thus these asymmetric finite-band assumptions imply all Andrica.

The positive coefficient .26 is above the monotone-only ceiling, but the negative-side condition is NEW and must not be suppressed. The tradeoff is precisely cπ+(c+b)B; this is not an unconditional gain or a proof of the zero bounds. The next task is to seek prime-independent reasons for limited negative mass, or an integrated substitute in only the rising Fourier lobes.

## Mechanism joins
* [Euclid signed bank with holes](./euclid-pell-post-gamma-signed-bank-rank-with-holes.md): exact signed feasibility can need only the active support, not deleted coordinates.
* [Hardy–Littlewood tournament window fault-distance rook grid](./hardy-littlewood-tournament-window-fault-distance-rook-grid.md): both shores can carry different tariffs without equating the errors.
* [ROOT positive transport covariance](../05-knowledge/results/root_positive_transport_20261017g.md): a fixed sign assumption can fail under transport; keep two separate budgets.
* Gauss's unequal-child sinc window trades lobes against one another; this alternative asks whether opposite signs of the arithmetic input buy a cheaper nonmonotone window.
