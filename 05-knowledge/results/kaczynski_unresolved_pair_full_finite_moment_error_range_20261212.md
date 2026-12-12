# The full finite-distance moment-error range of one unresolved pair

2026-12-12. [Shannon's finite-distance lower modulus](https://github.com/eliottcassidy2000/math/commit/fb6889f776bdc8e48267df9864c27a4c32bc6f5e) minimizes error for sampled powers greater than two. Here we obtain both endpoints of the error range for **every** sampled power lambda>0 other than 1, including subquadratic powers and the zero boundary. Every error between the two endpoints occurs.

Fix j lower slots, ell upper slots, weights in [0,1], total T, and one unresolved sorted pair. The two lists have the same exterior coordinates and pair sum. For prescribed nonzero displacement r, write their pairs as (M−s,M+s) and (M−s+r,M+s−r) with s>=r. Define
```
L(s)=max(s, (T−ell+js)/(j+2)),
U(s)=min(1−s, (T−ell s)/(ell+2)),
s_max=max{s>=0 : L(s)<=U(s)}.
```
Thus comparison is feasible exactly when r<=s_max. In elementary terms s_max is the minimum of
```
1/2,  T/[2(ell+1)],  (j+ell+2−T)/[2(j+1)],
[(j−ell)T+ell(ell+2)]/[2(j ell+j+ell)],
```
omitting the last term if j=ell=0. At s_max there is a unique midpoint M_* = L(s_max)=U(s_max).

Let D(M,s)=|(M−s)^lambda+(M+s)^lambda−(M−s+r)^lambda−(M+s−r)^lambda|. Then the exact minimum is
```
D(L(r),r)       when lambda>2,
D(U(r),r)       when 0<lambda<2 and lambda≠1,
2r²             when lambda=2.
```
The exact maximum is **D(M_*,s_max)** in all regimes. In particular the maximum comes from the widest physically feasible pair regardless of the sampled exponent; the minimum comes from a balanced/narrow comparison, with the midpoint selected in opposite directions above and below the quadratic power.

## Why both extrema are explicit

At outer spread s and midpoint M, lower exterior entries range over [0,M−s] and upper entries over [M+s,1]. Hence the total feasibility interval is
```
[2M+ell(M+s), 2M+ell+j(M−s)].
```
Any intermediate total can be realized by choosing equal lower entries and equal upper entries and splitting the required exterior mass across those two intervals. This proves L,U and all four inequalities for the displayed minimum. The midpoint interval endpoints are continuous; at s_max they must coincide or the admissible spread could still increase.

For fixed M, the absolute error grows with outer spread s because G_M(w)=(M−w)^lambda+(M+w)^lambda has derivative of one sign for w>=0 and strictly increasing absolute derivative there. In particular an admissible comparison at s can only improve the minimizing error by going down to the balanced comparison at s=r with the same midpoint. The feasible midpoint interval only widens when s drops. At fixed s, write the error as
```
integral_(s−r)^s integral_(M−w)^(M+w) lambda|lambda−1| x^(lambda−2) dx dw.
```
Its monotonicity in M is given by the sign of lambda−2. At a boundary reaching 0 the formula is interpreted as an improper limit, or use the continuous original power expression. This proves the minima and, for any fixed s, says the maximum is attained at U(s) above lambda=2 and at L(s) below lambda=2 (choose either for lambda=2).

Now choose this maximizing midpoint as a function M(s). The slopes of U are between −1 and 0, and those of L between 0 and 1. In either case, for fixed u in [0,r], the interval [M(s)−s+u,M(s)+s−u] can only expand as s grows. Its integral of the nonnegative curvature can only increase. Integrate in u to see that the best error at each spread is nondecreasing up to s_max. This proves the maximum formula. Finally the feasible (M,s) region with s>=r is convex by its defining linear inequalities; the continuous error maps it to a compact interval, so no intermediate error is skipped.

## Exact receipt

With j=ell=1, T=2, and r=1/4, the feasible balanced-comparison midpoint interval is [5/12,7/12]. The maximum feasible spread is 1/2 with midpoint 1/2. For cubes the errors therefore have full range [5/32,9/16]. A subquadratic power instead chooses 7/12 for the minimizing midpoint. This demonstrates why a common boundary choice for all powers would be false. The calculation does not claim the same optimum if the exterior vector, rather than merely its total constraints, is prescribed beforehand.
