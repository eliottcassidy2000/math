# Prescribed first-Witt output: exact two-axis cost by three polynomial remainders

This extends the [bare output calculation](https://github.com/eliottcassidy2000/math/commit/05d41a6ff62cc7177982c4a589e9c716562072f1) and gives an explicit coefficient-level test beyond the [short primitive obstruction](https://github.com/eliottcassidy2000/math/blob/6b130e9b0135452ef5df1a78bb9ee195f1f07d3b/research/roth_short_primitive_first_output_two_axis_no_discount_20261215.md). The test is for a **prescribed entire higher-output term**, not a claim that optimizing that term over the released terminal recursion has been solved.

Let F be a homogeneous binary form of degree d over F_p, with an integral lift to compute the first ghost carry and with both end coefficients nonzero mod p. Use the graph
```
z=F(x,y),   w=P(x,y)u+Q(x,y)v+C(x,y),
P=F_X(x^p,y^p), Q=F_Y(x^p,y^p).
```
Assign raw prices (1,1,c,p,p,pc) for x,y,z,u,v,w, 0≤c<d. Fix a literal head polynomial T(x,y,z) of true homogeneous degree q (with z of true degree d). Require the entire part containing w to be exactly Tw; all corrections must be independent of w. If q<pd this is also what happens in true degree pd+q when the coefficient of w has been prescribed, since w² cannot occur. The other terms may depend arbitrarily on both donors. Require graph image divisible by x^A y^B, allowing zero. Write S=pd+q, δ=d−c, M₀=the actual raw weight of the fixed product Tw.

## Exact criterion

Put φ(t)=F(1,t). Dehomogenize the three marked target coefficients
```
G_u = (T(x,y,F) P)(1,t),   N_u = S−p,
G_v = (T(x,y,F) Q)(1,t),   N_v = S−p,
G_0 = (T(x,y,F) C)(1,t),   N_0 = S.
```
For an integer discount count k≥1, define J_i(k) as the unique degree <d k remainder of t^(−B) G_i(t) modulo φ(t)^k. The inverse exists since φ(0) is a unit. The largest common feasible k is the largest integer such that, simultaneously,
```
deg J_i(k) ≤ N_i−A−B         for i=u,v,0.
```
Here deg zero is −∞. It suffices to check k≤ceil((S−M₀)/δ) when looking for the cheapest raw price; k=0 always passes, since the literally expanded graph relation kills all three coefficients. The condition is monotone by reduction modulo smaller powers. The exact minimum raw weight is **max(M₀,S−δk_max)**. For fractional weights or any proposed W, use the equivalent cap test W≥M₀ and k=max(0,ceil((S−W)/δ)); no rounding choice changes the test.

Proof. Project to true degree S. No donor monomial other than u, v, or 1 contributes to these respective graph coefficients; higher donor terms cannot help and may be dropped in the construction. In lane i a correction must be in the image of head terms with z-exponent ≥k. These images are exactly the homogeneous degree-N_i multiples of F^k: the converse is realized by replacing a single F^k with z^k in the head presentation. Both marked boundaries force the final coefficient to be x^A y^B times a homogeneous polynomial, i.e. t^B H_i(t) with deg H_i≤N_i−A−B. It must agree with G_i modulo φ^k. The remainder J_i is the unique possible smallest-degree choice; adding a nonzero multiple of φ^k strictly increases degree. This proves both directions and constructs one correction by dividing t^B J_i−G_i by φ^k and homogenizing. Both end coefficients nonzero ensure deg φ=d and make that homogenization faithful at the x-axis. All three coefficients are corrected using a *single* common k. Thus the test tracks the named multiplier in the chart rather than keeping only the ranks of its donor lanes.

## A sharp refinement of the short-multiplier boundary example

At p=5, F=x³+2y³, T=x³y+3y⁴ and (A,B)=(6,1), the three inverse remainders at k=4 have degrees (3,7,9), which fit (7,7,12). At k=5 their degrees are (3,13,12), so the v lane fails. The exact optimum is **7+4c** for every 0≤c<3, not only the zero-price tie 7. Indeed S=19 and the fixed term itself has raw weight M₀=4+5c, strictly below 7+4c in this interval. Here the donor coefficient u of the attained graph image is nonzero, so the optimum is not merely the zero graph relation. This case and the independent monomial enumeration are in the companion replay.

## Consequence and scope

The remainders give the precise next test on a *named* outer multiplier, with both axes kept. It neither discovers the multiplier nor certifies its membership in the earlier stage's bounded spaces. The [actual outer-multiplier source lift](https://github.com/eliottcassidy2000/absolute-shtuka/blob/26b3ad05867960da73e0d038eda322dbc094b777/sources/project11-roth-first-carry-mark-fits-actual-terminal-rows.md) uses such membership from the Lean argument and is not replaced here. The [fixed-axis Hermite jet budget](https://github.com/eliottcassidy2000/math/commit/528619084008c822f3c49ca50a37e175c7883da3) and the [weighted staircase translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) motivate keeping the exact requested values instead of a total Smith loss. This is a first-output coefficient computation, not an absolute shtuka.
