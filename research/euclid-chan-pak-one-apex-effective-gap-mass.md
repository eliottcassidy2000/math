# Effective one-apex endpoint-gap mass and a two-per-row bound

The [one-apex chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) has a linear sweep independently obtained by [Littlewood](https://github.com/eliottcassidy2000/math/blob/2b9f3521c652c3ec27cf16409e47d7bca786defe/research/littlewood-chan-pak-one-apex-linear-two-shore-sweep.md) and [Euclid](https://github.com/eliottcassidy2000/math/blob/f751b3999be43b13cc9a2b51918413cfe3bb21f8/research/euclid-chan-pak-one-apex-linear-census-marked-density.md). The latter and [Heraclitus](https://github.com/eliottcassidy2000/math/blob/46ad60328b4d49ebd26e6384fc370dc4cc5666ca/research/heraclitus-chan-pak-one-apex-gap-asymptotic-chart-mass.md) independently found the marked mass constant. Here it admits the effective estimate
```
number of marked triples = (3/2) log(3/2) N + O(N^(11/12)).
```
It follows that the number of missed values is at least (3/4 - (3/2) log(3/2))N - O(N^(11/12)). This is a bound on one-apex realizations, not unrestricted Chan–Pak, and is not a density statement for the distinct image.

## At most two x values at each y,z

The support restricts y<N/3. In a two-step x increment the lowest bit stays fixed, so the largest possible positive reversal jump is N/8. Also 0<=J(x)<=x/2 and x<N/2 imply a J increase at most N/4. The singleton ceiling increments by exactly one. Thus f_z(x+2,y)-f_z(x,y)> (23/24)N-1 > (3/4)N. The last inequality uses N>=32. Since f_z is strictly increasing in x, a fixed y,z has at most two marks in a gap of width 3N/4.

## Explicit discrepancy estimate

Let v=y/N and ψ(y)=Ny/(N-y). Fix a power of two q, write x=a mod q, y=b mod q, and index y=b+qj. For any consecutive j interval with v in [0,1/3], set θ_j=ψ(b+qj)/q. If h is a positive integer and hq<=N/16, then
```
|sum exp(2π i h θ_j)| = O(sqrt(hN/q)+h).
```
Indeed the increments of hθ_j are monotone in j, run over O(h) integers, and successive ones differ by a quantity bounded above and below by absolute positive multiples of hq/N. Delete all j whose increment lies within ε of an integer. There are O(εN/q+h) such j. Each remaining monotone interval contributes O(1/ε) by telescoping with 1/(exp(2πi Δ)-1): on a unit interval the real part is constant and the imaginary part is a monotone cotangent, with variation O(1/ε). There are O(h) intervals. Choose ε=sqrt(hq/N).

For fixed angular interval I, the counting discrepancy on a j interval of length L is
```
O(L H^(-1/2) + sqrt(HN/q)+H),  Hq<=N/16.
```
For an elementary smoothing derivation, enlarge and shrink I by δ=H^(-1/2) and convolve with the degree-H Fejér kernel. Its mass outside δ is O(1/(Hδ)), from the bound O(1/(H sin²(πt))) on the kernel. Thus these polynomials give upper and lower bounds up to O(H^(-1/2)) pointwise. Their nonconstant Fourier coefficients are O(1/h), as for the interval indicator. Apply the exponential sum bound and sum h<=H. Wrapped intervals can be split in two.

## Sum over the moving intervals

For fixed a,b and center bit z, the gap condition becomes a moving interval for x-ψ(y). Its endpoints are smooth functions of v on [0,1/3], with uniformly bounded derivatives, up to error O(1/q+log(N)/N). This follows from the linked digit expansion: writing A=reverse_q(a)/(2q) and B=reverse_q(b)/(2q), the normalized correction is -(1+v/(1-v))A+(1-v)B-z(v/(1-v)+v)/2. The interval length is (3/4)/(1-v) before the small rounding error, and translating it to the angular variable divides lengths and endpoint errors by q. The x-range endpoint can affect only O(1) choices of y, because x=ψ(y)+O(1) and ψ has derivative bounded away from zero.

Divide [0,1/3] into V bins, freeze endpoints at each bin center, and use outer and inner interval guards of radius O((1/V+1/q+log(N)/N)/q). For a single residue pair and bin there are N times the bin length divided by q, plus O(1), allowed y values. Taking angular means and summing the two center bits, all q² residue pairs and all V bins, the central term is (3/2)N times the Riemann sum for the integral of (1-v)^(-1). Rounding errors and replacing the integral cost O(N/q+N/V+log(N)+qV). The discrepancy after summing costs
```
O((Nq + q²V) H^(-1/2) + q²V (sqrt(HN/q)+H)).
```
Take q a power of two of order N^(1/12), V of order N^(1/12), H of order N^(1/3). Then Hq<=N/16 for large N and each error is O(N^(11/12)). The constant is absolute. No cancellation between different residue pairs is required.

The rate is intentionally conservative; sharpening it alone will not tell whether the striking observed near-half distinct coverage persists. The missing ingredient there is a collision estimate, not a better one-point average.
