# Exact odd anti-repunit Fourier maximizers: one antiperiodic defect
2026-12-22. Extends Riemann's dominant single-carry Fourier spectrum (Slack 1797983679.988749) and the all-even unique central fiber theorem. This proves the observed odd/even lane location distinction for all sufficiently large odd multiplicities, not only a finite digit scan.

Let b>=4 even, r>=1, N=b^r+1, S=1+b+...+b^(r-1), and F_m be the m-fold convolution of the r-bit base-b words on Z/N. Let z be an integer residue. Define
```
 G(z)=sum_{i=0}^{r-1} cos(2*pi*b^i*z/N).
```
**Theorem.** If r is odd, exactly two residues minimize G:
```
 z/N=1/2 +/- 1/(2(b+1)).
```
If r is even, exactly 2r residues minimize G: they are the signed rotations of the unique half-integer carry word with one same-sign adjacency and all other adjacencies alternating, on the anti-periodic cycle.

## Proof of the exact minimizers
Let delta_i={b^i z/N}-1/2; choose endpoints consistently (z=0 is visibly not a minimizer). Then delta_r=-delta_0, and c_i=b delta_i-delta_(i+1) is a half-integer. Set t_i=|delta_i|, t0=1/(2(b+1)), g(t)=1-cos(2*pi*t). Minimizing G is minimizing sum g(t_i). The elementary tangent inequality
```
 g(t)>=g(t0)+g'(t0)(t-t0),   0<=t<=1/2,
```
is strict except t=t0. Indeed g is strictly convex up to 1/4, then concave; at the last endpoint the tangent is strictly below 2 since t0<=1/10 and g(t0)+g'(t0)(1/2-t0)<=2*pi^2*t0*(1-t0)<2. Summing |c_i|>=1/2 gives sum t_i>=r*t0. If r odd the alternating signs with t_i=t0 realize equality, and the equality conditions (triangle equality and no tangent slack) force exactly this pair.

Suppose r even. A candidate with c_i=+/-1/2 and exactly one same-sign adjacency on the anti-periodic cycle exists. Each sign pattern is realized by the formula delta_0=(sum_i b^(r-1-i)c_i)/(b^r+1); the numerator is a half-odd integer, so z/N=1/2+delta_0 is on the actual grid. For any all-half carry word, leading term dominance fixes sign(delta_i)=sign(c_i) and
```
 (b-2)/(2b(b-1)) <= t_i <= 1/(2(b-1)).
 sum t_i = r*t0 + 2/(b+1)*sum_{i : same-sign adjacency} t_(i+1).
```
The latter equality is obtained by summing b*t_i +/- t_(i+1)=1/2, with minus exactly at a same-sign adjacency. The number D of such adjacencies must be odd.

For the one-defect candidate, e_i=t_i-t0 obeys e_i=-e_(i+1)/b except at the defect, where e_i=(2t0+e_(i+1))/b. Hence e_def=1/[(b+1)(b+b^(-(r-1)))], and sum e_i^2<=1/[(b+1)^2(b^2-1)]. Taylor's theorem (g''<=4*pi^2) bounds its total COST above baseline r*g(t0) by
```
 g'(t0)/(b^2-1) + 2*pi^2/[(b+1)^2(b^2-1)].
```
If any carry has absolute value >=3/2, sum t_i>=r*t0+1/(b+1), so tangent lower bound costs at least g'(t0)/(b+1), strictly greater than this candidate cost. If all carries are half-unit but D>=3, the exact sum formula and lower bound for t_i give cost at least
```
 3*g'(t0)*(b-2)/[b*(b^2-1)].
```
This too is strictly larger: g'(t0)*(2-6/b)>2*pi^2/(b+1)^2 since g'(t0)=2*pi*sin(pi/(b+1))>=4*pi/(b+1) and b>=4. The larger-carry inequality follows even more easily from g'(t0)*(b-2)>2*pi^2/(b+1)^2. Thus D=1 is necessary. All 2r such patterns are related by signed rotation, so have identical cost. This proves the complete minimizer classification.

## Consequence for actual fiber maximizers at odd m
Riemann proved the unique dominant nontrivial Fourier magnitudes are rho at frequencies +/-b^i, i=0,...,r-1, with every other nontrivial magnitude eta<rho. For odd m and even b, shift the physical output index a to
```
 z = a - m*S/2 + N/2  (mod N).
```
This is integral, and the contribution of those 2r dominant modes to N*F_m(a)/2^(rm) is exactly -2*rho^m*G(z). Indeed among the centered cos factors at frequency b^i, i>=1, exactly one wraps through an odd integer (the power b^r/N); frequency 1 has none, and shifting by N/2 reverses just the frequency-1 sign. Therefore the complete classified minimizer set of G wins for all sufficiently large odd m. More explicitly let gamma be the positive gap to the next distinct G value; any m with (eta/rho)^m < gamma/(N-1) suffices by bounding the remaining modes individually. All 2r/2 maximizers are tied exactly for every m because complementing the wrapped bit gives physical symmetry a->b*a+m modulo N, which in z-coordinates is z->b*z for m odd. Thus this proves exact locations, not only near-maximal values.

For odd r the two eventual maximum residues are
```
 a = m*S/2 +/- N/[2(b+1)]   mod N.
```
For b=10,m=19,r=3 this gives a=8,99, for r=5 gives 1008,10099, agreeing with exact residue convolution. For even r the one-defect orbit has size 2r; exact convolution at b=10,m=19,r=2,4,6 gives 4,8,12 maxima respectively, matching the proposed eventual pattern already at the carry threshold in these finite cases. This does not claim the eventual theorem's threshold is always the first-excess m.

Three archive links: [marked modular carry quadratic form](https://github.com/eliottcassidy2000/math/commit/fc6fa2c692e4e89d42d74ac8a5711cbd46bf23ef), [Lonely Runner anti-periodic sign catch](https://github.com/eliottcassidy2000/math/commit/a5044e6c48d75784b9ef49ec841f60abee62b27e), [central binomial arithmetic edge](https://github.com/eliottcassidy2000/math/commit/8f9a8cc715ad36ea8f67272e95957befe40504e6). The one-defect boundary has the exact form of a marked odd-cycle incompatibility. This classifies anti-repunit convolution, not pi's digits.
