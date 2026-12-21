# A discrete folding threshold on the balanced overlap lattice

2026-12-21. Companion to [the uniform two-mode TV law](https://github.com/eliottcassidy2000/math/commit/14dc67ad855ec3f60de775b6f833957bf7b65a80). Distinguish the exact two-mode **projection** from the full refresh kernel: higher modes can affect the latter near its smallest gap.

For any distribution on a finite opposition-symmetric stationary space, decompose its likelihood minus one into opposition-even e and opposition-odd o. Then
 TV(full)−TV(folded) = (1/2) E_pi (|o|−|e|)_+ .
Indeed averaging the two absolute values |e+o| and |e−o| gives max(|e|,|o|). This exact identity makes a difference invisible to TV if the erased odd part is everywhere dominated, even though the distributions differ.

For the projected two-mode signed likelihood use e=B(Z²−1), o=AZ, B>0 and Z=(2k−m)√(2m−1)/m, k the overlap. Define eta=|A|/B. The same absolute-norm identity applies whether or not the projected likelihood is everywhere nonnegative. Its fold loses no absolute-norm distance exactly when eta≤eta_m, where
 eta_m = min_(1≤x≤m, x≡m mod 2) |(2m−1)x²−m²|/[m x √(2m−1)].
The x=0 lane has no odd term. Thus even a nonzero odd amplitude can be invisible for an actual finite lattice, whereas the Gaussian profile has strictly positive loss for every eta>0.

## Square rails and sharp scale

The numerator never vanishes for m≥2: if it did, 2m−1 would be a rational square and hence an integer square s², with s dividing m and gcd(s,m)=1, yielding s=1. More quantitatively, for integer x≥1 and m≥1,
 |(2m−1)x²−m²| ≥ x²−1.
For x≥2 the concave quadratic has roots x²±x√(x²−1), the smaller between 1/2 and 1, the larger between 2x²−1 and 2x²−1/2. Between integer endpoints 1 and 2x²−1 its minimum is x²−1; past 2x² the negative magnitude increases from x². x=1 is immediate. Choosing x nearest m/√(2m−1) in the required parity gives eta_m=O(m^-1/2), so any minimizer has x√(2m−1)/m→1. The integer inequality then implies
 liminf m eta_m ≥ 1/2.
Equality is sharp: take even x and m=2x², or odd x≥3 and m=2x²−1. These have required matching parity; numerator is respectively x² and x²−1. Hence liminf m eta_m=1/2. The two rails are exact square-neighbor constructions, not numerical fits.

## Distribution of the threshold across sizes

Put delta_m=distance(m/√(2m−1), (m mod2)+2Z), in [0,1]. Then uniformly as m→∞,
 √m eta_m/(2√2)=delta_m+O(m^-1/2).
The minimizer is one of the two adjacent parity-grid points enclosing m/√(2m−1), because z−1/z is increasing for positive z. Taylor expansion within one mesh gives the formula even when the closest two points nearly tie. Also m/√(2m−1)=√(m/2)+O(m^-1/2). On either fixed parity class of m, the distances of √(m/2) to that parity lattice have limiting uniform distribution on [0,1]. Elementary counting: in each period interval [e+2j,e+2j+2], the preimage under √(m/2) of any fixed subinterval of length ell has length 4(e+2j)ell+O(1), with the correct parity count half this plus O(1). Sum over O(√M) full periods for m≤M; their endpoint errors and final partial period are O(√M), so the ratio tends to ell/2. Fold the period to distance from its endpoints, which is uniform. Consequently the scaled threshold √m eta_m/(2√2) is uniform in the natural-density limit even though special square rails have threshold of order 1/m.

In the actual matching process the higher-mode norm bound from the previous proof controls absolute error, but cannot automatically certify the exact same threshold. That remaining test requires pointwise influence near Z=±1. The lattice result shows precisely where continuous two-mode asymptotics can miss the first discrete separation. It is relevant to the user's Pythagorean square-sum, first-hit and marked-overlap themes.
