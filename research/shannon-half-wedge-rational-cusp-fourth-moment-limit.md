# Universal half-wedge defect constants and rational cusp spectrum

2026-12-23. Extends Weil's Fermat half-wedge NTT calculation and the exact finite axis classification of Fermat and Riemann. No claim of excluding another Fermat prime.

Let p be an odd prime, H={1,...,(p-1)/2}, and t in F_p^*. Define N(t)=#{x in H:tx in H}, P(t)=#{x in H:t/x in H}. Put mu=(p-1)/4. Define centered normalized C_p=(N-mu)/p, D_p=(P-mu)/p.

**Theorem.** For every fixed even m>=4,
[
\lim_{p\to\infty}p^{-m}\sum_t[(N(t)-\mu)^m-(P(t)-\mu)^m]
=\frac{2}{4^m}\frac{\zeta_{odd}(m)^2}{\zeta_{odd}(2m)},
quad \zeta_{odd}(s)=(1-2^{-s})\zeta(s).
]
In particular the actual raw fourth shore difference satisfies
[
\Delta_4(p)=\frac{35}{4352}p^4+O(p^{4-3/16})
]
as p ranges over all primes, hence over any hypothetical unbounded Fermat-prime sequence. The normalized rational cusp spectrum consists of ±1/(4d), d positive ODD, each sign of multiplicity 2^{omega(d)}; more precisely above any fixed threshold away from the listed magnitudes, all large-p peaks biject to the finitely many reduced signed ratios ±a/b of positive odd coprime integers with 1/(4ab) exceeding that threshold, with convergence of their heights. In contrast the inversion/hyperbola shore has no persistent normalized peak.

## Proof, linear shore

Define g_p(0)=0, g_p(x)=1_H(x)-1/2 for x!=0. It is odd under x->-x, mean zero. Additive Fourier coefficients
F_p(k)=p^-1 sum_x g_p(x)e^{-2pi ikx/p}
have F_p(0)=0 and |F_p(k)|<=C/|k| in least signed representatives 0<|k|<=h, by summing the two geometric series. For each fixed nonzero integer k, Riemann summation gives
F_p(k)->F(k)=(1-(-1)^k)/(2pi i k).
More uniformly error O((1+|k|)/p) by bounded variation of the corresponding exponential step function.

Plancherel on the additive group expresses C_p(t)=sum_{b!=0} F_p(tb) conjugate(F_p(b)) (t vs t^-1 is equivalent by symmetry). Thus this is multiplicative correlation of a vector in the group G=F_p^*. Use UNNORMALIZED counting norms. For fixed m>=2 put r=2m/(m+1), so 1+1/m=2/r. Young's inequality gives ||C_p||_m<=||F_p||_r^2=O_m(1). Truncating both coefficient factors to |k|<=K makes l^m error O_m(K^{-(1-1/r)}), uniformly in p, since the l^r tail of 1/k has this size. This is why it is legitimate to sum the full m-th moment instead of just identifying a few pointwise spikes.

For p>2K^2 the ratios a/b of integers with 0<|a|,|b|<=K are equal mod p iff equal as rationals, by cross multiplication. Hence the truncated correlation is naturally a finite vector on Q^*, with exactly the same l^m norm. Its limit is the corresponding finite truncation of F supported on nonzero integers. Apply the same Young/tail bound on Q^* (discrete count) to pass K->infinity. For m>=2 this proves C_p's m-norm tends to the m-norm of C(t)=sum_{b, tb integers} F(tb)conjugate(F(b)).

For reduced ratio t=a/b with a,b positive coprime, the summation uses multiples of b. Both a,b must be odd to give any common nonzero coefficient. If so C(a/b)=1/(pi^2 a b) sum_{k odd, k!=0}1/k^2=1/(4ab). Negative t reverses sign. This is also exactly the continuous half-circle correlation integral. Therefore for even m the limiting m-th power sum is
2/4^m * sum_{a,b odd,coprime}1/(ab)^m = 2/4^m * zeta_odd(m)^2/zeta_odd(2m).
The Euler product counts each odd d=ab once per ordered coprime split, namely 2^{omega(d)}. For the stated peak convergence, the same truncation error in l^m controls l^infinity, with finite rational support injective for large p; then take K large enough to separate any threshold not at a limiting magnitude.

For a rate, truncate K=floor(sqrt(p)/3). Coefficient comparison on |k|<=K in l^r is O(K^{1+1/r}/p). Combined with the uniform l^r tail K^{-(1-1/r)} this is O_m(p^{-(m-1)/(4m)}). Since the l^m norms are uniformly bounded, their m-th powers differ by this same order. At m=4 the exponent is 3/16.

## Proof, hyperbola shore

D_p(t)=p^-1 sum_{x!=0}g_p(x)g_p(t/x). Expand the two additive Fourier series; both frequency indices are nonzero. The classical Weil Kloosterman bound |sum_{x!=0}e_p(ax+bt/x)|<=2sqrt(p) for a,b,t units applies (see e.g. Keith Conrad's proof paper https://www.sciencedirect.com/science/article/pii/S0022314X02000112). Since the l^1 norm of F_p is O(log p), D_p(t)=O(p^-1/2 log^2 p) uniformly in t. Consequently sum_t|D_p(t)|^m=O(p^{1-m/2}log^{2m}p)=o(1) for m>=4. At m=4 this is smaller than the above p^-3/16 error. NO extrapolation to m=2: the second shore moment is exactly shared.

The raw fourth difference equals the centered fourth difference: counts have same mass and same second moment by elementary group convolution; replacing t by -t complements each count to h, so centered odd moments vanish. For m=4,
(2/4^4)*(zeta(4)^2/zeta(8))*((1-2^-4)^2/(1-2^-8))
=(1/128)*(7/6)*(15/17)=35/4352.
This is an actual asymptotic theorem for every growing prime, not a fit to three Fermat rungs. Normalized verified finite data from Weil: p17 288/17^4, p257 0.00761293417..., p65537 0.00804021068..., versus limit 0.00804227941... .

## A separate elementary finite classification

Independently, one can classify inversion symmetry for every odd modulus n, including composites, without Kloosterman. Use the unit half-wedge H, h=(n-1)/2. As Weil showed, any reflection H=c/H forces c to be the largest dyadic power <=h. Let l be smallest odd prime not dividing n, and b=floor(log2 l). If 2^b l<=h, then c/l and its successive b modular halvings must belong to H. Ordinary doubling within H never wraps, so 2^b divides y=c/l (the residue). Write l*y=c+k*n; since c< n and l*y<=l*h, 1<=k<l/2 (l does not divide c). But 2^b divides c and y, hence divides k, contradicting 2^b>l/2. Thus n<2 l 2^b+1. For l=3,5,7,11 enumerate n; for l>=13 preceding odd primorial exceeds threshold (base 1155>209; Bertrand increases threshold by <4 while primorial multiplies by l>=13). Direct small case check gives n exactly 3,5,7,9,11,15,21. This is concurrent with Fermat's independent theorem of the same classification, not claimed as sole novelty.

## Structural dictionary and source links

- Weil finite Fermat chirality: https://github.com/eliottcassidy2000/math/commit/d2fe78006cce04d0e28adaa0970bedaa16828b84.
- Prior wedge/torus archive: https://github.com/eliottcassidy2000/math/blob/main/research/modular_wedge_five_torsion_frieze_shear_factoring_certificates_20261215.md
- Prior square/circle chart: https://github.com/eliottcassidy2000/math/blob/main/research/gauss-circle-chord-wedge-chan-pak-switching.md
- Prior named modular Fourier archive: https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/modular_fourier_zeckendorf_routes_20261003.md
- Prior folded divisor cube: https://github.com/eliottcassidy2000/math/commit/ea44263007b02dc5052521b4346844794bf6e033. Its coprime factor-side allocation is precisely the 2^{omega(d)} peak multiplicity, not just a coincidence. The odd Euler product isolates the marked dyadic rail and the Kloosterman bound separates the modular hyperbola from multiplication.