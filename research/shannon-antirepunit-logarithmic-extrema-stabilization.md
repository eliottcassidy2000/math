# Logarithmic-fold stabilization of all anti-repunit extrema

The recent [all-parity extremum theorem](https://github.com/eliottcassidy2000/math/commit/dd9870d7bc5d2d5ff28893178436aa5c96f2bb6b), [all-radix frustrated seam](https://github.com/eliottcassidy2000/math/commit/c81030aafee46a02633579728639eb83e7ec1867) and [exact second spectral shell](https://github.com/eliottcassidy2000/math/commit/519ee3bf1a149a7636427769921ec8450f1ae154) identify eventual extrema. Their simple residual estimate pays for all N=B^r+1 frequencies equally, leading to O_B(r) sufficient folds. Retaining the integer carry mass yields O_B(log(r+1)) sufficient folds, simultaneously for both extrema and all parities. No search over N residues is required.

## Uniform leading gaps

Write delta=1/[2(B+1)], C=2pi sin(pi/(B+1)), alpha=(B-2)/[2B(B-1)]. The leading homogeneous cosine sum G(y)=sum_i cos(2pi B^i y) has unique maximum at 0, with gap >=g_B=1-cos(2pi/(B+1)): if every centered coordinate has magnitude <1/(B+1), all integer carries vanish, hence y=0.

For the affine runner z_(i+1)=Bz_i+1/2 mod1, z_r=-z_0, the proof of the frustrated seam gives a gap uniform in r, not just existence of a positive gap on each finite grid. At odd r, the cost above the perfectly alternating baseline for any rival is at least
d_odd=C/(B+1)*min(1,4alpha).
Indeed either one half-integer carry has magnitude >=3/2 or there are at least two same-sign adjacencies. At even r, every rival outside the one-defect orbit has either a large carry or at least three same-sign adjacencies; its cost above baseline is >=C/(B+1)*min(1,6alpha). The candidate's cost is <=C/(B+1)*[1/(B+1)+pi/(2(B²-1))] by the exact geometric error sum in that proof. Consequently
```
d_even = C/(B+1)*(min(1,6alpha)-1/(B+1)-pi/(2(B^2-1))) > 0.
Delta_B=min(1,g_B,d_odd,d_even)>0.
```
Positivity holds for all B>=3; at B=3 the inner difference is .5-.25-pi/16>0. The earlier tangent inequality at B=3 also holds by its exact endpoint test at delta=1/8. Thus these gaps apply to all the maximum/minimum parity translations.

## Sum by carry mass, not by the number of residues

For frequency j, let x_i=center(jB^i/N), and c_i=B x_i-x_(i+1) in Z with x_r=-x_0. The map j->c is injective (invertible antiperiodic linear recurrence). Let s=sum c_i² and
```
E=(B^r-1)/[(B²-1)(B^r+1)],
a_B=pi²/[2(B+1)²],
kappa=pi²(1-1/B)-9log(2),
lambda=a_B-3log(2)/(B²-1).
```
Both kappa,lambda>0 for B>=3. The dominant nonzero modes correspond exactly to s=1, modulus rho, with -log rho<=9log(2) E. For s=2, the two-response correlation magnitude < E/B yields log(|mu_hat|/rho)<=-kappa E. There are at most 2r(r-1) such banks. For s>=3, ||c||²<=(B+1)²||x||² and -log|cos(pi x)|>=pi²x²/2 give
```
log(|mu_hat|/rho) <= -a_B s+9log(2)E <= -lambda s.
```
Zero Fourier coefficients contribute no tail.

For m folds, write x=exp(-lambda m). Sum all residual modes of carry mass >=3 using the elementary product theta bank:
```
sum_(s>=3)(|mu_hat|/rho)^m <= (sum_(j in Z) x^(j²))^r-1
                           <= exp(4rx)-1 <= 8rx
```
when x<=1/2 and 4rx<=1. Crucially, this bound depends only on r, not on N=B^r+1. It deliberately overcounts unit and two-unit vectors, harmless for the upper estimate.

Therefore a sufficient simultaneous extremum stabilization condition is
```
m > max{ log(16r/Delta_B)/lambda,
         (B+1)^2/kappa * log(4r²/Delta_B) }.
```
Indeed the theta residual is <Delta_B/2 and the s=2 residual is <Delta_B/2 (E>=1/(B+1)^2). The normalized dominant score gap is at least Delta_B; in the full Fourier inversion the difference between two tail values is at most twice this residual times rho^m. The leading difference is twice the leading score gap times rho^m, so it strictly wins. The candidate positions are tied EXACTLY by affine digit rotation and reflection, as proved in the parity-location theorem.

This is O_B(log(r+1)) rather than O_B(r), uniformly all radices B>=3, both lane parities and both fold parities. It is a sufficient upper bound, not a proof of stabilization at the first carry excess. The independent 32 full BigInt replays at B=3..6,r=1..4,m=101 or 102 agree with every predicted extremum set.

Three archive links: [even-run tournament Fourier tail](https://github.com/eliottcassidy2000/math/commit/9bcd0afdf6e62f388f080fef04dce5a36e23f2b2) uses weighted counts of higher path sectors instead of counting every orientation; [detuned parity crossover](https://github.com/eliottcassidy2000/math/commit/d6c0057f9bdfff87d1f2cd7e8aa2aefd6e369ba7) extracts the dominant signed harmonic before bounding the rest; [July density-floor theta-sum warning](https://github.com/eliottcassidy2000/math/commit/14e6224868a8c42101f634ca6bf56cce090ad4ae) records the danger of assuming short shells dominate combinatorially. Here the integer-carry Gaussian majorant is an explicit all-shell proof rather than such an assumption. This establishes an anti-repunit convolution threshold, not a pi tail approximation.
