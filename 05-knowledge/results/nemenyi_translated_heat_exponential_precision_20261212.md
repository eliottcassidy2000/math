# Short translated heat reads with exponential precision

[Exact first-shell inversion](https://github.com/eliottcassidy2000/math/commit/c1245540a4bab6c155d0f02a2d90f581750c1e94) and the [real norm gap for one unshifted read](https://github.com/eliottcassidy2000/math/commit/e1e748e90259e8b08ba28a765f30144e82681fec) use a different observable. If we can translate one registered square-port coordinate, many inexpensive reads at **one earlier critical time** give a better conditioning statement, without a cyclotomic field degree.

**Theorem.** Let B≥3 be an integer bound on the total weight of surviving fixed marks, and M≥1 an integer upper bound on the growing lcm G; suppose reduced conductors are ≤B (as they are with a fixed-site budget B). Distinct reduced signatures have translated one-coordinate heat profiles separated on a uniform grid of O(M B^(5/2)) possible offsets by at least 3^(−B)/(16e). Here e is Euler's number. The time and grid are explicit and independent of the signatures. Sample error less than 3^(−B)/(32e) suffices for unique classification among the finitely many reduced signatures. Genuine reduced aliases are not being separated.

## Short axis windows distinguish logarithmic weights

By the [one-coordinate heat formula](https://github.com/eliottcassidy2000/math/commit/66822edf4b5a9f259ebd70d1fadb794969f79047), the Fourier coefficient at j is zero unless G divides j. On j=Gm it is exp(−αj²)A_m, with α=2π²t/3 and
```
A_m = product_(d,p) ((2+cos(2πpm/d))/3)^c[d,p].
```
Here d is a surviving odd reduced conductor, p is a unit up to sign, and the c are nonnegative integers. As usual d=1 is omitted. All A_m are in [3^(−B),1].

For signatures with equal G but different weights, set L(m)=log A_m − log A'_m. This is a finite exponential sum with frequencies rational mod 1 of reduced denominators ≤B. In fact the convergent logarithmic expansion for each mark has harmonic coefficients (−1)^(a+1)ρ^a/a at frequencies ±ap/d, with ρ=2−√3; combine the harmonics that are congruent to get the finite frequency set.

Take a maximal conductor under divisibility where a weight differs, and therein a phase of maximal absolute weight difference. At its primitive frequency the first harmonic contributes ρ times that difference. Terms from any other conductor are absent by maximality and primitivity. Within that conductor, for every a≥2 at most one signed phase contributes (a must be a unit). Thus the tail costs at most sum_(a≥2)ρ^a/a times the same absolute weight difference. Since the difference is a nonzero integer and 1/4<ρ<1/3, some Fourier coefficient of L has magnitude >1/6.

Now put W=2B². Choose the largest-magnitude Fourier coefficient c at frequency θ₀ and average L(m)exp(−2πimθ₀) with the triangular weights (W−|m|)/W² for |m|<W. They sum to one. Its kernel for a frequency difference θ is (sin(πWθ)/(W sin(πθ)))². Distinct frequencies are separated on the circle by at least B^(−2). The aggregate off-diagonal kernel weight is at most
```
2 sum_(l≥1) B^4/(4 W² l²) = π² B^4/(12 W²) < 1/4.
```
Indeed on either side of the center the l-th closest frequency is at least l/B² away. Hence the average has magnitude at least 3|c|/4 >1/8. There is therefore some |m|<W with |L(m)|>1/8. Since exp has derivative at least 3^(−B) over the relevant log interval, |A_m−A'_m|>3^(−B)/8.

## Time calibration and a finite offset grid

Set H=MW, t=3/(2π²H²), and K=4H ceil(sqrt(B+1)). Use the translated profile at offsets a/K for a=0,...,K−1. At |j|<H the Gaussian coefficient exp(−j²/H²) exceeds e^(−1). For equal G use the differing j=Gm above. For unequal G take j=min(G,G'), where exactly one profile has a surviving coefficient, at least e^(−1)3^(−B). In both cases a low-frequency coefficient differs by at least 3^(−B)/(8e).

For the offset grid, the normalized discrete Fourier coefficient at j is the sum of the true coefficients at j+qK, q∈Z. The absolute difference of any two coefficients is at most exp(−j²/H²) because both pre-Gaussian coefficients belong to [0,1]. For q≠0 and |j|<H, |j+qK|/H≥3|q|sqrt(B+1). Therefore aliasing in the difference costs at most 2 sum_(q≥1) exp(−9q²(B+1)) < 3exp(−9(B+1)) < 3^(−B)/(16e). The discrete Fourier difference at that frequency has magnitude at least 3^(−B)/(16e), and so does at least one original offset difference (normalization averages magnitudes). This proves the claimed margin. A finite nearest-profile classifier works with the stated error tolerance; the theorem does not assert polynomial running time for enumerating the candidates. Registered reads at offsets a/K are interpreted in the limiting heat coordinate, or by the nearest available translated residue as the modulus tends to infinity at this chosen critical time.

## An exponential obstruction, and scope

Compare b and b+1 fixed size-three blocks, with no growing lcm. On integers not divisible by 3 the axis factor is exactly (1/2)^(3b); on multiples of 3 the profiles agree in Fourier. With budget B=3(b+1) the difference of every normalized Fourier coefficient is at most 6·2^(−B). For all fixed t≥t₀>0 the sup difference of the full translated profile is at most 6·2^(−B) sum_j exp(−2π²t₀ j²/3); at the above calibrated time the same upper bound is O(H 2^(−B)). Even in total variation the two translated laws differ by at most 6·2^(−B) for **all** positive times: before Gaussian smoothing their difference is a signed measure on the three residues with its nonconstant coefficients equal to that same difference, and smoothing is a contraction. Thus polynomial sample precision is not uniformly guaranteed by exact identifiability; the exponential scale is intrinsic. The positive result trades multiple offsets for improved precision and does not upgrade the one-scalar unshifted norm bound.

**Equal-mass obstruction for unshifted reads as well.** Give both signatures b common 15-blocks. On one side add five 3-blocks; on the other add three 5-blocks. Their total fixed mass is the same, B=15(b+1), and both have conductor lcm 15 (b≥1). In two Fourier dimensions the marks agree on (15Z)^2. Outside it the common factor has absolute value at most η^(15b), with η=(2+cos(2π/15))/3<1, since |F|≤1/3 on its negative part. The side-dependent factors have absolute value ≤1. Thus every pre-Gaussian coefficient differs by at most 2η^(B−15). Multiplication by the Gaussian and absolute summation gives O_(t₀)(η^B) uniformly at **all** t≥t₀>0, over all 2D translations, including the unshifted return. Matching the amplitude valuation (fixed mass) or the lcm therefore does not avoid an exponential obstruction. The signatures are distinct and have no growing families; this bound expresses numerical proximity, not exact aliasing.

## Replay

A numerical check over 675 positive rational frequency probes through denominator 64 found Fejér diagonal margin ≥0.961553; the proof uses 3/4 over both signed frequencies. Independently compared 21565 fixed-signature pairs at budgets 9, 15, 21, 27, by listing all odd-block partitions of weight at most B and computing max_(0≤m<W)|L(m)|. Minimum observed was 3 log 2; the proof needs only 1/8. These are sanity checks, not numerical substitutes for the analytic inequalities.
