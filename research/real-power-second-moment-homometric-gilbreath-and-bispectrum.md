# Exact second-moment aliases for Gilbreath, and one bispectrum repair

[Wang's real-power discrepancy preprint](https://arxiv.org/abs/2612.20263) controls exponential-sum second moments. The [rotating-arc calculation](https://github.com/eliottcassidy2000/math/blob/4337b37e783f0991510cdc67fcaa931bee82ae1f/research/real-power-random-arc-second-moment.md) isolates the count of pair distances retained by those moments. Here is a sharp obstruction to using such magnitude data for a named absolute-difference apex, even when the input points are in increasing order and all tail labels are prime. A third-order mark then repairs the corresponding finite Fourier ambiguity.

Take the classical six-point homometric sets
```
A={0,1,4,10,12,17},   B={0,1,8,11,13,17}.
```
Their lists of positive pair differences are both 1,2,3,4,5,6,7,8,9,10,11,12,13,16,17, each occurring once. Consequently the tail polynomials have identical power spectra at every real frequency, and all their convolution powers have identical power spectra too. Translating and applying the same dilation preserves this equality. The ordered tails 3+2A and 3+2B start with the same 3,5 and have the same endpoint 37. Prepending the same 2, the iterated absolute-difference apices are **1 and 3**, respectively.

The dilation 41+60A and 41+60B gives two tails consisting entirely of primes:
```
41,101,281,641,761,1061
41,101,521,701,821,1061.
```
Their spectra still agree at every frequency, yet prepending 2 gives different apices, 39 and 99. These are prime subsequences, not lists of consecutive primes. The common anchor is kept separately: including the unique even 2 in the measured pair histogram would supply additional marked data. The first example is synthetic and the second refutes no conjecture about consecutive primes.

## A thin third-order repair at prime modulus

For a nonempty proper subset S of Z/l with l prime, every Fourier coefficient of its indicator is nonzero. For nonzero h, vanishing would make the integer coefficient polynomial of degree ≤l−1 a multiple of 1+X+...+X^(l−1). Its coefficients would then all be equal, contrary to a proper nonempty set. The zero-frequency sum is already positive.

Given the full magnitudes, keep the one row of bispectrum values
```
B(h,1) = hat(S)(h) * hat(S)(1) * conjugate(hat(S)(h+1)).
```
Two subsets with matching magnitudes and this row have unit Fourier ratios r(h), and equality of the row forces r(h+1)=r(h)r(1). With r(0)=1 and cyclic indexing, r(1) is an l-th root of unity. The ratios therefore describe exactly one common translation. In other words, the full two-variable third-order table is not needed: the row with one fixed nonzero frequency already fixes every relative phase. Such bispectra are Fourier reads of the signed third-order difference table.

For prime l>34, the two small sets are not translates on the cycle: the complement gap beyond 17 is the unique largest circular gap, and anchoring immediately after it puts both starts at 0. Thus the one bispectrum row necessarily distinguishes them. This is a finite marked read, not a claim that Wang's estimates provide that phase data for consecutive primes.
