# Shared Berggren cutoffs depend on the regulator ratio, not the shell angles

The [joint shell-angle law](https://github.com/eliottcassidy2000/math/blob/364a232d10585b5cead3b6616528958cebad8e21/research/gauss-berggren-twist-shell-joint-independence.md) compares twists at the same shell index. Their unpaid parity windows at the same logarithmic cutoff have a different constraint. Let R_i be the generator canonical height of each of two soluble rank-one twists, and put α=sqrt(R_1/R_2). The [odd witness index law](https://github.com/eliottcassidy2000/math/blob/7445f0347c999ce053d139fe5a8557b1d6c61379/research/berggren-fixed-twist-exact-height-count-odd-witness-coset.md) indexes shells by positive odd k.

For any fixed log lag h, if α is irrational then the integrated mixed parity overlap through log cutoff T is **o(sqrt(T))**. If α is badly approximable it is **O(log(2+T))**. If α is rational with even reduced numerator or denominator, only finitely many overlaps can occur. This is for the integral of the product of the two nonnegative unpaid-parity counts. No irrationality claim for a named regulator ratio is made.

By the [uniform height comparison](https://github.com/eliottcassidy2000/math/blob/033f845f150fbcc08ed90326aca29e1030700b5c/research/berggren-twist-rank-witness-exact-canonical-height.md), each genuine parent's log numerator differs from k²R_i/2 by a bounded amount. A shell has at most two waiting windows by the [rank-one window law](https://github.com/eliottcassidy2000/math/blob/bb420dd3883a26980b45afa4dc0a3534292624/research/berggren-rank-one-full-parity-delay-autocorrelation.md), each of length at most log 2. An overlap therefore requires
```
 |R_1 k² − R_2 l²| ≤ C_h,   hence |α k−l| ≤ C'_h/k.
```
Only k=O(sqrt(T)) contribute. For irrational α the fractional parts of αk along the odd indices are equidistributed, by summing geometric series for each circle frequency. After discarding any fixed finite prefix, the shrinking target is inside an arbitrarily small fixed neighborhood of an integer; therefore its upper density is zero. Each eligible shell pair contributes only O(1), giving the little-o bound.

For badly approximable α the fractional parts of candidates with K≤k<2K are separated by at least c/K on the circle, for some c>0. The target has length O(1/K), so there are only O(1) candidates in each dyadic range. If α=A/B is rational in lowest terms, all sufficiently late solutions must satisfy Ak=Bl exactly, by integer divisibility. That is impossible for two odd indices if A or B is even. With both odd, the potential resonant family is k=Bj,l=Aj with j odd. The argument does not assert that their actual windows meet.

Galois-character independence governs the angles of synchronized clocks, while the regulator ratio governs whether the separated shells can even meet on the same horizontal scale.
