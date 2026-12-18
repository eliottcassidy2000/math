# Exact present and missing twin marks on the antiperiodic wheel

Let m=b^L+1, with b≥3 and 1≤R≤b−1. Take a length-2RL upper word using only digits 0 and 1, with exactly h ones. This is a complete-power-scale analogue of the [two-block repunit complement](https://github.com/eliottcassidy2000/abstract-structures/commit/290920d6a17c483d9b9136aedc2b5b0e6c239bff), but the test is equality of two column counts, not complementarity.

## Exact enumeration for every histogram

Partition the positions by their index mod 2L. Put x_j=# ones in the R copies of position j, and y_j=# ones in the R copies of j+L, for 0≤j<L. The upper block U is congruent to sum b^j(x_j−y_j) modulo m. Its absolute value is bounded by R(b^L−1)/(b−1)<m. Thus U≡0 iff this signed sum is zero as an integer. Reducing successively at the lowest digit, |x_j−y_j|≤R<b forces every x_j=y_j; no signed carry can fake a match.

The exact number of marked words is
```
[z^h] (sum_(i=0)^R binom(R,i)^2 z^(2i))^L.
```
In particular **every odd h misses the marked residue**. For even b, m is coprime to b−1 and this is not explained by the forced digit-sum coset. At central even weight h=RL, as L tends to infinity with R fixed, its probability under the fixed histogram is
```
(1+o(1)) sqrt(2(2R−1)/R) · (binom(2R,R)/4^R)^L.
```
To see this, each column-pair contributes a hypergeometric count i with weights binom(R,i)^2/binom(2R,R), mean R/2 and variance R^2/[4(2R−1)]. The lattice local central limit theorem at the center for L independent columns and Stirling for binom(2RL,RL) give the formula. For even b≥4 the ratio to the uniform marked probability 1/m grows exponentially: Cauchy gives binom(2R,R)/4^R≥1/(R+1), strict for R≥2; for R=1 the factor is 1/2.

## The same zero test is available with a fixed twin suffix

For base b divisible by 6, set t=L+2 and suffix S=6m−1. Take n=b^t U+S. Then n≡5 mod 6 and S+2<b^t, so the +2 operation leaves the upper word unchanged of necessity. Also m divides n+1 exactly when m divides U. Thus the even/odd histogram contrast survives on actual twin-candidate integers with both the +2 carry and the mod-6 wheel correct. The modulus m need not be prime, and neither marked integer n nor n+2 is certified prime. This is a precise integer obstruction for power-sized moduli, not a twin-prime estimate.

Compare the [antiperiodic Fourier and total-variation bound](https://github.com/eliottcassidy2000/math/commit/846a4ccd4bf7408f5fad1d007b92b21b4ba364f9), which lets R grow and uses no exact residue formula; compare also [three-block Mersenne central mixing](https://github.com/eliottcassidy2000/math/commit/fdcd18ba523eaf96c59b147b6d93878e8e44812d), where a different carry geometry removes the two-block zero defect.
