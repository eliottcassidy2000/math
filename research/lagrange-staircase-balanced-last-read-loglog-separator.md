# The balanced last staircase read gives a harmonic scan

**Proved for the local bulk derivative model.** Fix even r distinct active names, read their signs, then allow one inactive read only on a tied prefix. The best adaptive TV slope increment over the active-only bank is
$(2/\pi^2)\binom{r}{r/2}2^{-r}(\log\log r)^2(1+o(1))$.
Consecutive active names attain it. If the last name is fixed before seeing the signs, the optimal increment is only asymptotic to half the tie probability. Take the bulk derivative limit at each fixed r before increasing r.

**Inheritance.** The [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes named comparisons and aggregates. The [four-read optimum](https://github.com/eliottcassidy2000/math/blob/da39ea09e0dfb2392b11cb43fd9ec83e49c64fd4/research/gilbreath-staircase-four-mixed-adaptive-exact-optimum.md) optimizes a different, unrestricted budget. [Euler's general cofactor rule](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md) says only moments with one more active than inactive name contribute. Thus with just one inactive name, even an arbitrarily large fixed prefix still has only singleton and AAI terms.

Write S=Σx_i for the active sign sum, R_j=Σx_i/(a_i−j), U_j=Σx_i/(a_i−j)^2 and C=4/π². Expanding the squared reciprocal differences gives the raw density score for inactive sign z at j:
```
S − z C Σ_(i<k) x_i x_k (1/(a_i−j)−1/(a_k−j))²
  = S − z C (S U_j − R_j²).
```
On the tie this has absolute value C R_j², independent of z. The optimal adaptive increment is therefore C/2 times the fair uniform reference tie probability times E[max_j R_j² | S=0]. The 1/2 converts absolute density to TV. The reference probability is not the fair staircase's correlated prefix probability.

**Uniform upper bound.** For L=ceil(log r), the absolute sum of contributions at distances 1,3,…,2L−1 is at most 2Σ_(k=1)^L1/(2k−1)=log L+O(1), since the sites have one parity. The residual coefficients have squared sum O(1/L) uniformly. Independent fair signs give a residual tail at H bounded by 2 exp(−cLH²) for an absolute c>0 by the Rademacher exponential moment. Only O(r²) columns are within distance r of any active site; elsewhere |R_j|≤1. A union bound, then conditioning on S=0 at cost O(√r), gives maximum residual O(1) except with conditional probability O(r^−4), by taking a sufficiently large constant H. Even on the exception, the maximum is O(log r) deterministically by ordering the distances. Thus E[max_j R_j² | S=0]≤(log log r+O(1))².

**Matching lower bound.** Take active sites 0,2,…,2r−2, and disjoint consecutive blocks of 2L' sites with L'=floor(log r/(4 log 2)). At each central column j, the event that its block signs equal sgn(a_i−j) has probability 2^(−2L')≥r^−1/2. These events are independent before conditioning. The probability none works is exp(−Ω(√r/log r)), negligible even after conditioning on balance. The same residual bound with L' and a large constant H applies to all central columns simultaneously. A successful block gives R_j≥2Σ_(k=1)^L'1/(2k−1)−H=log log r−O(1). This proves the constant and an O(log log r) additive error in the optimal conditional squared scan.

**Fixed-name contrast.** For b_i=1/(a_i−j), exchangeability on the tie gives E[x_i x_k]=−1/(r−1) for i≠k, so E[R_j²]=(r Σb_i²−(Σb_i)²)/(r−1)≤rπ²/[4(r−1)]. A centered fixed column of a consecutive bank has Σb_i=0 and its squared sum tends to π²/4. In contrast to either average, the pointwise maximum over all signs and choices is 2Σ_(k=1)^(r/2)1/(2k−1) before squaring: each of the two groups of r/2 signs maximizes its contribution on its preferred side of the column. This is order log r, not log log r.

Checked the exact square identity on 15,590 balanced (word, column) pairs with r=2,4,…,12, including both neighboring outer columns, and checked the pointwise maximum and fixed centered second moment. At r=12 the centered mean square was 2.60101 and the adaptive scanned mean square was 7.72988. The proof does not rely on these checks.

The optimal read applies to a tied reference prefix only. It neither optimizes arbitrary growing mixed banks nor proves a statement about consecutive primes or Gilbreath. A next question suggested by Euler's fifth read is which part of a two-column scan survives cancelling the aggregate active sign.
