# All sizes: the optimal two-pair separation has a 1/(6n²) correction

The [ten-site exact bank](https://github.com/eliottcassidy2000/math/blob/e5a28994492fc82104716ddd233a9bb0cd6192ea/research/two-hidden-pairs-ten-sites-optimal-mixed-parity-bank.md) and [Euler's excluded-layer Fourier proof](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md) suggest keeping the moments rather than following individual size layers. For n named sites, exactly two disjoint hidden pairs, and fixed union-of-blocks queries, the optimal relative Hamming distance is

    alpha_n = 1/4 + 1/(6n²) + O(n^−3).

In particular balanced cuts are not the asymptotic answer at second order. A bank on just the two adjacent allowed imbalances around sqrt(n) achieves the expansion. This is for the optimum over arbitrary finite banks (equivalently the rational distribution optimum), not an assertion of exact finite-n optimal cut sizes.

## Three second-order bottlenecks

Average a cut distribution over permutations of labels. This cannot lower its minimum separation, and it leaves only the distribution of S, the absolute signed imbalance of the cut. Write m_j for the expected product of j distinct signs, with j even. The same three types as before, in order partner swap, shared edge and touching other edges, shared edge and disjoint other edges, have separation probabilities
```
 A=(1−2m2+m4)/4,
 B=(1−m4)/4,
 C=(1+m2−m4−m6)/4.
```
Indeed the event that a cut spares a matching is the product of its two factors (1+x_i x_j)/2. For the intersection of two spare-events all signs must agree inside each component of the union of the matchings. Expanding over the components of sizes 4; 3,2; or 2,2,2 gives intersection probabilities (1+6m2+m4)/8, (1+4m2+3m4)/8, and (1+3m2+3m4+m6)/8. Taking symmetric differences yields the stated formulas.

## Upper bound

A fair independent cut obtains minimum 1/4, so restrict attention to distributions for which A,B,C≥1/4. For single-cut imbalance S, the ordered j-fold moment numerator K_j obeys K_0=1, K_1=S, K_(j+1)=S K_j−j(n−j+1)K_(j−1), by expanding S K_j and separating repeated indices. Divide by n(n−1)...(n−j+1). In particular m4≥−O(n^−2) and m6≥−O(n^−3), uniformly over distributions: scale S by sqrt(n), so the numerator divided by n^(j/2) is a monic even polynomial with uniformly bounded lower coefficients, hence uniformly bounded below. From A,B,C≥1/4 we get
```
 m4 + m6 ≤ m2 ≤ m4/2 ≤ 0.
```
Consequently E[S²]=n+n(n−1)m2=n+O(1). The exact fourth moment is
```
 m4=(E[S^4]−(6n−8)E[S²]+3n(n−2))/(n(n−1)(n−2)(n−3)).
```
Jensen gives E[S^4]≥(E[S²])², hence m4≥−2/n²+O(n^−3) in the sense of a one-sided bound. The weighted comparison (A+2C)/3 is 1/4−m4/12−m6/6. This is at most 1/4+1/(6n²)+O(n^−3).

## Matching construction

Use cut sizes whose absolute imbalances are the two consecutive allowed values bracketing the square root of μ=n−4(n−1)/(3n). Choose rational weights so that E[S²]=μ. The support has S=sqrt(n)+O(1) and Var(S²)=O(n), so m2=−4/(3n²), m4=−2/n²+O(n^−3), m6=O(n^−3). Substituting gives A,C=1/4+1/(6n²)+O(n^−3); B is larger by 1/(3n²)+O(n^−3). All other types have disjoint edge sets and their union is a forest with four edges, so under independently fair signs their spare-event intersection has probability 1/16 and their separation probability is 3/8. Uniform cuts of the two indicated sizes converge on every fixed set of up to eight signs to fair independent signs, by the elementary hypergeometric formula. Thus those comparisons do not bind for large n. Clear denominators to implement the distribution as a fixed bank.

The shape change is caused by one constraint on the second moment and another on the fourth: the book has to keep the second moment at the fair value up to O(1), yet place the imbalance in a narrow shell rather than reproduce the fair fourth moment. The sixth-set register controls the error term.
