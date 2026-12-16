# A power-sparsity bound for the range of an individual Collatz orbit

Let T be the positive shortcut Collatz map and V be the range of one non-eventually-periodic orbit. Put alpha=log(2)/log(3), H=H₂(alpha)=0.9499555... (binary entropy). Uniformly over such orbits, as M tends to infinity,
```
#(V ∩ [1,M]) = O(M^H / sqrt(log M)).
```
This is a single-orbit range bound, not a bound on the set of all divergent *starting values*. It does not exclude a divergent orbit. The ingredients are the classical [Terras parity cylinders and coefficient stopping-time framework](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/htmlo/node4-an.shtml), [Sparre Andersen's fluctuation identity](https://journals.msp.org/mscand/article/view/2916), and an injective first-hit argument on the actual marked orbit.

## Fixed-time injection into a smaller height range

Let k=floor(log₂ M), M large, and F(M)=#(V∩[1,M]). In a length-j shortcut word with o odd updates the additive carry is at most (3/2)^o−1: moving the odds last makes each term in the affine expansion as large as possible. For fixed time k, call a start good if its final multiplier is at most 1/2. Its additive carry is O((3/2)^(alpha k))=o(M), so it is sent into V∩[1,3M/4], and now T^k is injective on V because the orbit never repeats. A bad word has final odd count at least alpha k−O(1). Such words are at most O(2^(kH)/sqrt(k)): Stirling's estimate bounds the first relevant binomial term and subsequent terms decrease geometrically since alpha>1/2. Every length-k word occupies one residue modulo 2^k, containing at most two starts <=M. Hence
```
F(M) <= F(3M/4) + O(M^H / sqrt(log M)).
```
Iterating the geometric scales proves the range bound. For example, sum the scales down to sqrt(M) by a geometric series, and bound the final smaller term trivially or continue a fixed number of scale bands. Constants are uniform in the starting orbit.

## A separate first-crossing estimate

The exceptional word count improves by one factor of k if we ask every prefix to stay above the multiplier barrier. Under uniform words take independent increments +ln(3/2) and −ln2; denote their sums S_j. No positive-length partial sum is zero. Prepend two odd steps: 2 ln(3/2)>ln2, so words with all S_j>−ln2 inject into strictly positive words of length k+2. Put rho=2^(H−1). As above P(S_j>0)=O(rho^j/sqrt(j)). Sparre Andersen's positive-prefix probability generating function is exp(sum_(j>=1) P(S_j>0) z^j/j). At z scaled by 1/rho the exponent coefficients are O((j+1)^(-3/2)). This decay is preserved by exponentiation: convolution of b_j=(j+1)^(-3/2) with itself is bounded by C b_j (split at j/2), and the exponential divides the convolution powers by factorials. Thus the probability of avoiding the earlier barrier is O(rho^k/k^(3/2)), giving O(M^H/(log M)^(3/2)) exceptional starts. The issue in turning that into a range bound with the same logarithmic power is exactly the variable-time collisions. No such sharper range bound is claimed here.

## Consequences of the rigorous range bound

Even without the logarithmic saving, the power bound implies sum_(x∈V)1/x is uniformly finite by dyadic summation. Compare [the once-counted reciprocal-sum approach](https://hexagonmath.org/pdf/2611.00033) for a distinct route to related finiteness. The plus normalized mass P_j=2^j n_j/3^o_j therefore increases to a finite L, with n<=L<=C n, because its odd relative factor is 1+1/(3n_j). Write r_j=2^j/3^o_j. On odd steps P gains r_j/3; hence sum_odd r_j=3(L−n), and as the next odd step dominates its preceding even string, r_j→0. Telescoping the reciprocal multiplier gives
```
sum_(j>=0) r_j = 4(L−n)−1.
```
This is the +1 counterpart to [the exact minus-rail budget](https://github.com/eliottcassidy2000/math/blob/a1e75e57bc9dec5f9ed784288138c378388edfd8/research/collatz-minus-rail-exact-reciprocal-multiplier-budget.md), now for nonperiodic plus trajectories.

Finally if X_j=o_j−alpha j <= beta log₃ j at a time j<=J, then n_j<=L J^beta. The power-sparsity estimate bounds the number of such times by O_n(J^(beta H)), hence gives density zero for any 0<=beta<1/H=1.05268..., superseding the [8/9 logarithmic guard](https://github.com/eliottcassidy2000/math/blob/da8a79e86c792d9ae38a858b734e7b82d7d1980c/research/collatz-nonperiodic-plus-rail-logarithmic-surplus-frequency.md). Distinctness of the actual image heights, not a stochastic assumption about an individual orbit, is the essential extra step.
