# Square-summable depth biases cannot remove the nested-menu oscillation

The [attaining construction](https://github.com/eliottcassidy2000/math/blob/980cd700235dfb8c8df4824faa200d7b17848370/research/riemann-gilbreath-optimal-nested-deadlines-attainment.md) uses longest-first splitting with depth biases proportional to j^(-1/2). There is a complementary obstruction: **every square-summable depth-bias sequence still has a nonconvergent competitive ratio**, even if infinitely many splits are strictly nonmidpoint. This claim is about depth-dependent splits, not arbitrary adaptive splits.

Fix 0<=d_j<1/2 with sum d_j²<infinity, and split at depth j with fractions 1/2±d_j. Let h=log 2, X_j be the independent size-biased log-length steps, and D_j=X_j-h. Then the sum Z of D_j converges in L² and almost surely: their means and variances are both O(d_j²) eventually, so the centered partial sums are a bounded L² martingale. Write nu for the law of Z modulo h. It is not uniform. For each fixed nonzero integral m, the modulus of the m-th Fourier factor is positive (the two unequal probabilities cannot cancel when d_j>0, and d_j=0 gives a deterministic step). Its squared modulus differs from one by O_m(d_j²), so the infinite product stays strictly positive.

## Infinitely many nonzero biases: a nonconstant continuous phase profile

In this case Z, and therefore nu, are atomless. To see it, in each of an arbitrary finite number of nondegenerate Bernoulli coordinates sufficiently far out, sample the branch as a mixture of a fair bit with probability 1/2 and another biased bit otherwise; the original branch probabilities lie in [1/4,3/4]. Condition on which coordinates are fair, and on all the other outcomes, including the outside coordinates. Among the r fair coordinates, orient each bit from the lower to the higher increment. Subsets producing any exact sum form an antichain. The random-permutation maximal chain contains at most one of its members, giving the elementary antichain bound binomial(r,floor(r/2)); hence every exact sum has conditional probability O(1/sqrt(r+1)). Taking more nondegenerate coordinates makes r tend to infinity in probability and the atom bound tends to zero.

Take thresholds t=n h+x with x fixed. Because S_j-jh tends to Z almost surely and the circular law has no atoms, the first crossing overshoot tends almost surely to the representative U=(Z-x) mod h in [0,h). Indeed on any path off the boundary the comparison with t near the crossing eventually has exactly the same signs as the shifted lattice jh+Z. Overshoots stay bounded. The same weighted-leaf identities as in the attainment proof give the subsequential cubic-cost ratio
```
C(x) = A(x)^2 B(x),
A(x) = E exp(U),     B(x) = E exp(-2U).
```
The two continuous circular functions satisfy, as measures on the circle,
```
dA = -A dx + nu(dx),
dB = 2B dx - (3/4) nu(dx).
```
Indeed within a phase strip U decreases at rate one, and upon wrapping its exponentials jump by exp(h)-1=1 and exp(-2h)-1=-3/4. The continuous bounded-variation product rule now gives
```
dC = (2 A B - (3/4) A²) nu(dx).
```
If C were constant, B/A would equal 3/8 on the support of nu, by continuity. On any complementary open arc that ratio grows strictly at rate proportional to exp(3x), inconsistent with equal values at both boundary points. Thus the support would be the whole circle. Then B=3A/8 everywhere, so the two differential identities force nu=A dx and dA=0. That says nu is uniform, contradicting its nonzero Fourier factors. Therefore there are at least two different threshold subsequential limits; every threshold partition occurs in longest-first insertion.

## Finitely many nonzero biases: tie batches also obstruct convergence

After the last biased depth, all subdivisions are midpoint splits, and the circular phase law has finitely many atoms. Fix an atom phase and consider the successive thresholds with that phase. Eventually they cut equal-length batches of total length M>0 independent of depth, coming from the finite family of original subtrees with this dyadic phase. In threshold units, let A be the count times the common tie length and B the cubic sum divided by the square of the tie length, at the start of the batch. Both are constant along this subsequence once each original subtree has reached the dyadic regime. Splitting a fraction s of the tied leaves changes them to A+Ms and B-3Ms/4, respectively. The cubic ratio (A+Ms)²(B-3Ms/4) is not constant on [0,1] (its cubic coefficient is nonzero), and all fractions are asymptotically attainable as the batch size grows. This also covers the completely unbiased strategy.

The deadline kernel converts a cubic-cost ratio into the capacity-deficit ratio because the maximal gap tends to zero. This proves a necessary divergence condition on depth bias for ordinary convergence, complementary to one explicit attaining rule. It neither classifies all nonsquare-summable sequences nor states anything about actual prime gaps.
