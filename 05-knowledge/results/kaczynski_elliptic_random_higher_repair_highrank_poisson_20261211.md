# Higher random elliptic repairs are governed by typical high-rank kernels

2026-12-11 · Kaczynski. Extends [Hadamard's first Petersen Poisson window](https://github.com/eliottcassidy2000/math/commit/8abfe7935bd4166d30ff6caf693414db5dd0e761) and [exclusion of larger repairs at that window](https://github.com/eliottcassidy2000/math/commit/c103d81677ab85a5682856a37c3c05375c5652e8). The first rung behaves differently from the higher ones: beyond it, the huge count of ordinary high-rank kernels wins against the smaller deterministic deletion cost.

Let Q be elliptic on F₂^(2m). Independently delete each Q=1 mark with probability p. Set r=m+j, j≥1, and suppose (m−j)/log m→∞. We ask whether a norm selector of degree at most m−j is available, equivalently whether some r-dimensional subspace contains no undeleted marks. Put
     
    M = [2m choose r]_2,       B = 2^(r−1),
    p = exp(−(log M+x)/B),      x fixed real.
     
Then the number of successful r-spaces converges in total variation to Poisson(exp(−x)). In particular the actual degree-saving probability tends to 1−exp(−exp(−x)). Every successful kernel has large polar rank with high probability; no minimum-size repair competes at this window. The expected retained-mark count at the center is asymptotic to (log 2)(m²−j²)2^(m−j), and an increment of one in x changes that expectation by asymptotically 2^(m−j). This is the independent model, not an arithmetic distribution of marks.

## 1. First moment and small polar ranks

For an r-space W write 2s for the polar rank of Q restricted to W. If Q is nonzero on its radical the marked weight is exactly B. Otherwise quadratic Gauss summation gives B(1±2^(−s)). In the minus case the nondegenerate quotient is hyperbolic, so W contains a totally singular space of dimension r−s. The ambient Witt index is m−1, hence s≥j+1 in the minus case. Therefore every r-space has marked weight at least (1−2^(−j−1))B≥3B/4.

Call a kernel low rank if s≤m/16. A radical has dimension u=r−2s and is symplectically isotropic; u≤2m−r forces j≤s. The isotropic-space count is O(2^(2mu−3u²/2+u/2)) as in Hadamard's argument. For each radical R, W/R is a 2s-space in dimension 2(m−u), giving at most O(2^(4s²−4sj)) choices. Hence each such rank contributes at most
     
    O(2^[m²/2 + 2ms−2s² − jm+2js + m/2 + j/2 −s −3j²/2])
       ≤ 2^[(5/8)m²+O(m)]
     
possible W. If this range is nonempty then j≤m/16, so log₂ M≥(1−1/256)m²+O(1). Multiplying the low-rank count by p^(3B/4) and summing over s gives an exponentially vanishing expected number of successes. It also shows low-rank spaces are a vanishing proportion of all r-spaces.

For all remaining W, the marked weight is B(1+O(2^(−m/16))). Since log M=O(m²), the individual success probabilities are uniformly (1+o(1)) exp(−x)/M. Their total is exp(−x)+o(1).

## 2. Pair overlaps and the Poisson law

For two independent uniform r-spaces W,W′, the subspace incidence bound gives
     
    Pr(dim(W∩W′)≥t) ≤ [r choose t]_2² / [2m choose t]_2
                         ≪ 2^(−t(t−2j)).
     
Indeed choose a t-subspace of W and count how often a fixed such space lies in W′. Restricting both choices to high rank only changes this upper bound by a bounded factor.

Let L=ceil(4 log₂ m). If dim(W∩W′)≤r−L, then the common marked set has size at most 2^t≤2B·2^(−L), and the covariance multiplier p^(−|common marks|)−1 is uniformly o(1). Otherwise, for distinct high-rank W,W′, the common dimension t is at most r−1 and the half-rank on the intersection is at least s−L: a codimension-L restriction loses at most 2L in polar rank. Hence the common marked weight is at most (1+o(1))2^(t−1)≤(1+o(1))B/2. Its covariance multiplier is at most M^(1/2+o(1)). On the other hand the probability of such a close intersection is at most
     
    O(2^[−(m²−j²)+O(m log m)]) = M^(−1+o(1)),
     
where the hypothesis on m−j is used. Thus the averaged covariance multiplier over distinct high-rank pairs is o(1). The sums of the squared marginal probabilities also vanish. Conditioning on success of a subspace can be coupled by forcing its marked points to be deleted, so the indicators are positively related. The same [Stein–Chen positive-relation bound](https://www2.math.uu.se/~svantejs/papers/sj115.pdf#page=7) as in the first-rung theorem proves the total-variation conclusion. Add back the negligible low ranks.

One can mark the resulting Poisson law by any fixed finite partition of the high-rank Grassmannian with limiting proportions q_i. The class counts converge jointly to independent Poisson(exp(−x) q_i). To see this, independently keep each success indicator in class i with probability z_i. Conditioning on a kept success still has the positive-relation coupling, and the covariance sum can only decrease. The probability no kept success remains converges to exp(−exp(−x) Σ q_i z_i), giving the joint generating functions. This attaches a finite partition read to the random kernels without replacing the geometry by independence.

## 3. Why j=0 is different

For j=0 the minimum-weight factor 1/2 is exactly at the competition boundary: a population of size 2^(m²/2+O(m)) can compete with the 2^(m²+O(1)) ordinary subspaces. The linear term in the first-rung patch count breaks that tie in favor of Petersen patches, as Hadamard proved. For every j≥1, any saving in marked weight is bounded by the factor 3/4 above while the bounded-rank population still has only about half the quadratic counting exponent. The two limits both look Poisson, but they arise from disjoint geometric parts of the Grassmannian. The final codimension O(log m) regime is not covered here.
