# Edge count plus degree second moment is asymptotically sufficient at sparse Hamilton criticality

Strengthens the [critical weighted-wedge first excitation](https://github.com/eliottcassidy2000/math/commit/b80d0167c5c2723cc1937ca72d99d11126c5b6a1) and the [edge-count-only crossover](https://github.com/eliottcassidy2000/math/commit/72264d6cd32f02f8e9e47fe8a6a89734c9961179). **PROVED:** in G(n,p) with theta=(1−p)/p and theta/sqrt n→c∈(0,infinity), the two actual observables (edge count, degree second moment) recover asymptotically *all* mean-square variation of the normalized Hamilton path count. The proof uses a Gaussian change of measure of the actual wedge statistic; no conjectural polynomial closure is needed.

Use H for oriented Hamilton path orderings, h=n!p^(n−1), Y_e=(X_e−p)/sqrt(p(1−p)), kappa=(1−2p)/sqrt(p(1−p)), N=binom(n,2), Q=binom(N,2), W=n binom(n−1,2), g_ef=1_wedge−W/Q and a=2sqrt(theta)/n. Define
    P=prod(1+aY_e),
    T=[a²/(1+a kappa−a²)²] sum_(e<f) g_ef Y_eY_f.
These are measurable from edge count and degree second moment. The g rows sum to zero. Put lambda=8c².

## Two probability measures

The positive tilt dnu_0=P² dPr/||P||² makes edges independent Bernoulli with parameter
    p0=p(1+a sqrt(theta))²/(1+a²)=p(1+O(n^(-1/2))).
A second tilt is dnu_1=(H/h)P dPr / <H/h,P>. It is the mixture over uniform Hamilton orderings pi of the measure in which all n−1 path edges are present and every other edge independently has parameter
    p1=p(1+a sqrt(theta))=p(1+O(n^(-1/2))).
This follows from H/h averaging the indicators of paths divided by p^(n−1), and each path has the same normalization E[P·indicator/p^(n−1)]=(1+a sqrt(theta))^(n−1). Both measures are genuine probabilities. The normalizers satisfy
    ||P||²=(1+a²)^N~exp(2theta),
    <H/h,P>/||P||²→exp(−2c²).
The latter follows by expanding (n−1)log(1+2theta/n), noting theta²/n→c².

**Claim:** T converges in all fixed moments under nu_0 to N(0,lambda), and under nu_1 to N(−lambda/2,lambda).

## Proof of the Gaussian wedge law

For independent (possibly missing a deterministic path's edges) centered edge variables xi_e of variance 1+o(1) and fixed moments E|xi|^j=O_j(n^(j/4−1/2)) for j>=2 (Bernoulli probability asymptotic to p~1/(c sqrt n)), the scaled adjacency-pair sum
    a² sum_wedge xi_e xi_f
converges in all fixed moments to N(0,lambda). To verify directly, expand the lth moment. Every distinct edge variable must occur at least twice. Let the union of represented graph edges have e distinct edges, v vertices, and d connected components. Each component contains at least two edges (each selected factor is a wedge), v<=e+d, and e<=l because 2l appearances each have multiplicity at least two. The moment weight per pattern is
    O_l(n^v n^(-3l/2) n^(l/2−e/2)) = O_l(n^(v−l−e/2)).
Its exponent is at most d−e/2<=0. Equality requires v=e+d, e=l and exactly two edges per component; each component then is a wedge repeated twice. Thus only pairings of vertex-disjoint identical wedges survive. Their variance factor is a^4 W→lambda, giving the Gaussian moments. For odd l no equality case exists. Removing the n−1 edges in a fixed path removes O(n²) wedges, negligible compared with W~n³/2; the leading pairing count remains unchanged uniformly in the path (indeed all paths are equivalent by vertex relabeling).

The centered g correction subtracts (W/Q) times the all-edge-pair sum. Since W/Q=O(1/n), this scaled term is o(1) in every fixed L^j: use sum_{e<f}xi_e xi_f=1/2[(sum xi_e)²−sum xi_e²], with sum xi_e=O_{L^(2j)}(n) and sum xi_e²=O_{L^j}(n²), by independence and the same Bernoulli moment bounds (or direct expansion). The prefactor is O(n^(-5/2)). Also 1+a kappa−a²→1. This proves the claim for the centered quadratic. Under nu_0 the common mean of the Y coordinates cancels exactly because g's row sums vanish.

Under a fixed path component of nu_1, off-path Y means equal a and on-path Y equals sqrt(theta). Subtract the common a by the same row-sum identity and write Delta=sqrt(theta)−a on path edges, zero elsewhere. The deterministic contribution to T is
    [a²/(1+a kappa−a²)²] Delta² [ (n−2) − (W/Q)binom(n−1,2) ]
          → −4c²=−lambda/2.
The bracket counts the path's adjacent edge pairs minus the all-edge-centered correction, which is asymptotic to −n. The cross linear term is negligible in every fixed L^j: each off-path edge meets at most four path edges, so its summed g interaction is O(1); the independent centered sum with O(1) coefficients is O_{L^j}(n). Its prefactor a² Delta=O(n^(-5/4)). The residual quadratic on off-path edges obeys the previous Gaussian moment proof. Thus the second limiting law is the shifted Gaussian claimed.

## Exact limiting prediction space

For any real polynomial f (fixed degree), the preceding moments give
    <H/h,P f(T)>/||P||² → exp(−2c²) E[f(N(−lambda/2,lambda))],
    ||P f(T)||²/||P||² → E[f(N(0,lambda))²].
By the earlier sparse crossover theorem,
    ||H/h||²/||P||² → exp(−2c²).
Relative to N(0,lambda), the shifted Gaussian's likelihood ratio multiplied by exp(−2c²) is
    r(t)=exp(−2c²) exp(−t/2−lambda/8).
Its squared L² norm is exp(−2c²), exactly the entire limiting H/h norm. Hence for each fixed polynomial f,
    ||H/h−P f(T)||²/||P||² → E[(r(N(0,lambda))−f(N(0,lambda)))²].

Use the probabilists' variance-lambda Hermite polynomials He_j(t;lambda), defined by exp(zt−lambda z²/2)=sum He_j(t;lambda) z^j/j!. Take the explicit predictors
    f_d(t)=exp(−2c²) sum_(j=0)^d (−1/2)^j He_j(t;lambda)/j!.
Gaussian orthogonality gives their fraction of explained asymptotic variance
    exp(−2c²) sum_(j=0)^d (2c²)^j/j!.
For d=0 this recovers the edge-count-only critical fraction; d=1 recovers the exact first wedge excitation. It approaches one as d→infinity. Since every P f_d(T) is measurable from edge count and degree second moment and the conditional expectation onto those two statistics is the best L² predictor, its limiting OCR is one. One may choose a growing truncation depth sufficiently slowly, but the double-limit argument already proves the claim for the two-statistic observer.

The proof works with bounded-degree polynomial predictors; it does NOT invoke exponential moment convergence of the finite wedge statistic (which could fail under rare graphs). It also does not address theta/sqrt n→infinity: at that scale triple-edge clusters and additional moments may matter.

## Connections

The [dense first-wedge rule](https://github.com/eliottcassidy2000/each-problem/commit/417b6414d1f900ec56ff3b1ccec0945f8ec1f162) is the small-c endpoint. The [first excitation coefficient](https://github.com/eliottcassidy2000/math/commit/b80d0167c5c2723cc1937ca72d99d11126c5b6a1) has a Poisson law in coefficient space; the actual graph statistic under the P² tilt has a Gaussian law, and its Hermite expansion realizes the corresponding full Poisson energy tail. The [shared-noise tree coefficient](https://github.com/eliottcassidy2000/math/commit/98b201bfcabcbac308f70c5b612afb1b22bc0570) likewise prices shared physical contacts, while the [ternary zero-center extreme](https://github.com/eliottcassidy2000/math/commit/1d6dc7cb56e5d5265852ae591b1162ab27ff7859) is another exact change of measure that alters an observer's distribution. These are different random ensembles, not a Hamilton maximum or Collatz proof.
