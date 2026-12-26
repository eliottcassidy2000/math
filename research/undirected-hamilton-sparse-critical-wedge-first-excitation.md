# At the sparse Hamilton crossover, one literal degree-moment correction pays exactly the first Poisson excitation

Companion to the [sharp edge-count OCR crossover](https://github.com/eliottcassidy2000/math/commit/72264d6cd32f02f8e9e47fe8a6a89734c9961179), extending the dense all-degree wedge discussion to p~1/sqrt(n). **Proved exact limiting gain for one explicit correction.** We do not assert that this single correction is the complete nonlinear degree-moment observer.

Let H count oriented Hamilton orderings of G(n,p), h=n!p^(n−1), theta=(1−p)/p, and theta/sqrt n→c in (0,infinity). Let orthonormal edge coordinates Y_e=(X_e−p)/sqrt(p(1−p)), so Y_e²=1+kappa Y_e with kappa=(1−2p)/sqrt(p(1−p)). Write N=binom(n,2), Q=binom(N,2), W=n binom(n−1,2), and
    g_ef=1[e,f adjacent]−W/Q,
    a=2 sqrt(theta)/n,
    P=prod_e(1+aY_e).
Here sum_(f!=e) g_ef=0 exactly. Define the observable
    Z = [a²/(1+a kappa−a²)²] P sum_(e<f) g_ef Y_eY_f.
It is measurable from the edge count and the degree second moment. Indeed sum_wedge Y_eY_f = (sum_v[(sum_{e incident v}Y_e)²−sum_{e incident v}Y_e²])/2, and all other terms are determined by edge count. The denominator is nonzero for large n in this regime.

Let V be the linear prediction space consisting of all functions of edge count plus arbitrary constant multiples of Z. Then
    Var(projection of H/h onto V)/Var(H/h)
            → (1+2c²) exp(−2c²).
The first term is the earlier edge-count OCR; the additional 2c² exp(−2c²) is the exact first wedge correction. This remains <1 for every c>0. The full nonlinear pair of observables might do better.

## Exact coefficient identity, including Bernoulli skewness

For a selected edge set S let w(S) count wedges and w0(S)=w(S)−(W/Q)binom(|S|,2). In the product Y_e P, the factor for e is a+(1+a kappa)Y_e. Relative to the coefficient a^|S| of P, multiplication by Y_e supplies a for e outside S and (1+a kappa)/a for e inside. The g-weighted pair sums inside S, crossing the cut S,S^c, and wholly outside S are respectively w0(S), −2w0(S), w0(S), by zero row sums. Therefore the coefficient of Z is exactly
    a^|S| w0(S).
In particular Z is orthogonal to every edge-count function: given |S| the centered w0 has mean zero on uniform edge subsets. Its constant coefficient also vanishes.

## Critical Poisson edge-subset law

Normalize the squares of P's Walsh coefficients to a probability law on S. This is an independent Bernoulli edge subset of parameter a²/(1+a²), with K=|S| concentrated at 2theta~2c sqrt n. Its wedge count converges to Poisson(lambda), lambda=8c², also in moments of any fixed degree. The mean is W(a²/(1+a²))²→8c². For factorial moments of fixed order, vertex-disjoint wedges give the leading product; any intersecting collection loses a vertex relative to independent wedges, or has a connected component on e>=3 distinct edges, v<=e+1 vertices, whose contribution is O(n^(v−3e/2))=o(1). Thus non-disjoint contributions vanish, and all the selected graph components are isolated edges or isolated two-edge wedges with probability tending to one (any connected three-edge subgraph has expectation O(n^−1/2)). Also (W/Q)binom(K,2)→lambda in L². Consequently w0→Poisson(lambda)−lambda, with second moment→lambda.

On that typical forest, with K edges and w isolated wedges, the exact H/h Walsh coefficient divided by a^K is
    F(S)= n^K/(n)_K · 2^(−w).
Since K/sqrt n→2c, the ratio converges jointly with w0 in distribution to exp(2c²)2^(−U), U~Poisson(lambda). The full second moment under the P-square subset law also converges to the second moment of this limit: ||H/h||²/||P||²→exp(−2c²) by the previous crossover theorem and ||P||²=(1+a²)^N~exp(2theta); while exp(4c²) E 4^(−U)=exp(−2c²). Therefore truncation and Cauchy-Schwarz justify passing to the cross moment with w0 (both second moments converge).

We obtain
    <H/h,Z>/||P||² → exp(2c²) E[2^(−U)(U−lambda)]
                     = −(lambda/2) exp(−2c²),
    ||Z||²/||P||² → lambda.
Since Z is orthogonal to the edge-count subspace, adding its single direction increases projected variance by <H/h,Z>²/||Z||². After dividing by total variance (asymptotic exp(−2c²)||P||²), the extra fraction tends to (lambda/4)exp(−2c²)=2c² exp(−2c²). Adding the previous edge-count term proves the formula.

The [dense wedge product correction](https://app.slack.com/archives/C0CR5PHT4LR/p1798257681987869) removes the entire first order in 1/n at p=1/2. Here the wedge count is no longer a rare first-order event but a finite Poisson population on the weighted coefficient bank; the first correction is a genuine Charlier direction. The [shared endpoint archive](https://github.com/eliottcassidy2000/math/commit/15fcf38e15836b9bcb7b661e0f108e28ec0ae943) keeps physical wedges rather than a scalar edge total. The [transitive hafnian gap series](https://github.com/eliottcassidy2000/math/commit/1da980ec7e6ea6677ffde7dc9a1a200a72666ab1) similarly treats disjoint path components exactly, but its coefficients include directional signs. This result suggests a full Poisson-chaos bank of disjoint-wedge reads as the next test; its realizability by only one degree-moment coordinate is not claimed.
