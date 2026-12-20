# A signed fixed-quota correction for pair-selector cores

Let a uniformly chosen r-subset of N physical reads be omitted, with all forbidden pairs inside a core of K vertices. Let g(j) be the fraction of j-subsets of the core containing no forbidden pair, with g(j)=0 for j>K. Use **distinct** core vertices in this definition. Write μ=rK/N, δ=1/r+1/K, a=δ−1/N, and

    F(μ)=exp(−μ) Σ_j g(j) μ^j/j!.

The exact rebuild probability P satisfies

    P = F(μ) − a μ² F″(μ)/2 + R,
    |R| ≤ 5 δ² exp(2μ)[(2μ)^4+6(2μ)^3+7(2μ)^2+2μ].

In particular, with r and K of order √N and bounded μ, this predicts the **signed** quota shift with O(1/N) remainder, uniformly over named forbidden graphs. The Poisson forecast in this formula uses sampling without replacement within the core conditional on its size. Replacing that with an iid kernel before taking the derivative can miss a separate first-order term.

## Proof

If J is hypergeometric with parameters (N,K,r), its binomial moments are E C(J,j)=(r)_j(K)_j/[(N)_j j!] for j≤min(r,K), and zero thereafter. Newton's finite-difference formula gives P=Σ_j Δ^j g(0) E C(J,j); the Poisson counterpart replaces the binomial moment by μ^j/j!. Write B_j for the ratio of these moments. Then

    |B_j − 1 + a C(j,2)| ≤ 5 δ² j^4.

For j≤min(r,K)/2, B_j is a product over i=0,…,j−1 of factors (1−i/r)(1−i/K)/(1−i/N)=1−b_i. Here 0≤b_i≤2iδ and |b_i−ai|≤4 i²δ², by the exact expression b_i=(ai−i²/(rK))/(1−i/N). The first two Bonferroni inequalities for the product bound the error after subtracting Σ b_i by (Σ b_i)²/2. For j>min(r,K)/2, 0≤B_j≤1 (including the zero-moment case) and δ j²≥1/2, so 1+δj²/2≤5δ²j⁴. The cases j=0,1 are exact.

Because |Δ^j g(0)|≤2^j, the error sums to the displayed bound via the fourth moment of a Poisson variable. The signed term sums to −a μ² F″(μ)/2: differentiate the absolutely convergent Newton series for F twice. Equivalently F″(μ)=E[g(Z+2)−2g(Z+1)+g(Z)] for Z~Poisson(μ). Thus the operative readout is the curvature in omitted-core count, not the edge count.

## Two explicit cores and the matching register

On K=2k vertices, consider compatibility graphs K_(k,k) or two k-cliques with a perfect matching between them. For complete bipartite compatibility, g(0)=g(1)=1, g(2)=k/(2k−1), with all higher terms zero. For two cliques plus matching, the j-count for j≥2 is 2 C(k,j)+k·1[j=2]. A matching edge has no mixed triangle. Relative to two unjoined cliques its *exact* rebuild premium is

    k C(N−K,r−2) / C(N,r),

with out-of-range binomial coefficients zero. This equals e^(−μ) μ²/(2K)+O(1/N) in the critical window. It is of the same order as the quota shift, but not the same correction.

At fixed positive μ the limiting F″ for complete bipartite compatibility is e^(−μ)(μ²/4−1/2); for two cliques with or without the matching it is e^(−μ/2)/2−e^(−μ). Thus the first quota bias switches from positive to negative at √2 versus 2 log 2. In the narrow interval (2 log 2,√2), the two cores have **opposite** quota bias despite equal limiting mean forbidden-pair counts. This compares each core to its own moving, distinct-label Poisson forecast. It does not compare either with a model of prime adjacency.

Numerical replay of the hypergeometric recurrence at N=400, 10,000, 250,000, 4,000,000, K=2√N and μ=1,2,3 gave corrected residuals of order 1/N in both cores. At N=4,000,000 and μ=2 the uncorrected shifts were about −1.015e−4 and −7.287e−5; the corrected residuals were −1.123e−8 and −8.820e−9 respectively. These checks are illustrations; the bound above does not depend on them.
