# Exact supports and the square-root collision law on a ternary palette ring

[Kaczynski's rare-defect bridge](https://github.com/eliottcassidy2000/math/blob/19cf3a73027408d760ebbed954245c374d337c9e/05-knowledge/results/kaczynski_erdos151_ternary_ring_rare_defect_phase_bridge_20261212.md) works when isolated defects have fugacity of order 1/n. Using the same [six-state transfer](./euler_erdos151_unicyclic_exact_phase_and_weighted_spectrum_20261212.md), one can keep the actual marked support at every density. At fugacity of order 1/sqrt(n) adjacent defects have a new, explicitly computed limit. All statements are about index-three palettes of a balanced bare ring.

## Every support, including arbitrary close spacings

Let S be the subset of shared directions whose word has two red edges, and P the corresponding subset of private directions. Call a plane LL, LH/HL, or HH according to its neighboring shared directions. Define
`B = # (private high on LL) + # (private low on HH)`
and let k(S) be the number of high runs if both states occur, zero for either constant support. The exact number of marked palettes with these two support sets is
`2^B (4^k(S)+2).`

Indeed all high directions in a consecutive run have the same phase and likewise within each low run, since between two states of the same type the hexagon only permits equality. On a mixed plane the private word chooses one of the endpoint words, exactly one choice for each desired type. A same-type plane offers one private word of its own type and two of the other type. This proves the factor 2^B. The entrance to a high run is encoded by C=I+P_3 on the three phases and its exit by C^T, regardless of the run length. Contract the run to C C^T=I+J_3 and take its marked product around the ring. Each high run, not each high site, drives this phase walk. With a seam twist by k0≠0 the same formula replaces +2 by −1 through the Fourier trace; this is a test with altered boundary, not the original palette unless the twist is part of the problem.

## Square-root fugacity: three independent collision counts

Put shared and private fugacities u=alpha/sqrt(n), v=beta/sqrt(n), for fixed nonnegative alpha,beta and a ring of n planes. Let A count adjacent shared high pairs (HH bonds), M count private high on mixed planes, and C count cyclically adjacent pairs of high private words. Then
`(A,M,C) -> independent Poisson(8 alpha²), Poisson(8 alpha beta), Poisson(4 beta²).`
The adjacent-shared coefficient 8 would not come from an independent-site model: the isolated shared intensity at this scale is 4alpha sqrt(n), whose independent adjacency prediction is 16alpha². Clustering halves the count because adjacent high sites share one phase transmission instead of two.

To prove this, sum the private bits on each plane. Their weights are p=1+2v on LL, w=1+v on a mixed plane, q=2+v on HH. Mark A by a bounded real variable s near 1; the two blocks are
`M_b(s) = [[p,b w],[b u w,s u q]], b=2,1,`
with total tr(M_2^n)+2 tr(M_1^n). For alpha>0 the low eigenvalue branch of each block has size O(u); its top roots satisfy lambda_2−lambda_1=3u w²/p+O(u²), so only lambda_2 contributes asymptotically (ratio exp(−Theta(sqrt(n)))). The top root obeys
`lambda_2=p+4uw²/(lambda_2−s u q).`
The Taylor coefficient of s−1 in log(lambda_2(s)/lambda_2(1)) is 4u² w² q/p³ plus O(u³), uniformly for bounded s near 1. Multiplying by n gives 8alpha²(s−1), which is the Poisson law for A. Replacing u by u exp(t) gives log ratio 4alpha sqrt(n)(exp(t)−1)+O(1) for fixed t near zero, so the number K of high shared sites divided by sqrt(n) converges in probability to 4alpha (Chernoff). Therefore k(S)=K−A has the same leading value after dividing by sqrt(n). The constant supports obey the same identity; alpha=0 is immediate because shared high sites are absent.

Given S, the private bits are independent, with probabilities 2v/(1+2v), v/(1+v), v/(2+v) on LL, mixed, HH respectively. The mixed count M is a binomial with 2k(S) trials, and converges conditionally in probability to Poisson(8alpha beta). Hence it is asymptotically independent of A. For C, pairs not both on LL planes number O(K), and each such pair costs O(v²), so their contribution vanishes in probability by restricting first to K=O(sqrt(n)). For the pair count on LL planes, there are n−O(K) eligible adjacent bonds between independent Bernoulli bits of parameter 2v/(1+2v). In the factorial moments, disjoint choices of j bonds give asymptotically (4beta²)^j. Choices forming c<j path clusters have O(n^c) placements and require j+c successes, hence contribute O(n^((c−j)/2)). This is uniform for K=O(sqrt(n)). The LL pair count is conditionally independent of M because they use separate private bits. Together the conditional limits give the three-way independent Poisson result. Degenerate beta=0 sets the affected counts to zero.

This quantifies the first regime in which the local spacing ignored by the rare-defect bridge matters. It concerns palette weights in this graph model, not arithmetic height or unrestricted #151.
