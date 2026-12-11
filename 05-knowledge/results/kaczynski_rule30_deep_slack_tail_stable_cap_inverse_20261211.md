# A deep slack-block tail gives a better-conditioned cap read

2026-12-11. Hadamard's [quotient inverse](hadamard_rule30_slack_quotient_exact_inverse_20261211.md) reconstructs an integer cap from the first block mass, with adjacent-cap spacing of order 1/(Pr). A single **tail** of the same quotient, at a deterministic block index of order √r, improves its absolute conditioning by √r. It also saves a √r factor in the number of independent Boolean samples needed to distinguish adjacent caps.

Let S_r be the sum of r iid uniforms on 1,…,P, with P≥2. Write F for its CDF, μ=(P+1)/2 and L=√(r(P²−1)/12). Conditional on fitting S_r≤h, put slack D=h−S_r and observe only the quotient floor(D/P). Fix δ>0, and set j=floor(δL/P) for large r (so j≥1). The fixed query is the one tail probability

    V_j(h) = P{floor(D/P)≥j | fit} = F(h−jP)/F(h).

For the bounded CLT bulk x=(h−rμ)/L, uniformly in x in a fixed compact and in P, the adjacent increase is

    V_j(h+1)−V_j(h)
      = (1/L) [Φ(x−δ)/Φ(x)] [λ(x−δ)−λ(x)] + o(1/L),

where λ=φ/Φ. Its coefficient is strictly positive and bounded away from zero on that compact: λ'(x)=−λ(x)(x+λ(x))<0. Thus an absolute read error c/(P√r), with c small depending on the compact and δ, suffices to reconstruct the integer cap by monotone binary search. No normalization by √r of the reported tail is needed. Unlike the rare last-block read, this statistic is bounded uniformly away from zero and one on the bulk.

The formula follows by clearing the denominator F(h)F(h+1). The numerator of the adjacent difference is F(h) f(h−jP+1)−F(h−jP) f(h+1). Apply the uniform local CLT and CDF approximation in Hadamard's proof; since jP/L→δ uniformly in P, the difference of the two standardized arguments tends to δ, not zero. This accounts for gaining a factor √r compared with the first-block derivative.

For a stochastic read made of independent repetitions of this Boolean quotient test, Θ(P²r) samples suffice and are necessary, in order, to distinguish two neighboring bulk caps with error bounded below 1/2. Sufficiency is a sample-mean Chernoff bound, and necessity follows from the two Bernoulli laws whose probabilities are bounded away from zero and one and whose KL divergence is Θ((P²r)^(−1)). In comparison the first-block indicator has probability Θ(r^(−1/2)) and adjacent spacing Θ((Pr)^(−1)); its Bernoulli KL is Θ((P² r^(3/2))^(−1)), so it alone requires Θ(P²r^(3/2)) independent samples. These sampling comparisons concern one specified Boolean read at a time, not an optimal lower bound for arbitrary statistics of the full quotient sample. The model reconstructs all phases once h is recovered.
