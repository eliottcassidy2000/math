# IID linear erasure budgets already break the anchored Poisson law

The [positive hidden-chain Poisson theorem for sublinear erasures](https://github.com/eliottcassidy2000/math/blob/99daba80a51cb2f63504e701b0674270c1d7219f/research/weil_gilbreath_markov_wall_poisson_sublinear_erasures.md) cannot be extended in general to a positive linear fraction of the test length, even for IID marks. The anchored count is then asymptotically overdispersed. This is a synthetic cap-three result.

Take IID Bernoulli(p) marks, 0<α<p<1, and set e=⌊αk⌋. At consecutive starts i=1,…,L_k let A_i be the event that X_(i−1)=1 and the k sites i,…,i+k−1 contain at most e ones. Suppose L_k Pr(A_i)→μ with 0<μ<∞. Define the geometric random variable S by
```
Pr(S=h)=(1-r)r^h, h=0,1,…,   r=α(1-p)/(p(1-α)).
```
Use independent random variables in the following expression:
```
q_d = α Pr(Bin(d,p) ≤ 1 + Bin(d−1,α) + S)   (d≥1).
```
Then the variance of the anchored count converges to
```
μ (1 + 2 Σ_(d≥1) q_d).
```
In particular q_1=α>0, so convergence in distribution, hence in TV, to Poisson(μ) is impossible.

## Local overlap law

Given A_i, let N be the number of ones in its length-k interval and S_k=e−N. For fixed h the ratio of binomial masses at e−h and e approaches r^h. Uniformly in k these ratios are bounded by r^h, since the ratio of consecutive lower masses is increasing with the count and is at most r. Thus S_k tends to S and has a uniformly bounded exponential moment for any 0<t<−log r.

For fixed d, conditioned on N=e−h the first d exiting sites form a sample without replacement, which tends to d independent Bernoulli(α) bits, uniformly for each fixed h. The limit of these bits is independent of S, by the geometric domination. The d entering sites are independent Bernoulli(p) throughout. The later event A_(i+d) requires the last exiting bit to be 1 and the incoming count to be at most the outgoing count plus S_k. This gives Pr(A_(i+d)|A_i)→q_d. For d=1 the incoming count never exceeds one, so the conditional probability is exactly E[N|A_i]/k, tending to α.

## Uniform tail and the variance test

For 1≤d≤k, ignore the extra marked-predecessor requirement and denote by M the number of ones among the d exiting sites, by V the incoming binomial count. Given N≤e, the factorial-moment expansion for sampling without replacement gives E[exp(tM)|N]≤(1−α+α exp(t))^d. Conditional on A_i, V is independent of the old interval. Hence
```
Pr(A_(i+d)|A_i) ≤ E[exp(t(M+S_k−V))|A_i] ≤ C γ^d,
γ=(1−α+α exp(t))(1−p+p exp(−t))<1
```
for sufficiently small fixed t>0, since γ′(0)=α−p<0. For d>k the supports, including the anchor, are disjoint. Also Pr(A_i) is exponentially small in k, by a binomial Chernoff bound. The covariance sum therefore converges by domination to 2μ Σ q_d, proving the stated variance limit.

To use variance against convergence in distribution, square integrability is not enough by itself; here the third moments are uniformly bounded. For ordered distinct triples with both neighboring start gaps at most k, if the total span is at most k, bound the joint by the first/last pair, O(Pr(A_i)γ^span), and sum over the at most span−1 possible middle sites. If the span exceeds k, at least one of the two gaps is ≥k/2 and at most k; its pair gives O(Pr(A_i)γ^(k/2)) with only k² choices per first site. If just one gap exceeds k, cut at that gap: the separated singleton and the close pair are independent; the pair sum is bounded by the same geometric estimate. If both gaps exceed k, all three are independent. These terms, and repeated-index terms, are uniformly bounded because L_k Pr(A_i) is bounded. Consequently the squares are uniformly integrable. A Poisson distributional limit with mean μ would force variance μ, a contradiction.

This establishes the boundary of the sublinear Poisson regime in general, but does **not** yet identify the full positive-fraction cluster-size law or any arithmetic behavior of consecutive primes.

## Closed form for the excess variance

Put δ=p−α, u=α(1−p) and v=(1−α)p, so δ=v−u. Strip off one incoming Bernoulli(p) variable V_1 independent of the rest. Then q_d/α is the chance the lazy walk that starts at X=S+1−V_1≥0 and takes d−1 steps of law Bernoulli(α) minus Bernoulli(p) is nonnegative. Let F(x) be its expected total time nonnegative, including time zero, from x≥0. The mean time to hit −1 is (x+1)/δ (stop the centered walk; the hitting time has an exponential tail for fixed x by a Chernoff bound). From −1 the chance ever to hit 0 is u/v, the standard two-boundary calculation for the embedded nonlazy nearest-neighbor walk. The strong Markov property gives
```
F(x)=(x+1)/δ + (u/v) F(0) = (x+1)/δ + u/δ².
```
Since E[S]=u/δ, one obtains the closed form
```
Σ_(d≥1) q_d = α [(2−p)/(p−α) + 2α(1−p)/(p−α)^2].
```
In the fair example p=1/2, α=1/4, the limiting variance is exactly 6μ, not μ.
