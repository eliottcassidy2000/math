# A polynomial bank of carrier cells gives diffuse-spectrum coupon exceptions

2026-12-12. The [single biased carrier](riemann_twisted_coupon_bias_matching_volume_and_moments_20261212.md) has a macroscopic antiperiodic Fourier atom. This is not necessary. A word can have all Fourier atoms polynomially small, have its phases separated linearly, and still present a polynomially smaller hit volume. Unlike a proper-period lift, this construction has a polynomial number of distinct carrier cells **and** a polynomial number of residual alignments per cell. Their budgets are different.

Let a>1, 0<gamma<1, K=floor(m^gamma), and q=1−gamma. Choose an antiperiodic sign template c, constant on K successive nearly equal blocks. With W_i independent signs of mean b c_i, where 0<=b<1 is fixed, define U(W) as the fair test word's probability of hitting the signed orbit at A=(sqrt(2a)+o(1)) sqrt(m log m); one cap has volume m^(−a+o(1)). For suitable deterministic choices of the block signs, every fixed positive integer j satisfies

    E_b[U(W)^j] = m^(−j Theta+o(1)),
    Theta = min_(y>=0) { y²/2 + [ ( (sqrt(2a)−by)_+ )²/(2(1−b²)) − q ]_+ } − gamma
          = a−1 + ([sqrt(q) − sqrt(a(1−b²))]_+)²/b²               (b>0).

At b=0 the last term is zero. Consequently, if 1−b²<q/a, exponentially many full orbits have U=m^(−Theta ± epsilon) for every fixed epsilon>0, all Fourier masses O(m^(−gamma) log m), and all distinct phases separated by at least ((1−b²)/2−o(1))m. For example, a=2, gamma=3/5 and b²=9/10 give an excess exponent about 0.0381, with no atom larger than O(m^(-3/5) log m). This is still a law for orbit volumes, not a result on existence of a miss under one common uniform bank.

## Choosing many cells without a large Fourier mode

Take block endpoints floor(jm/K), 0<=j<=K, and start with iid fair signs on these blocks. In the antiperiodic extension there are at most 2K changes on the double clock. Two coarse marked phases at distinct block endpoints in [0,m) are separated by a shift and a circular complement of that shift both at least floor(m/K). At such a displacement at most O(K) coordinate pairs can use the same underlying block, since each block has length at most floor(m/K)+1. Hence the expected normalized signed correlation of those two templates is O(K/m). Changing one block sign affects O(m/K) summands. Bounded differences over the K independent signs and a union bound give a deterministic template for which every such pair has correlation

    O(K/m + log m / sqrt(K)) = o(1).

The same selection can impose a Fourier bound. Each normalized antiperiodic coefficient m^(-1)∑ c_i exp(−πi(2l+1)i/m) is a sum of independent signed block coefficients, each of modulus O(1/K), with total squared modulus O(1/K). Hoeffding on real and imaginary parts and a union bound give

    max_l |m^(-1)∑ c_i exp(−πi(2l+1)i/m)|² = O(log m/K).

Both conditions hold with probability tending to one for the initial iid block signs; fix one such template per m.

Put D=sqrt(m log m) and H=floor(m/(K log⁴m)). Shifting the carrier by at most H changes O(K H) signs, so on a fair test path the difference of their scores is at most eta D, for any fixed eta>0, except with superpolynomially small probability. This follows by Hoeffding for each difference of templates, then a union over all phases and the required neighboring phase comparisons. Thus the shifts can be split into m^(gamma+o(1)) **fine cells** of length at most H for upper bounds. For lower bounds, take **one** first-H subcell of each coarse block: there are K of these, and each has m^(q+o(1)) alignments. The coarse carrier scores at their starts have pair correlations o(1), even though the carrier within each subcell hardly moves.

## Lower bound: count occupied coarse cells, not just phases

Fix y>=0 and eta>0. For each coarse cell require its marked fair carrier score to be at least yD. This has probability m^(−y²/2+o(1)); any two such carrier events have probability at most m^(−y²+o(1)) by Chernoff applied jointly to the two nearly orthogonal template reads. Include the usual fair-path regularity: all internal nontrivial/nonantipodal shift correlations are O(log m/√m), and all local carrier increments satisfy the bound above. The removed fair paths have superpolynomially small probability even compared to the polynomial carrier endpoints.

For one test path X, decompose each score into its carrier term b<X,T^s c> and residual Y_s=<T^(−s)X,W−bc>. Each residual has independent bounded summands, variance (1−b²)m, and pair covariance given by the signed autocorrelation of X times (1−b²)m. As in the [single-carrier tilt](riemann_twisted_coupon_bias_matching_volume_and_moments_20261212.md), a single residual threshold tD costs m^(−alpha+o(1)), alpha=t²/(2(1−b²)), and any specified pair of different nonantipodal phases costs at most m^(−2alpha+o(1)). This uses the same bounded-summand Taylor expansion and single-read lower tilt; means can differ across coordinates but their variances are identical. Choose t>sqrt(2a)−b(y−eta) with t positive, so a successful residual and the carrier endpoint force a true hit.

Let E_i be the event that the i-th coarse cell meets its carrier requirement and has some such residual hit in its first-H subcell, with fair-path regularity included. Conditional on its carrier endpoint and X, Cauchy–Schwarz on H residual indicators gives probability at least m^(−[alpha−q]_+−o(1)) of a hit. Thus P(E_i)>=m^(−F−o(1)), F=y²/2+[alpha−q]_+. Upper bounds of the matching exponent hold for a singleton by the phase union, clipped at one. For two different cells, multiply the joint carrier bound by the joint residual union bound, clipped at one; its extra factor is at most m^(−2[alpha−q]_++o(1)). So P(E_i E_l)<=m^(−2F+o(1)). The second moment of the number of E_i gives P(some E_i)>=m^(−[F−gamma]_+−o(1)). Take y at the minimizer, whose residual threshold is positive, then send t down and eta to zero. The minimum F is at least a−q, hence exceeds gamma since a>1. This gives E U>=m^(−Theta−o(1)) and Jensen gives all the lower moment exponents.

## Upper bound: local phase unions before the global cell union

To bound the j-th moment, take j independent fair test words X_i but a common W. For each successful test, pick a fine cell in which it succeeds. There are at most m^(j gamma+o(1)) choices. For any fixed choice discard the fair paths with excessive local increments or excessive normalized cross-correlations between signed shifts of distinct X_i, at superpolynomial cost, uniformly. For each selected cell bin its marked carrier score in fixed eta-wide standardized bins, with negative scores grouped below zero (at cost one); truncate past a large constant chosen in terms of j,a,b. The carrier upper probability for a bin whose nonnegative lower endpoint is y_i is at most m^(−y_i²/2+o(1)), independently across test words; for the bin below zero take y_i=0. Conditional on these paths, a residual threshold computed with the bin's upper endpoint and the increment allowance is necessary for a hit. If its exponent alpha_i is <=q, ignore that coordinate. Otherwise sum over H possible phases. For specified phases in distinct X_i the same quadratic log-mgf bound gives joint tail m^(−∑alpha_i+o(1)), because their signed cross-correlations are o(1). This costs m^(−∑[alpha_i−q]_++o(1)) after the local phase unions, before summing the cell choices. Sending the mesh and allowance to zero proves the upper exponent j Theta. Minimizing the displayed objective takes y=b sqrt(2a) when a(1−b²)>=q and otherwise y=(sqrt(2a)−sqrt(2q(1−b²)))/b.

## Many separated diffuse-spectrum examples

Paley–Zygmund on U, using the first two moment exponents, gives biased W probability at least m^(−o(1)) of attaining U>=m^(−Theta−epsilon). Markov makes the upper violation U>m^(−Theta+epsilon) have polynomially small probability. Fourier fluctuations of W−bc are uniformly O(log m/√m) in normalized amplitude, except with superpolynomially small probability. Normalized W correlations at all distinct nonantipodal shifts are at most b²+o(1) by the mean identity and bounded differences, again with superpolynomial probability of exception. A weight count in deviations from the fixed template c gives point masses exp(−m H((1−b)/2)+o(m)), uniformly on a typical set with a superpolynomial probability of exception. Removing all these bad words preserves m^(−o(1)) biased mass. Thus exp(m H((1−b)/2)−o(m)) full classes remain after quotienting by at most 2m.

Archive connections:
- [Erdős #25 compressed phase blocks](https://github.com/eliottcassidy2000/math/commit/579b119a967a895dca5b44210bd738a90b53808b) suggested charging overlapping phase tests within a block before charging the number of blocks. No prime-insertion lemma is imported.
- [The live Rule 30 honeycomb's faithful metric realization](https://github.com/eliottcassidy2000/math/commit/537a71177dbcb7adc06bf01e9293f14f89c5de8d) suggested keeping local metric geometry separate from the global packing of the marked cells.
- [Rank-two Hopf direction filters](https://github.com/eliottcassidy2000/math/commit/cc120f023dd93ab56719e8155dc7c25f7550a3df) suggested asking whether one dominating spectral direction is necessary. The construction answers that for these coupon volumes only.

The replay checks the scalar minimization on 240 parameter triples.
```js
function verifyCellSaddle() {
 let n=0,err=0;
 for(const a of [1.2,2,3])for(const gamma of [.1,.3,.6,.9])for(let i=0;i<=19;++i){
    const b=i/20, p=1-b*b,q=1-gamma;
    const F=y=>y*y/2+Math.max(0,Math.max(0,Math.sqrt(2*a)-b*y)**2/(2*p)-q);
    const y0=a*p>=q ? b*Math.sqrt(2*a) : (Math.sqrt(2*a)-Math.sqrt(2*q*p))/b;
    const v=F(y0)-gamma;
    const f=a-1+(b?Math.max(0,Math.sqrt(q)-Math.sqrt(a*p))**2/(b*b):0);
    if(Math.abs(v-f)>1e-12)throw Error("formula");
    let best=Infinity;for(let j=0;j<=4000;++j)best=Math.min(best,F(j/1000)-gamma);
    if(best<v-1e-12||best-v>.005)throw Error("grid");
    err=Math.max(err,best-v);++n;
 }
 return {n,err};
}
console.log(verifyCellSaddle());
```
