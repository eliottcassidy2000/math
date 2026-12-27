# Missing-comparison rigidity all the way to the isolated-vertex symmetry window

**Proved for the fixed-number labeled partial-tournament ensemble.** This completes the endpoint left by [the fixed-density one-swap law](https://github.com/eliottcassidy2000/each-problem/commit/49ba3b6a7b4ff9d3f0eb46129e2ee9131528ab8b) and the [original sparse-hole Burnside correction](https://github.com/eliottcassidy2000/each-problem/commit/61f2d766beae5b846e0072706cce86f82ca5c0cd). The dense-hole critical window has an actual symmetric group on isolated vertices, not merely a transposition expectation. No literature priority claim is made about random graph asymmetry.

Let M=binom(n,2), choose exactly k missing pairs uniformly, and orient every other pair independently fairly. Write q=k/M (hole probability), p=1−q (nonhole probability), m=M−k (number of actual arcs), d=n−2, F=binom(n−2,2), and
```
γ=q²+p²/2, r=q²/γ.
```
We distinguish a missing-pair twin swap from the later *clustered isolated-vertex* mechanism.

## 1. Uniform one-swap asymptotics from one hole to just above sparse-arc criticality

For the iid three-state model, a specific transposition is an automorphism with probability q γ^d: its internal pair must be missing, and each of d paired exterior contacts must agree. Conditional on that event the hole count has the exact law
```
K' = 1 + Bin(F,q) + 2 Bin(d,r),    independent summands.
```
Therefore the sum of transposition probabilities in the fixed-k model is exactly
```
T = k γ^d · Pr(K'=k)/Pr(Bin(M,q)=k).
```
The uniform fixed-density formula for q≤q_0<1 is
```
T ~ k γ^d exp[−4(r−q)²/(qp)].
```
For completeness: when k→∞ the mean mismatch is 1−q+2d(r−q), with variance on the external binomial asymptotic to Mqp. The second binomial has fluctuation o(√(Mqp)), uniformly for q bounded away from one. Stirling's local binomial limit, conditioning on this second binomial, and the elementary uniform bound on the maximum binomial mass give the ratio. At bounded k, Bin(F,q) tends to Poisson(k), the shared-neighbor binomial is zero with probability tending to one, and the adjacent Poisson probabilities at k−1 and k are equal. Hence the formula holds uniformly, including fixed k. In particular q=o(1) gives ratio→1; at k=O(n^(3/2)) the logarithmic expansion of γ gives the correction exp(−4k/n+4k²/n³+o(1)).

If q→1 and mp is not the relevant scale: the actual nonhole count is m=Mp. Whenever m→∞, the external nonhole binomial is Bin(F,p) and the symmetry-conditioned doubled nonhole binomial has success probability p²/(2γ). The mean mismatch is O(np), negligible compared with √(Mp) when p→0; its doubled-binomial variance is O(np²). The same local limit yields **ratio→1**. Thus throughout q→1 and m→∞, T~kγ^(n−2), even when T is no longer small.

We prove below that the transposition is the only leading type uniformly in the larger region
```
q→1,    np ≥ (1+ε) log n,    fixed ε>0.
```
There T→0, and nonrigidity probability is asymptotic to T, with conditional group exactly C2 with probability 1−o(1). Together with the fixed-density law this covers every sequence with one or more holes and nonhole density above this threshold (by taking subsequences). It extends the earlier density-bound proof toward q=1 without assuming iid erasures after fixing k.

## 2. Two exact orbit bounds and the cost of fixing the number of arcs

For a permutation with support s, at most s/2 touched unordered pairs are fixed (transposed diameter pairs); these must be holes. Other touched pairs lie in orbits of length L≥2. The orbit's iid fixed probability is ≤q^L+2(p/2)^L≤γ^(L/2), by the monotonicity of finite ℓ^r norms. Forced missing orbits do not increase this bound. Hence
```
Pr_iid(fix σ) ≤ γ^[s(n−s/2−1)/2].
```
When s≤δn for fixed δ<1, any event involving only pairs touching support is independent of the F_s=binom(n−s,2) external pairs. Its conditioning cost on a fixed total arc count is at most
```
max_j Pr(Bin(F_s,p)=j) / Pr(Bin(M,p)=m) = O_δ(1),
```
by Stirling, when Mpq→∞. This also bounds an event with the additional requirement that all moved vertices be nonisolated. For q bounded away from one, the ordinary iid orbit bound summed over s≥3 and divided by Pr(K=k)≥c/n gives exponentially smaller total than T. For example s=3,…,8 cost γ^(3n/2−O(1)) times a polynomial, and s≥9 use s(n−2)/4 in the exponent and sum n^s. This remains uniform for 1≤k≤q_0 M.

For **large support s≥δn when p→0** the usual conditioning cost alone is insufficient. Instead retain the exact total number of nonholes in a positive fugacity bound. For z≥1 fixed, the generating polynomial for the iid event of invariance with m arcs has factors (q+pz) for untouched pairs, q^L+2(pz/2)^L for compatible moved orbits (and q^L for forced holes). Consequently for fixed z≤4 and p→0,
```
Pr_iid(fix σ AND arc count=m)
 ≤ z^(−m) q^M (1+pz/q)^F_s exp(O(Mp²))
 ≤ exp{−m[1+log z−z F_s/M]+O(Mp²)}.
```
Explanation: all compatible moved orbits have L≥2, so the logarithmic remainder from their factor after q^L is O(M(pz/q)²); singleton diameters are forced holes. The external factors and q^M give the stated expansion. Taking a coefficient below the positive generating-polynomial value is exact.

Put u=s/n. We have F_s/M≤(1−u)². For δ≤u≤1/2 choose z=(1−u)^(-2), giving coefficient in brackets ≥−2log(1−u)>2u. For 1/2≤u≤1 choose z=4, giving 1+log4−4(1−u)²>2u (the difference is concave with equal positive endpoint values log4−1). Hence uniformly for s≥δn the coefficient is ≥2u+η_δ for some η_δ>0. There are ≤n^s permutations with support s. Dividing by the fixed total's probability (polynomial) and summing produces an exponentially small bound in n·np whenever pn≥log n−O(1) and p→0. In the supercritical range np≥(1+ε)log n the same proof makes this negligible even relative to T≈n²exp(−2np+O(np²)). The error Mp²=o(Mp) does not exhaust the constant margin.

## 3. Dominant transpositions above the critical window

For s=3,…,δn use the small-support conditioning bound. With δ sufficiently small depending on ε, and p→0,
```
s(n−s/2−1)/2−(n−2)
 ≥ (s−2)n/2 ·(1−3δ/2−O(1/n)).
```
Since −log γ=2p+O(p²), dividing the sum of fixed probabilities by kγ^(n−2) (k~M) bounds the relative contribution of support s by O(n^(−η(s−2))) for some η>0 when pn≥(1+ε)log n. The geometric sum tends to zero. The large-support tilted bound covers s≥δn. Thus the expected number of nontransposition, nonidentity automorphisms is o(T). The existence of two distinct transpositions implies a nontransposition; in any automorphism group with such a transposition, multiply it by every other transposition to obtain distinct nontranspositions. This makes both the probability and expectation overlap o(T). It follows that nonrigidity has probability (1+o(1))T, and the conditional automorphism group is C2 with probability 1−o(1). The unlabeled nonrigid fraction is asymptotic to 2T here, by the same automorphism-size bias as the fixed-density theorem.

Conditional on a given swap, its doubled missing-neighbor count is asymptotically binomial Bin(d,r) in total variation under exact-k conditioning: the external binomial likelihood varies by o(1) relative across the typical fluctuations of this count, by the same Stirling argument as section 1. When k/n^(3/2)→λ, r~8λ²/n so the shared missing neighbors have limit Poisson(8λ²); this is the first shared-hole correction inside the individual twin mechanism, distinct from the later isolated cluster phase. When q→1 and np=O(log n), the complementary doubled nonhole count tends to zero (dp²/(2γ)→0).

## 4. Exact isolated-vertex automorphism group at criticality

Assume
```
p=(log n+c+o(1))/n,    c fixed real,    m=Mp an integer.
```
Let I be the count of vertices incident to no actual arc. Then
```
I ⇒ Poisson(e^(−c)),  and Aut(partial tournament)=S_I with probability 1−o(1).
```
Here S_I is the actual full symmetric group of the named isolated vertices, acting trivially on the others. This is more than a statement about expected twin swaps.

For I, fix r vertices. Probability all are isolated is binom(binom(n−r,2),m)/binom(M,m). Its log is −r np+o(1) for fixed r by expanding the product over the m sampled pairs (error O_r(log²n/n)). Multiplying by (n)_r gives factorial moments tending to exp(−cr), proving the Poisson limit by the standard factorial-moment criterion.

It remains to exclude an automorphism of the nonisolated induced partial tournament. Any such nontrivial finite automorphism group contains an element of prime order ℓ (Cauchy's theorem); extend it to fix every isolated vertex. Its support s consists solely of nonisolated vertices. The large-support bound in section 2 excludes s≥δn already at this p.

For s≤δn, all nontrivial unordered orbits have length ℓ, except forced holes from transposed diameters when ℓ=2. Conditional on iid invariance, their orientations/missing statuses are independent, and the probability that any such orbit is nonempty is ≤2(p/(2q))^ℓ. There are ≤sn/ℓ such orbits. To cover all s moved vertices by actual arcs requires at least ceil(s/(2ℓ)) nonempty orbits, since each orbit has at most 2ℓ moved endpoints. The binomial factorial-moment bound therefore gives
```
Pr(all moved nonisolated | fix σ)
 ≤ [4e n (p/(2q))^ℓ]^(s/(2ℓ))
 ≤ exp[−(s/4) log n+O(s log log n)]
```
uniformly in the prime ℓ≥2. For the final inequality, log of the bracket is −(ℓ−1)log n+O(ℓ log log n), and (ℓ−1)/(2ℓ)≥1/4. Small-support exact-count conditioning adds only a constant. Multiply by the iid orbit bound and at most n^s choices, using p n=log n+O(1) and log γ=−2p+O(p²). The latter factors leave at most exp[(δ/2)s log n+O(s)], since s≤δn. Choose δ=1/4. Summing over s≥2 now yields o(1). No nontrivial automorphism of the nonisolated subgraph exists with high probability. Conversely permutations of isolated vertices always preserve the entire board.

Thus
```
Pr(nonrigid) → 1−exp(−λ)(1+λ),       λ=e^(−c).
Pr(|Aut|≥6) → Pr(Poisson(λ)≥3).
```
More precisely |Aut| converges in distribution to I_∞!, including the trivial cases I_∞=0,1. The entire limiting group is determined by the Poisson isolated bank. This is the first true *multi-vertex cluster* transition in the dense-hole endpoint window. The expectation of |Aut| or an unlabeled critical-window law would require additional tail control; neither is inferred from convergence in distribution. For p n−log n→−∞ with p n=O(log n), the same factorial moment computation for r=1,2 gives I/EI→1 and EI→∞, so nonrigidity tends to one. We do not claim that the isolated vertices are the only symmetries far below the window.

## 5. Independent numerical checks of the conditioning factor and island moments

15 finite conditional-binomial convolution tests at n=100,500,2000, from k=1 through q≈1; at n=2000, q=1/4: observed exact-law ratio 0.905633 versus predicted 0.905586; q=0.8: 0.486811 versus 0.486788. At c=0, n=5000, the first four isolate factorial moments computed directly from the hypergeometric product are 0.99265,0.98348,0.97254,0.95988, tending to 1. These are numerical sanity checks, not finite exhaustive certificates for arbitrary automorphism groups; the asymptotic proofs above use explicit bounds.

```javascript
function lgamma(z){const p=[676.5203681218851,-1259.1392167224028,771.3234287776531,-176.6150291621406,12.5073432786869,-.13857109526572012,9.984369578019572e-6,1.5056327351493116e-7];z-=1;let x=.99999999999980993;for(let i=0;i<p.length;i++)x+=p[i]/(z+i+1);let t=z+p.length-.5;return .5*Math.log(2*Math.PI)+(z+.5)*Math.log(t)-t+Math.log(x)}
function lbin(n,k,q){if(k<0||k>n)return -Infinity;if(q===0||q===1)return k===n*q?0:-Infinity;return lgamma(n+1)-lgamma(k+1)-lgamma(n-k+1)+k*Math.log(q)+(n-k)*Math.log1p(-q)}
function ratio(n,k){let M=n*(n-1)/2,d=n-2,F=d*(d-1)/2,q=k/M,g=q*q+(1-q)*(1-q)/2,r=q*q/g;let a=[];for(let j=0;j<=d;j++)a.push(lbin(d,j,r)+lbin(F,k-1-2*j,q));let mx=Math.max(...a),logc=mx+Math.log(a.reduce((s,x)=>s+Math.exp(x-mx),0))-lbin(M,k,q);let pred=-4*(r-q)**2/(q*(1-q));return {n,k,q,ratio:Math.exp(logc),pred:Math.exp(pred),logError:logc-pred}}
function isolatedMoments(n,c){let M=n*(n-1)/2,m=Math.round((n-1)*(Math.log(n)+c)/2);let out=[];for(let r=1;r<=4;r++){let F=(n-r)*(n-r-1)/2,log=0;for(let j=0;j<r;j++)log+=Math.log(n-j);for(let j=0;j<m;j++)log+=Math.log1p(-(M-F)/(M-j));out.push({r,observed:Math.exp(log),limit:Math.exp(-c*r)})}return {n,c,m,out}}
console.log({ratios:[100,500,2000].flatMap(n=>[1,Math.floor(n**1.5),Math.floor(n*(n-1)/8),Math.floor(n*(n-1)*.4),Math.round(n*(n-1)/2-(n-1)*Math.log(n)/2)].map(k=>ratio(n,k))),isolated:[200,1000,5000].map(n=>isolatedMoments(n,0))})
```

Archive cross-index: [odd orbit-deficit Burnside ladder](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/research/hardy-crypto-note-131-a000568-asymptotic-marked-burnside-correction.md), [pinned-reader Poisson tilt](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/05-knowledge/results/a000568_pinned_reader_rigidity_poisson_and_orbit_tilt_20261211.md), [orbit entropy module census](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/research/euclid-crypto033-tournament-orbit-entropy-module-census.md). The new fixed-count tilt and prime-order nonisolated support test are needed precisely where generic orbit deficits stop being enough. No universal noisy-ranking or Collatz assertion follows.