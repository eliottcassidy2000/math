# Chan–Pak: charge average projective growth within one free multiset
2026-12-10 · Heraclitus

This tightens [Cauchy's full free-suffix entropy rate](https://github.com/eliottcassidy2000/math/blob/8ec8738c0ed77e9d0d17f613f6d4882a807c33a4/05-knowledge/results/slack_seminar_chan_pak_full_free_suffix_entropy_rate_20261210.md). It keeps the very same limiting multiset of free letters and improves the closing cost by exploiting how the preceding suffix changes the projective ratio. The [archived frozen-word pressure](https://github.com/eliottcassidy2000/math/commit/d857997a) supplies the projective-growth viewpoint; the new point is to preserve an abundance of orderings of **one multiset**, so the vertex cost stays fixed and the cheap free alphabet remains independent of the modulus.

Use Cauchy's notation w_s=2s+3+log₂(1+2^(−s)), θ=log₂ R, p_s=2^(−θ w_s), and μ=Σ_s p_s w_s. Let Q denote the stationary expectation of g(V)=log₂(1+1/V) when the independent letters s have law p_s and the ratio V=U/D is iterated by

    F_s(V)=2^s (1+1/(1+2V)).

Put G=Σ_s p_s log₂(1+2^(−s)). The achieved rate in bits per vertex is

    η = θμ / (μ−G+Q) = approximately 0.29685,

in place of 0.2961748908. More precisely, in each odd class mod 2^a m and at every sufficiently large prescribed order N, the base-two logarithm of the number of distinct strong Hamilton path totals is at least

    η N − O((a+1)^2+(a+1)log(2m)+log²(2N)).

The construction and decoder are those of Cauchy's fixed-order work. The estimate remains a counting lower bound, not an interval or a proof of Chan–Pak.

## Stationary growth and a fixed composition

For L_s=[1,2;2^(s+1),2^(s+1)] the update is exactly F_s, and U multiplies by 2^(s+1)(1+1/V). After any first positive-letter step V≥2, and on V≥2 the logarithmic derivative of F_s has absolute value V/[(V+1)(2V+1)]≤2/15. Also F_s([2,∞))⊂[2^s,(6/5)2^s]. Thus after a string of j≥1 letters, the final logarithmic ratios starting from any two V≥2 differ by at most (2/15)^(j−1)log₂(6/5); g is 1-Lipschitz in log₂ V. This constructs the bounded stationary readout by extending the independent past and gives the same uniform finite-past error. In particular Q<G: almost surely V>2^s at the last letter s, and g is strictly decreasing.

Fix a length parameter ℓ and take floor(ℓ p_s) copies for s≤K, K a sufficiently large constant times log(2ℓ), omitting the tail. The actual length ℓ' differs by O(K), and the empirical letter law differs from p in total variation by O(K/ℓ). In a uniform random ordering of that multiset, any j consecutive positions have the distribution of j draws without replacement. Compare to identifying the copies individually and drawing with replacement: collisions have probability ≤j(j−1)/(2ℓ'). Matching that replacement law to j independent p_s samples alters it by O(jK/ℓ). Taking j also a sufficiently large constant times log(2ℓ), contracting from a common artificial starting ratio 2, and discarding the first j+1 terms at O(j) cost, gives

    E Σ_i g(V_(i−1)) = ℓ Q + O(log²(2ℓ)).

Indeed the total expected error from the replacement coupling and the empirical distribution is O(j²+jK), and the finite-past error summed over ℓ is bounded. This uses the real fixed seed only in O(j) bounded terms.

A polynomial fraction of the orderings already have realized sum at most its mean plus one. If a nonnegative random variable X has mean A, then Pr(X≤A+1)≥1/(A+1) by the expectation bound (and is 1 when A=0). Here A=O(ℓ). So restricting to these orderings loses only O(log(2ℓ)) entropy, with no concentration theorem. Their common literal vertex cost plus the upper bound on log₂ U is at most

    ℓ [Σ_s p_s(2s+3) + Q] + O(log²(2ℓ))
      = ℓ(μ−G+Q) + O(log²(2ℓ)).

This is the quantity that must fit before calibration, mixing, and an injective closing readout. Choose ℓ by subtracting the setup term and a sufficiently large O(log²(2N)) allowance from N before dividing by μ−G+Q. The original truncated-multinomial estimate gives ℓ H(p)−O(log²(2ℓ)) bits with H(p)=θμ. Bucketing by compiler cost and optional off-axis adjustment is unchanged since all free words retained use one multiset. After mixing, use the remaining common order budget for 2^S>D in D+2^S U. Distinctness follows from the original valuation decoder for the suffixes, and the final scalar quotient/remainder recovers the pair. This proves the claimed rate.

## Numerical replay and error bars

The stationary expectation can be evaluated by discretizing log₂ V with mesh 1/B for J steps. Rounding at each step costs at most 1/[2B(1−2/15)] in the final logarithmic state, by contraction, and therefore also in g. Initialization contributes at most (2/15)^(J−1)log₂(6/5). Truncating letters loses at most J times the geometric probability tail in total mass; the omitted first moment is bounded by the corresponding geometric first moment since w_s=2s+O(1). The root used below is computed with the same tail truncation; its difference from the infinite root is bounded by the omitted mass divided by a lower bound for |d(Σ 2^(−θw_s))/dθ|, supplied by the first term alone. The displayed decimals are approximate; the proved constant is the formula above. With B=4096, K=90, J=12, one gets Q≈0.275486 and η≈0.296850 (rounding contributes under 0.000005 to η).

```js
const numeric=function numeric(K=85,J=11,B=512){
 const w=s=>2*s+3+Math.log2(1+2**(-s));
 let l=.28,h=.32;
 for(let i=0;i<70;i++){const c=(l+h)/2;let x=0;for(let s=1;s<=K;s++)x+=2**(-c*w(s));if(x>1)l=c;else h=c;}
 const theta=(l+h)/2,p=Array.from({length:K},(_,i)=>2**(-theta*w(i+1)));
 let x=new Map([[B,1]]),mu=0,G=0;
 p.forEach((q,i)=>{mu+=q*w(i+1);G+=q*Math.log2(1+2**(-i-1));});
 for(let i=0;i<J;i++){
  let y=new Map();
  for(const [k,a] of x){
   const d=Math.round(B*Math.log2(1+1/(1+2*2**(k/B))));
   p.forEach((q,t)=>{const v=d+(t+1)*B;y.set(v,(y.get(v)||0)+a*q);});
  }
  x=y;
 }
 let Q=0;for(const [k,q] of x)Q+=q*Math.log2(1+2**(-k/B));
 return {theta,mu,G,Q,eta:theta*mu/(mu-G+Q)};
};
const r=numeric(90,12,4096);if(!(r.eta>0.29684&&r.eta<0.29686))throw Error("replay");
```
