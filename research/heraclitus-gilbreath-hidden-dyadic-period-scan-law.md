# Detecting a hidden aligned period despite near-full local fairness

The [intrinsic de Bruijn guard](https://github.com/eliottcassidy2000/math/blob/a56aa0894ed3d3d59da22507d14e1189614efb77/research/gilbreath-two-term-local-normality-intrinsic-debruijn-guard.md) can keep all its specified short-window word tests relatively fair while carrying an exact dyadic period at the marked endpoint. Here is a short, deliberately nonlocal test for that period, its exact false-positive law, and a sharp information threshold in a hidden-copy model. These are synthetic and fair-bit comparisons, not estimates for consecutive primes.

## A common reference does not force dependence in this particular scan

Take r newest raw gap parities as word R. For H candidate dyadic lags, select an r-bit word W_j at each lag, with all H+1 windows disjoint. This is automatic when the smallest lag is at least r. In one independent fair tape, conditional on R, the H distances d_H(R,W_j) are independent Bin(r,1/2), with a conditional law that does not depend on R. Thus even unconditionally the distances are independent. The probability that some candidate is within e flips is exactly

    1 − (1 − p_(r,e))^H,       p_(r,e) = 2^(−r) sum_(i=0)^e binom(r,i).

If e is fixed and H grows, the threshold is r=log₂ H+e log₂ log₂ H+O(1): below it by a diverging amount there is a false match with probability tending to one; above it by a diverging amount there is none with probability tending to one. More generally the number of hits is Bin(H,p_(r,e)), with Poisson limit when H p_(r,e) tends to a positive finite constant.

On the synthetic tape, let A be the dyadic coding period of the latest plateau. Each candidate lag that is a multiple of A and stays inside the periodic suffix gives an exact match. The [zero-strip analysis](https://github.com/eliottcassidy2000/math/blob/266c296d641171bfb8200ea800094851e68b7e7b/research/gilbreath-local-normality-vanishing-cube-tests-before-pulse.md) verifies that suffix explicitly; the guard improvement leaves it intact. With at most e adversarial raw flips in the observed bits, a matching pair now has distance at most e. Against a fair tape with the same adversary, false acceptance is possible exactly when the originally smallest distance is at most 2e: one change alters at most one disagreement for a fixed pair, and a chosen pair can be brought to threshold by repairing that many disagreements. Use p_(r,2e) in the same exact scan formula.

The period exponent is between about L/2 and L+O(1), where L=log₂ log n, by the guard schedule. Thus a scan over H=O(L) dyadic lags contains the true period, fits well inside the available periodic suffix, and uses only r=O(log₂ L) bits per word for any fixed error budget. This is much smaller than the tested contiguous local word width, but the spacing of the selected copies matters. There is no assertion that these distances are binomial on primes.

## The sharp threshold is not merely a union-bound artifact

Consider this finite null/alternative experiment. Under Q the reference and all H candidates are independent uniform r-bit words. Under P choose an unknown index uniformly and make its candidate an exact copy of the reference, leaving every other word fair and independent. Let K count the exact matches, and write p=2^(−r), lambda=Hp. The pointwise likelihood ratio is K/lambda: for any fixed candidate, replacing it by the reference multiplies the null density by p^-1 on its match event and by zero otherwise. Hence K contains all available information for testing this particular alternative. Under Q it is Bin(H,p), and under P it is 1+Bin(H−1,p). In particular

    TV(P,Q) = (1/2) E_Q |K/lambda−1|.

If lambda tends to infinity this is at most 1/(2 sqrt(lambda)) by the binomial variance and Cauchy–Schwarz. If lambda tends to zero, the event K>0 has P-probability one and Q-probability tending to zero. When lambda tends to c>0 with H tending to infinity, the two count laws converge in total variation to Poisson(c) and 1+Poisson(c) (pointwise convergence and total mass one suffice). Their total variation is exactly the largest point mass of Poisson(c), since the differences between successive terms telescope on the increasing and decreasing sides of its unimodal mass function. This gives the full critical transition for r=log₂ H+O(1), not just the first union-bound threshold.

The alternative in the last paragraph has exactly one *planted* copy, which can coincide with other matches by chance. The periodic tape may give many deterministic copies. The lower bound is for the stated hidden-copy experiment, not a claim that every simpler periodic alternative is equally hard. This addresses the gap between contiguous local fairness and named-rank alignment without transferring a fair probability to prime gaps.

## Exact first census: matches cluster on prime ranks

Take the half-gap parity between consecutive odd primes through 1,000,000, with r=16 and lags 16,32,...,2048, and require all addresses to be present. Among 76,433 endpoints, 20 give an exact match, with no endpoint matching two of the tested lags. But these are only five lag-specific episodes. Lag 128 supplies 14 consecutive matched endpoints, from prime 642149 to 642281; lag 16 supplies two singleton episodes, and lags 64 and 512 one two-endpoint episode each. The prime scan has 206 endpoints at distance at most one and 1658 at distance at most two over the same eight lags.

In the fair tape the expected number of matched endpoints (counting the union over lags at each endpoint) is 9.3297019, from the fixed-endpoint law. For a single lag, the sequence z_i=x_i XOR x_(i−lag) is itself a string of independent fair bits: expose x in chronological order and each output has a new fair pivot. Consequently a lag-specific episode begins with one nonzero z followed by 16 zeros, except at the first observed window. The expected sum of the eight lag-specific episode counts is 4.6651611. No independence between the scans at different lags is needed for these expectations. The excess in the endpoint count here is concentrated in one episode; this is a finite observation, not an iid test or a conclusion about prime tails.

The census was checked by packed 16-bit XOR/popcount and by direct bitwise comparison for the exact matches. Replay the direct count with:
```js
const N=1000000, bad=new Uint8Array(N+1), p=[];
for(let n=2;n<=N;n++) if(!bad[n]){
  if(n>2)p.push(n);
  if(n*n<=N) for(let k=n*n;k<=N;k+=n)bad[k]=1;
}
const x=p.slice(1).map((q,i)=>((q-p[i])/2)&1);
const counts=[0,0,0], episodes=[];
const lag=Array.from({length:8},(_,j)=>16<<j);
const old=Array(8).fill(-2);
for(let i=2063;i<x.length;i++){
  let m=16;
  for(let j=0;j<lag.length;j++){
    let h=0;
    for(let k=0;k<16;k++)h+=x[i-k]!==x[i-k-lag[j]];
    m=Math.min(h,m);
    if(!h){
      if(old[j]!==i-1)episodes.push([lag[j],p[i+1],p[i+1],1]);
      else {
        const row=episodes.findLast(v=>v[0]===lag[j]);
        row[2]=p[i+1];row[3]++;
      }
      old[j]=i;
    }
  }
  for(let e=0;e<=2;e++)if(m<=e)counts[e]++;
}
console.log({eligible:x.length-2063,counts,episodes});
```
