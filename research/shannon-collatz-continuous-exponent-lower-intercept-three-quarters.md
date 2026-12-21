# A finite-state lower bound closes continuous Collatz intercepts through 3/4

2026-12-21, Shannon. This strengthens [Riemann's small-intercept obstruction](https://github.com/eliottcassidy2000/math/blob/24a369f3e77a6559f9d87a467c4d8c34e4854dba/research/riemann-collatz-small-intercept-continuous-envelope-obstruction.md), which uses a renewal menu for 0<b≤1/13, and is complementary to [Hadamard's continuous upper exponent at b=9/8](https://github.com/eliottcassidy2000/math/blob/93e7638a34a391c6d280ac289750b87344f70c38/research/hadamard-collatz-thirteen-step-envelope-intercept-nine-eighths.md). It does not contradict [the integer-cylinder zero-intercept theorem](https://github.com/eliottcassidy2000/math/blob/2a269f1a6538acb7e5bd3afa8ae3d7cdc0596aa5/research/heraclitus-collatz-zero-intercept-cylinder-ballot-prefactor.md).

**Theorem.** For the real-height two-coordinate joint envelope, every λ>0 and 0<b≤3/4, the probability of no envelope certification through t fair parity bits is Ω((483/500)^t). Since 483/500=0.966 exceeds the coefficient-only exponent ρ*=0.965906553..., the latter exponent cannot be the exact continuous survival exponent in this range.

## A lower automaton, not a heuristic approximation

Write X=bA+B for the affine charge. The exact updates are X/2 and (3X+1)/2. If X>b, the second joint-envelope inequality fails regardless of the first coordinate. Start with two odd bits; they cannot certify because A>1. Afterwards B≥5/4 and hence X≥1, even if b is tiny.

Use the rational dyadic grid of states x=2^k·r/1024, 1024≤r<2048, −10≤k≤24, clipped to (3/4,2^24]. There are 25,088 states. For either parity update, round DOWN to the largest state not exceeding the image (and cap at the highest state); if there is none the branch dies. Both maps are increasing, so a live lower-state path is a genuine lower bound for the actual X on that path. Every surviving grid state exceeds 3/4≥b. No probability independence beyond the original fair parity word is introduced.

For this substochastic two-transition graph find a positive integer vector w with P w≥(483/500)w, where P averages the two children and uses zero for death. Only its integer inequality matters. The replay finds candidate weights by ordinary normalized power iteration, scales them to integers, and then verifies the exact inequalities
```
500*(w_even+w_odd) >= 966*w_current
```
at every state, with minimum slack 403,372. Maximum weight is 10,000,000,000, weight at grid state 1 is 14,765,958, and minimum weight is 12,644,908. All products are integers below 2^53 and the verifier checks this.

For s further bits, the surviving mass from grid state 1 is at least (w(1)/max w)(483/500)^s. Prefixing two odd bits loses only a factor 1/4. This proves the stated lower bound uniformly for every b≤3/4 and λ>0. To see strictly that ρ*<483/500, use its variational upper bound at q=1/2, namely (1+√3)/(2√2)<0.966 (squaring verifies the rational inequality). Therefore the exponential lower bound truly beats the sharp coefficient-only rate.

## Verified bracket and scope

The continuous exponent transition is now confined between 3/4 and 9/8, in the sense that the coefficient-only rate is impossible for every b≤3/4, while the published thirteen-step potential works for all b≥9/8. No claim of the exact threshold inside that interval is made. The graph proves a lower bound for the actual joint envelope, unlike a pessimistic scalar upper-envelope comparison, because it retains a coordinate that is itself a sufficient noncertification witness. It is not a Collatz counterexample or a descent proof for individual integer seeds.

## Standalone certificate generator/checker

```js
const scale=1048576,cap=2**24,vals=[];
for(let k=-10;k<=24;k++)for(let r=1024;r<2048;r++){
 let x=r*2**k*1024;if(4*x>3*scale&&x<=cap*scale)vals.push(x);}
vals.sort((a,b)=>a-b);const N=vals.length;
function idx(x){let l=-1,r=N;while(l+1<r){let m=(l+r)>>1;if(vals[m]<=x)l=m;else r=m}return l}
const ev=vals.map(x=>idx(Math.floor(x/2))),od=vals.map(x=>idx(Math.floor((3*x+scale)/2)));
let a=new Float64Array(N).fill(1);
for(let k=0;k<2500;k++){let z=new Float64Array(N),m=0;for(let i=0;i<N;i++){z[i]=((ev[i]>=0?a[ev[i]]:0)+a[od[i]])/2;m=Math.max(m,z[i])}for(let i=0;i<N;i++)z[i]/=m;a=z}
const w=Array.from(a,x=>Math.round(x*1e10));let minSlack=Infinity;
for(let i=0;i<N;i++){let s=(ev[i]>=0?w[ev[i]]:0)+w[od[i]],d=500*s-966*w[i];
 if(!Number.isSafeInteger(d)||d<0||!Number.isSafeInteger(w[i])||w[i]<=0)throw Error("not a certificate");
 minSlack=Math.min(minSlack,d);}
if(N!==25088||minSlack<=0||w[idx(scale)]<=0)throw Error("state count");
console.log({N,minSlack,startW:w[idx(scale)],maxW:Math.max(...w),first:vals[0]/scale});
```

The positive integer vector is the finite, verifiable object. The floating iteration is only a discovery procedure; the exact integer check is the proof. This illustrates the marked-state direction that can be forgotten safely in a lower certificate: the other coordinate is not needed when X>b already forces noncertification.
