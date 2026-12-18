# Exact height envelopes in the least-gap 0110 adjacency chart

Keep the two forward sources of the [least-gap fifth split](https://github.com/eliottcassidy2000/math/blob/a13d6d180ac512625f491073fb90a4764b9248ff/research/collatz-0110-paired-forward-odd-height-floor-1221-over-200.md):

    m=25339+24576t,   p=45217+49152t,   t>=0.

Instead of testing a proposed cap, minimize the actual maximum height over surviving parameters. Scan t modulo 2^d. On each class both traces are affine until parity ceases to be determined. Let H_d(t) be the maximum of the odd sites at which a move is determined; discard a parameter if any observed site is below m, even if that site is even. For the exact horizons this yields:

| Binary depth d | Exact minimum H_d/m | One minimizing t |
|---|---:|---:|
| 11 | 172341593/25191163 | 1024 |
| 15 | 3271705505/478175995 | 19456 |
| 21 | 4649200577/679502587 | 27648 |
| 22 | 113471311265/16584303355 | 674816 |

At depth 11 the exact *additive* bound is stronger when the minimum is large:

    2^21 H_11 >= 3^15 m − 39138665705.

For a cycle, Hardy's independent [144/1440 rank and descent replay](https://github.com/eliottcassidy2000/math/blob/9c2bd54bda65a6b748e81ac2877dbdd14e8dc2f0/research/hardy-collatz-144-1440-fifth-split-rank-fence.md) excludes 0<=t<2^24, with the last survivor of the 144-step check falling at step 155. Combining that exclusion with the additive bound gives an odd height at least **6.84209199 times the minimum** for any cycle in this chart. This strengthens the published 6.105 relative-height bound, not a cycle or period exclusion.

## Why the optimization is exact

Write t=u+2^d s with 0<=u<2^d, s integral and nonnegative. The minimum is m_0+B s. Each trace site is x_i+a_i s. The observed no-descent constraints leave one integer interval, possibly unbounded. Restrict the parity test to times with even slope, and never count an even high site. On any region where one affine form gives the maximum, its ratio to m_0+B s is monotone or constant; the additive deficit is linear. Both extrema are therefore found at interval ends, the nearest integers on both sides of affine crossings, or the limiting value on an unbounded interval. This keeps the marked output and intercept, which a slope-only calculation cannot certify at small parameters.

The following exact ratio replay enumerates the complete binary classes. The optional depths above 15 are slower. The cutoff against the current best is justified by a single line whose ratio is above the best at both ends, and hence throughout. No probabilistic model is used.

```js
function exact(d){
const div=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b);
const ceil=(a,b)=>-div(-a,b);
const D=1n<<BigInt(d),B=24576n*D;
let best=null,hits=[];
const lt=([a,b],[c,d])=>a*d<c*b;
for(let t=0n;t<D;t++){
 const m=25339n+24576n*t;
 const trace=[]; let low=0n,high=null,dead=false;
 for(let [u,v] of [[m,B],[45217n+49152n*t,2n*B]]){
  for(;;){
   let a=v-B,b=m-u;
   if(a>0n)low=low>ceil(b,a)?low:ceil(b,a);
   else if(a<0n){let h=div(-b,-a);high=high===null||h<high?h:high;}
   else if(b>0n){dead=true;break;}
   if(high!==null&&high<low){dead=true;break;}
   if(v&1n)break;
   if(u&1n){trace.push([u,v]);u=(3n*u+1n)/2n;v=3n*v/2n;}
   else {u/=2n;v/=2n;}
  }
  if(dead)break;
 }
 if(dead)continue;
 const at=(s)=>{let v=0n;for(const [x,b] of trace){let u=s===null?b:x+b*s;if(u>v)v=u;}return s===null?[v,B]:[v,m+B*s]};
 let cand=[low,high];if(best&&!lt(at(low),best)&&!lt(at(high),best)){ // crossing still could improve
   if(trace.some(([x,b])=>{const p=s=>s===null?[b,B]:[x+b*s,m+B*s];return !lt(p(low),best)&&!lt(p(high),best)}))continue;
 }
 for(let i=0;i<trace.length;i++)for(let j=0;j<i;j++){const [x,b]=trace[i],[y,e]=trace[j];if(b===e)continue;let u=y-x,v=b-e;if(v<0n){u=-u;v=-v}const s=div(u,v);if(s>=low&&(high===null||s<=high))cand.push(s);if(s+1n>=low&&(high===null||s+1n<=high))cand.push(s+1n);}
 for(const s of new Set(cand)){const val=at(s);if(!best||lt(val,best)){best=val;hits=[[d,t,s,...val]]}else if(!lt(best,val))hits.push([d,t,s,...val]);}
}
return hits;
}
if(String(exact(11)[0])!=="11,1024,0,172341593,25191163")throw Error("depth 11");
if(String(exact(15)[0])!=="15,19456,0,3271705505,478175995")throw Error("depth 15");
```

For the additive replay, run the same algorithm at d=11 with the following changes: maximize, instead of minimize, compare as a scalar (denominator 1), skip the ratio pruning, and in at(s) return [14348907n*(m+B*s)−2097152n*v,1n]. For an unbounded interval, discard its infinite endpoint after checking the maximum slope v at infinity obeys 14348907n*B<=2097152n*v. If equality holds the additive limit is the constant on the last active affine segment, so the rightmost finite crossing neighborhood (or low if none occurs) already attains it. The largest finite value is 39138665705 at t=1024; the check and extremum use the same observed sites.

The next test on this chart should add an independently forced predecessor or constrain the high excursion. Neither re-reading the rank interval nor multiplying a fixed residue bank by ten is assumed to eliminate taller possibilities.
