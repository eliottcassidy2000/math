# The dyadic cost of the two-panel Mondrian grammar

This strengthens the [three-spine census](https://github.com/eliottcassidy2000/math/blob/25c5a31ff01e288833eac033989b5e4638f87aa6/research/mondrian-two-24-panels-alternating-spines-all-counts.md) in a different direction: minimize the exponent of 2 in the clearing side, not the side itself. It also gives an asymptotic lower bound, regardless of the odd-prime optimizations or whether some shapes collide.

## Uniform bound

For a rational unit square with N equal-area tiles, put d=v₂(L), where L clears the side lengths. If a width has valuation e, its height has valuation −v₂(N)−e. Thus every width valuation lies in [−d,d−v₂(N)].

At a vertical cut taking j tiles to j+1, all pre-existing normalized widths are multiplied by j/(j+1). At a horizontal cut, a new strip has normalized width 1. In an alternating spine all vertical valuation changes have one sign. In any run of m consecutive vertical cuts within it, their absolute sum is at least m+v₂(m!): the even members of the adjacent pairs (j,j+1), divided by 2, are m consecutive integers. Consequently the width valuations of the first and last horizontal strips in a k-cut spine differ by at least 2m−s₂(m) with m≥floor(k/2)−1 (take m≥0). Every ancestor cut scales these two strips by the same factor. Each inner spine therefore has length at most 2d+O(log N).

On the outer spine there is no ancestor scaling. The first horizontal strip has final width valuation of absolute value at least 2m−s₂(m), because its initial valuation is zero and all subsequent vertical changes have one sign, including a possible trailing vertical cut. Hence the outer spine has length at most d+O(log N). The total is N−48, so **d≥(N−48)/5−O(log N)**. In particular, the dyadic part of every clearing side in the two-panel full-cut grammar grows exponentially in the count. This is not a lower bound for arbitrary Mondrian squares or for balanced trees with more panels.

## Exact small cases

Exhaustive labeled census; the middle column keeps even invalid shape collisions, in order to isolate the cost of admissibility.

| N | Min d before excluding shape collisions and squares | Min d after | Labeled marked candidates attaining the latter |
|---|---:|---:|---:|
| 49 | 4 | 8 | 16 |
| 50 | 5 | 8 | 4 |
| 51 | 4 | 5 | 20 |
| 60 | 5 | 6 | 8 |
| 70 | 5 | 8 | 4 |
| 81 | 8 | 8 | 36 |

At 51 the minimum integer side 122,522,400 from the earlier census also attains the dyadic optimum, with v₂=5. For 49 and 50 the dyadic optimum is 8. This is one exact explanation of a factor-eight swing from the gluing choice alone, not a claim that the odd factors are fixed. The analogy to the marked lattice and Fibonacci addresses is that a ledger of just local scales does not certify the glue: the combination with the width/inverse-width collision test determines which low-cost charts actually survive.

## Replay

Read the CSV from [the original panel](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv) into the variable `csv`. Then run:

```js

const rr=csv.trim().split(/\n/).slice(1).map(l=>l.split(",").map(BigInt));
function gcd(x,y){while(y)[x,y]=[y,x%y];return x}
function R(x,y=1n){let g=gcd(x,y);return [x/g,y/g]}
function M([a,b],[c,d]){return R(a*c,b*d)}
function v(x){let s=0;while(x%2n===0n){s++;x/=2n}return s}
function val([x,y]){return v(x)-v(y)}
function extend(W,n,k,b){W=W.slice();for(let j=0;j<k;j++){let h=BigInt(n+j+1);if((j%2)^b) W.push(R(1n));else W=W.map(w=>M(w,R(h-1n,h))).concat([R(1n,h)])}return W}
let pn=[rr.map(r=>R(r[3],16128n)),rr.map(r=>R(r[4],13200n))];
function distinct(w,N){let t=new Set();for(let u of w){if(t.has(u.join("/")))return false;t.add(u.join("/"))}return w.every(u=>!t.has(R(u[1],u[0]*BigInt(N)).join("/")))}
function search(N){let r=N-48, best=1e9, bestRaw=1e9, gs=[];let B=Array.from({length:r+1},(_,k)=>[0,1,2,3].map(u=>extend(pn[u>>1],24,k,u&1)));for(let a=0;a<=r;a++)for(let b=0;b<=r-a;b++)for(let j=0;j<2;j++)for(let A=0;A<(a?4:2);A++)for(let C=0;C<(b?4:2);C++)for(let O=0;O<(a+b===r?1:2);O++){let x=B[a][a?A:A*2],y=B[b][b?C:C*2], k=r-a-b, n=48+a+b;let w=j?x.concat(y):x.map(u=>M(u,R(BigInt(24+a),BigInt(n)))).concat(y.map(u=>M(u,R(BigInt(24+b),BigInt(n))))); w=extend(w,n,k,O); let z=w.reduce((m,u)=>{let e=val(u);return Math.max(m,-e,v(BigInt(N))+e)},0);bestRaw=Math.min(z,bestRaw);if(z>best)continue;if(distinct(w,N)){if(z<best){best=z;gs=[]}gs.push([a,b,k,j,A,C,O]);}}return [N,bestRaw,best,gs.length,gs[0]]}

for(let N of [49,50,51,60,70,81]) console.log(search(N));
```
