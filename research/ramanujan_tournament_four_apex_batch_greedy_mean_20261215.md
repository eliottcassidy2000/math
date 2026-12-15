# Four-apex rectangles lower the clean mean below 0.554 queries per arc

The [two-apex reconstruction](https://github.com/eliottcassidy2000/math/commit/4cf11764f7c9106bab01549e333ccf8805c8cb7b) beats the single-star mean using 2×4 contact blocks. Four apices and four old labels give a simple improvement without optimizing the entire decision tree. On uniformly independent orientations the exact counted mean of the displayed 4×4 policy is 580377/65536 queries per 16 arcs. Thus full labeled reconstruction has the upper bound
```
(580377/1048576) * binom(n,2) + O(n)
```
in expectation, coefficient approximately 0.553491. At most one exact integer query is used, in the [five-label seed](https://github.com/eliottcassidy2000/math/commit/221f691393e591fd4a8600339b19f80659daf5d6). This is a reproducible upper bound, not a local or global optimum.

## Available probes and how to lift them

Keep three old anchor vertices apart from the 4×4 rectangles. For each of the four apices, learn its three anchor contacts by the three pair sums. Their sums are known exactly because the two unknown bits sum to at most two. Learn each of the six mutual apex arcs from a seam against two distinct anchors, where the other three arcs are now known.

Within a cross block every single bit, every sum of two bits, and every 2×2 rectangle sum modulo four is one legal mod-four seam read:
- A single bit uses two anchors for the remaining known arcs. In a common-row pair use one old anchor on the apex's duad; in a common-column pair put the two apices opposite that column and one anchor.
- For different rows and columns, the two unknown bits can face each other across the opposite duads, leaving one known old-old and one known new-new arc.
- For a full rectangle put both apices in one duad and both old vertices in the other.
In each case subtract the already known arc contributions from the reported residue. A mod-four rectangle intentionally keeps 0 and 4 indistinguishable and the policy respects that.

Recursively choose the informative query minimizing Σ c_i log₂ c_i for its child sizes, ties in query enumeration order. The policy terminates because singleton probes distinguish any two remaining assignments. Its cost is evaluated by *exact* integer leaf counts over all 65,536 bit patterns; logarithms only choose the deterministic policy, not the measured average. An integer-score-only variant replacing c log₂ c by c² gives total 581154 and coefficient 0.554232, so a comparable bound does not depend on logs or floating tie decisions.

When inserting four apices, partition the nonanchor old labels into blocks of four. The anchor/internal preparation and leftover labels cost O(1) per insertion. Conditional on that information, all 4×4 block bits remain uniform. A final group of fewer than four apices costs O(n) by singleton reads. These charges give the stated coefficient without a hidden assumption on reconstructed orientations.

## Replay
```js
function run(r,s){const n=r*s,N=1<<n,Q=[];for(let i=0;i<n;i++){Q.push(1<<i);for(let j=i+1;j<n;j++)Q.push((1<<i)|(1<<j));}for(let a=0;a<r;a++)for(let b=a+1;b<r;b++)for(let x=0;x<s;x++)for(let y=x+1;y<s;y++)Q.push((1<<(a*s+x))|(1<<(a*s+y))|(1<<(b*s+x))|(1<<(b*s+y)));const pc=x=>{let z=0;while(x){x&=x-1;z++;}return z;},T=Q.map(m=>Uint8Array.from({length:N},(_,x)=>pc(x&m)%4));
function f(A){if(A.length<2)return 0;let best,score=Infinity;for(let v of T){let R=[[],[],[],[]];for(let x of A)R[v[x]].push(x);if(R.some(B=>B.length===A.length))continue;let t=R.reduce((a,x)=>a+(x.length?x.length*Math.log2(x.length):0),0);if(t<score){score=t;best=R}}return A.length+best.reduce((a,x)=>a+f(x),0)}
let z=f(Array.from({length:N},(_,i)=>i));return {r,s,total:z,per:z/(r*s*N)}
}
const x=run(4,4);
if(x.total!==580377)throw Error(JSON.stringify(x));
console.log(x);
```
