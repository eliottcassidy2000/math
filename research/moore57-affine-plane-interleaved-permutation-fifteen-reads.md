# Two affine-plane banks decode the residual permutation in fifteen reads

2026-12-16. Conditional readout model, not an assertion that either affine-plane bank occurs in Moore-57. The [22-read construction](https://github.com/eliottcassidy2000/math/blob/648fbf2be1dae283d393b42440847dc74d18f931/research/moore57-affine-plane-packet-overlaps-permutation-22-reads.md) finishes one row at a time. Put the same nine-point affine plane on **both** shores, including a private anchor for each of its points, and allow line-by-line grid counts. All 9!=362,880 permutations are then distinguishable by a single deterministic adaptive decision tree of depth **15**.

Each query is the count |pi(A) intersect B|, where A and B are each either a line or a singleton. These are exactly 441 named grid entries after subtraction of the known off-block contribution. We use a simple explicit rule: deterministically sample at most 128 surviving permutations, choose a nonconstant query minimizing the sum of squared sample bucket sizes, break ties in the fixed line order below, then partition the **entire** survivor set, not the sample. For two survivors take the first distinguishing query. The exhaustive replay found 239,511 internal nodes and leaf counts by depth
```
5:23  6:180  7:1187  8:5648  9:16987  10:43265  11:94429
12:119843  13:67889  14:12863  15:566
```
The sample is only a query-selection heuristic; checking every branch makes the upper bound exact and deterministic. We do not claim 15 is optimal. At least ten queries are required: the best possible first query is a line pair, still with a largest bucket of 194,400 permutations, and every subsequent response has at most four values.

This is a distinct mechanism from recovering a general degree-zero erased matrix: binarity restricts the hidden block to one of 9! points, and the shared line anchors make genuine multi-valued queries. Private anchors alone still give the older disjoint-block model.

## Exact replay (JavaScript, about 165 MB for the answer table)
```js
const result = (() => {

let n=9, fact=362880; const P=new Uint8Array(fact*9), p=Array.from({length:9},(_,i)=>i);let id=0;
function enumP(k){if(k===9){P.set(p,id++*9);return;}for(let j=k;j<9;j++){[p[k],p[j]]=[p[j],p[k]];enumP(k+1);[p[k],p[j]]=[p[j],p[k]]}}
enumP(0);
const sets=[];for(let k=0;k<4;k++)for(let a=0;a<3;a++){let s=[];for(let i=0;i<n;i++){let x=i%3,y=i/3|0;if((k===3?x:y+k*x)%3===a)s.push(i);}sets.push(s);}for(let i=0;i<n;i++)sets.push([i]);
const Ans=new Uint8Array(441*fact);
for(let j=0;j<21;j++){let mask=0;for(const x of sets[j])mask|=1<<x;for(let i=0;i<21;i++){let [a,b,c]=sets[i],z=(i*21+j)*fact;for(let k=0,l=0;k<fact;k++,l+=9)Ans[z+k]=((mask>>P[l+a])&1)+(b===undefined?0:((mask>>P[l+b])&1)+((mask>>P[l+c])&1));}}
const init=Array.from({length:fact},(_,i)=>i);
function run(S,mode){let nodes=0,max=0;const leaves=Array(32).fill(0);let witness=-1;
function rec(L,d){if(L.length<=1){if(d>max){max=d;witness=L[0];}leaves[d]++;return;}nodes++;
if(L.length===2){for(let q=0;q<441;q++){let z=q*fact;if(Ans[z+L[0]]!==Ans[z+L[1]]){rec([L[0]],d+1);rec([L[1]],d+1);return;}}throw Error('pair');}
let best=Infinity,Q=-1; const f=Math.min(S,L.length);
for(let q=0;q<441;q++){let z=q*fact,c0=0,c1=0,c2=0,c3=0;for(let k=0;k<f;k++){switch(Ans[z+L[Math.floor(k*L.length/f)]]){case 0:c0++;break;case 1:c1++;break;case 2:c2++;break;case 3:c3++;}}
let M=Math.max(c0,c1,c2,c3);if(M===f)continue;let v=c0*c0+c1*c1+c2*c2+c3*c3;if(mode===1)v+=M*f;else if(mode===2)v+=M*f*5;if(v<best){best=v;Q=q;}}
if(Q<0)throw Error('miss');let z=Q*fact, G=[[],[],[],[]];for(const x of L)G[Ans[z+x]].push(x);for(const g of G)if(g.length)rec(g,d+1);
}rec(init,0);return {S,mode,nodes,max,leaves:leaves.map((count,depth)=>[depth,count]).filter(x=>x[1]),witness};}
return run(128,0);
})();
if (result.max !== 15 || result.nodes !== 239511 ||
    result.leaves.reduce((s,[d,n])=>s+n,0) !== 362880) throw Error(JSON.stringify(result));
console.log(result);
```
