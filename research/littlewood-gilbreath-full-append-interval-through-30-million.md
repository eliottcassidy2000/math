# Full Gilbreath append intervals through 30 million

[The append-interval criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/32581bb643eba82edada930a8cd055857faa76f9/concepts/exact-vs-noisy-traces/noisy-merge-dag-and-gilbreath-append-interval.md#prime-prefix-append-envelope-and-holes-are-different-tests) was checked through 160000. Here every one of the **1,857,857** actual appends with next prime at most 30,000,000 passes it, and its actual gap lies within its interval. Only rows 0 through 169 of the half-gap array are needed for the stronger no-interior-hole assertion. This is not a new record for checking the ordinary conjecture; [the substantially larger conventional verifications are discussed in Chase's paper](https://doi.org/10.1007/s00208-023-02579-w). Nor does the stronger interval test certify prime adjacency.

| prime cutoff | appends from the prefix (2,3) onward | first globally binary half-gap row | sufficient last row |
|---:|---:|---:|---:|
| 20,000 | 2,260 | 38 | 38 |
| 1,000,000 | 78,496 | 94 | 95 |
| 10,000,000 | 664,577 | 134 | 136 |
| 30,000,000 | 1,857,857 | 161 | 169 |

## Partial-column certificate

For a rightmost column c, from top to bottom, set S=∑c and let the next half-gap be g. The full interval has no holes iff c_j≤1+∑_(i>j)c_i for every j, by the cited backwards fold test, and it accepts the next gap if g≤S+1. Reorganize both tests by putting a single budget on the column:
```
S ≥ max( g−1, max_(j:c_j>1) (sum_(i<j)c_i+2c_j−1) ).
```
At c_j≤1 its original inequality is automatic, so such rows add to the measured sum but create no new obligation. In a finite table, once an entire row has entries 0 or 1, all deeper rows do as well. Thus the right-hand threshold is final at the first binary row, and we only need a *lower bound* on S. If the running sum clears the threshold, unseen deeper rows cannot undo the certificate. The check works near the short end of the triangle as well: its running sum is then already exact.

The truncated procedure costs O(kπ(X)+X log log X) time and O(X) space when it succeeds at row k. The method assumes eventual global cooling only for the particular finite array being verified, and gives no such theorem for an infinite array. Short-circuiting is independent of whether its true next gap is maximal or minimal among hypothetical admissible gaps.

## Exact replay

```js

function frontier(N,maxDepth){
 const w=new Uint8Array(N+1),p=[];for(let j=2;j<=N;j++)if(!w[j]){p.push(j);for(let k=j*j;k<=N;k+=j)w[k]=1;}
 const L=p.length-2,G=Int16Array.from(p.slice(2),(v,i)=>(v-p[i+1])/2),R=G.slice();
 const sums=new Int32Array(L),cut=new Int32Array(L);let binary=-1,certified=-1,last=0,maxCap=0, extinct=[];
 for(let d=0;d<=maxDepth;d++){
   let top=0;
   for(let i=0;i<L-d;i++){
     const v=R[i],j=i+d;if(v>top)top=v;
     if(v>1){const B=sums[j]+2*v-1;if(B>cut[j])cut[j]=B;}
     sums[j]+=v;
   }
   if(d===0)maxCap=top;
   if(top<=1&&binary<0)binary=d;
   if(binary>=0){
    let left=0;for(let j=0;j<L-1;j++)if(sums[j]<Math.max(cut[j],G[j+1]-1))left++;
    if(!left){certified=d;break;}last=left;
    if(extinct.length<12 && (d===binary || d%10===0))extinct.push([d,left]);
   }
   for(let i=0;i<L-d-1;i++)R[i]=Math.abs(R[i+1]-R[i]);
 }
 return {N,L,rows:certified,binary,maxCap,last,extinct, appendCount:L,lastPrime:p.at(-1)};
}

const expected=[[20000,2260,38,38],[1000000,78496,94,95],
 [10000000,664577,134,136],[30000000,1857857,161,169]];
for(const [N,appends,binary,last] of expected){
 const z=frontier(N,200);
 if(z.L!==appends||z.binary!==binary||z.rows!==last)throw Error(JSON.stringify(z));
}
```
