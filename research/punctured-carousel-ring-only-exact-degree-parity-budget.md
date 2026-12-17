# Ring-only recovery needs fewer punctured-carousel degree parities

Suppose the unknown tournament is obtained by deleting a point from a labelled odd carousel. Every physical arc is read, together with r fixed binary linear checks on the original outdegree parities; at most one report in the combined bank is wrong. The labels name vertices but do not supply the cyclic order. If the goal is only the **bypassed ring** (even its directed successor order), the exact optimum for n≥4 even is
```
r = 1 + ceil(log₂ n).
```
Thus 32 vertices need **6** parity marks rather than the 10 needed to repair the full carrier in the [Sidon-packet theorem](https://github.com/eliottcassidy2000/math/blob/72462bd9afb13c4b86feb598ed25afb91b79bfce/research/punctured-carousel-sidon-parity-packets-for-one-bad-report.md). The 42-vertex ring needs **7**. The fourth-label XOR constraint is not needed for this recovery target.

## Why two disjoint flips cannot change the ring

We use the [odd and even nearest-neighbor classifications](https://github.com/eliottcassidy2000/math/blob/9c3f5afaac7550cf8acdfda0432b2972b1e52cb3/research/rule90-carousel-intrinsic-port-sharp-arc-edit-distance.md). With deleted point 0 and original order 0,1,…,2m, the high-outdegree vertices are 1,…,m and the others are low. In a valid change of two vertex-disjoint arcs each flip must go from high→low before the change: its endpoints independently gain and lose one outdegree, and still need to lie in {m−1,m}.

For n≥6 choose a surviving vertex v untouched by either flip. In both charts its incoming and outgoing shores are the same sets, and each shore induces a transitive tournament. Starting from v, list the outgoing shore in its unique topological order, then the incoming shore in its own order; that is exactly the bypassed cycle. So a change in the cycle needs a flipped arc inside a shore. The endpoints of such a flip must be consecutive in the original shore order: any vertex between them would form a directed triangle after that flip, because the two arcs through the intervening vertex cannot be the other, disjoint flip. Being consecutive inside a shore is the same as being consecutive in the survivor cycle for these endpoints.

Of the two boundaries between high and low in that cycle, 2m→1 goes low→high, so only m→m+1 could be this flip. Flipping it alone is a valid carousel, obtained by the adjacent transposition of these two surviving vertices. In the changed carousel, the only three possible further single-arc changes that remain valid are the middle swap back and the two moves of the puncture, on pairs {1,m} and {m+1,2m}. Each touches m or m+1, contradicting disjointness. At n=4 the only vertex-disjoint high-to-low pair of flips is 13 and 24, and the resulting order is still cyclically 1,2,3,4 (start at 1 and read shores 2 then 3,4). This proves the claim at every relevant n.

## Code construction and lower bound

Write a column label L(v) in F₂^r for the contribution of vertex v's outdegree parity to the linear checks. Use n distinct **even-weight** column labels, available when 2^(r−1)≥n. Two different rings must differ in either at least three physical arcs, in one physical arc, or in two arcs sharing a vertex (as just proved). In each of the latter two cases the degree parity difference is supported on exactly two distinct vertices. Their different even-weight columns differ in at least two coordinates. Thus two augmented transcripts with different rings are at distance at least three. A received word with one error may be consistent with more than one carrier but can have only one ring.

Conversely any prescribed pair of vertices can occupy the middle boundary in some original labelled carousel. Swapping those two changes the bypassed ring and flips exactly one physical arc. Thus the labels on every pair need Hamming distance at least two, or two different rings yield augmented transcripts at distance at most two. Pairing the vectors of F₂^r that differ in their first coordinate proves that a set of such labels has size at most 2^(r−1). This matches the construction.

This is a sharp observation budget for a finite carousel model, not a theorem that prime-gap order, Golay coordinates or full carrier labels are automatically recovered.

## Replay

The small-order replay tests every pair of disjoint flips through n=16. Each row records n, the count of valid changed carriers, and the count changing the ring.

```js
const results=(()=>{
const rot=(n)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+((j-i+n)%n>0&&(j-i+n)%n<n/2)));
const cp=A=>A.map(x=>x.slice());
const flip=(A,i,j)=>{A[i][j]^=1;A[j][i]^=1;};
function car(A){
 const n=A.length, m=(n-1)/2;
 if(A.some(row=>row.reduce((x,y)=>x+y,0)!==m))return false;
 const next=A.map((row,i)=>row.findIndex((a,j)=>a&&A.reduce((t,r,k)=>t+A[j][k]*r[i],0)===1));
 if(next.some(j=>j<0))return false;
 let w=0, seen=new Set();
 while(!seen.has(w)){seen.add(w);w=next[w];}
 if(w!==0||seen.size!==n)return false;
 const order=[...seen];
 return order.every((v,i)=>order.every((u,j)=>A[v][u]===+((j-i+n)%n>0&&(j-i+n)%n<=m)));
}
function fill(A){
 const n=A.length,m=n/2,d=A.map(row=>row.reduce((x,y)=>x+y,0));
 if(d.some(x=>x!==m&&x!==m-1))return null;
 return A.map((r,i)=>r.concat(+(d[i]===m-1))).concat([d.map(x=>+(x===m)).concat(0)]);
}

function order(A){
 const B=fill(A);if(!B||!car(B))return null;const n=B.length;
 const next=B.map((row,i)=>row.findIndex((a,j)=>a&&B.reduce((t,r,k)=>t+B[j][k]*r[i],0)===1));
 let p=[],x=0;do{if(x<n-1)p.push(x);x=next[x];}while(x!==0);return p.join(",");
}
const ans=[];
for(let n=4;n<=16;n+=2){
 const A=rot(n+1).slice(1).map(row=>row.slice(1)),base=order(A), E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let c=0,t=0;
 for(let a=0;a<E.length;a++)for(let b=a+1;b<E.length;b++){
  if(new Set([...E[a],...E[b]]).size!==4)continue;
  const B=cp(A);flip(B,...E[a]);flip(B,...E[b]);const o=order(B);
  if(o!==null){c++;if(o!==base)t++;}
 }ans.push([n,c,t]);
}
return ans;
})();
if(results.some(([n,valid,different])=>different!==0||valid!==(n===4?1:2)))throw Error("disjoint flip census");
console.log(results);
```
