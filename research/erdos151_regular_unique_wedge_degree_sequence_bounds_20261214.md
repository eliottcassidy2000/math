# Erdős #151 regular boundary: ten free edges at (40,9), seventeen at (50,10)

The [shared-wedge count](https://github.com/eliottcassidy2000/math/commit/9527279be8d3f4d5702311138565bdada3882d65) gives eight and fourteen free edges, respectively, by charging clean exterior sites to their two receiving links. It prices an arbitrary ordered wedge in a link using just the link degree excess. Keeping the whole degree list and remembering that **a charged ordered pair has exactly one common neighbor in that link** improves the bounds.

**Theorem.** A 9-regular graph on 40 vertices with at most **ten** free edges has a safe ten-set. A 10-regular graph on 50 vertices with at most **seventeen** free edges has a safe eleven-set. Both are one-vertex extensions of an open neighborhood and impose no placement restriction. An edge is free if it belongs to no triangle; a safe set contains no ambient maximal clique of size at least two. This is a restricted result, not a resolution of [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151).

## One clean witness gives unique wedges, not arbitrary wedges

Assume no neighborhood extends. As in the prior proof, a clean exterior site w at v has precisely two neighbors a,z in N(v), and those two form an edge. In the receiving link at a, the endpoints v,w are nonadjacent and have **exactly one** common neighbor (z). More common neighbors there would also be common neighbors in the ambient graph, contradicting cleanliness after accounting for the receiver a itself. The charge to receiver z has the same property. For any ordered pair in a receiving link there is at most one charge; it identifies v,w directly.

Let a receiving link have t isolated sites, s=d−t active sites, sorted positive degrees D_i, e edges, and excess Y=2e−s. Put W equal to any upper bound on the number of nonadjacent ordered active pairs with exactly one common neighbor. The replay applies two bounds for W and takes their minimum:

1. Ordinary induced wedges number Σ D_i(D_i−1)−6T, with T the number of link triangles. For vertex i, put k=D_i and h=s−1−k. At most min(S_i,kh+binom(h,2)) of the e−k edges not incident with i meet its h nonneighbors, with S_i the sum of the h largest degrees other than i. All other edges are through pairs of its neighbors. This gives a triangle-incidence lower bound T_i; hence T≥max(max T_i, ceil(ΣT_i/3)).
2. Among the s(s−1)−2e nonadjacent ordered pairs, a candidate is ineligible if its degree sum is ≥s: the pair has at least two common neighbors in the other s−2 sites. At each i, at most D_i of these high-sum partners are adjacent, yielding a lower bound on ineligible ordered pairs.

The [sparse exception ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) is useful here: a pair with two possible middle witnesses is **not** two observations, nor even one eligible observation in this charge.

## A small integer upper-bound calculation

For each center let b be its distinct exceptional exterior sites, U=n−d−1 and c=d²−2n+2. The exact identity from the shared-wedge proof is E=c+t+2b−Y, with E≥b. Here E counts ordinary surplus above two and all exceptional incidences; at least U−E exterior sites are clean. Summing into all receivers yields
```
2nU ≤ Σ_v (2E_v+W_v).
```
For each t,b enumerate all sorted positive degree sequences on s=d−t active sites with sum s+Y, Y≤c+t+b and the matching parity. Discard sequences violating the elementary Erdős–Gallai necessary inequality (sum of top k degrees is at most k(k−1)+Σ outside min(k,D_i)). This discards no actual graph. We do not suppose every surviving list realizes all local bounds simultaneously.

The dynamic program assigns one upper-bound value to each center, maximizing Σ(2E+W) under Σt=2f, Σb≤2(d−1)f, and t+b≤f individually. Also enforce 2(U−b)≤(d−t)(d−2) by counting ordinary contacts into the active sites. These are necessary conditions regardless of free-edge placement.

| d,n | f | Upper bound on Σ(2E+W) | Required |
|---|---:|---:|---:|
| 9,40 | 9 | 2322 | 2400 |
| 9,40 | 10 | 2372 | 2400 |
| 10,50 | 15 | 3734 | 3900 |
| 10,50 | 16 | 3794 | 3900 |
| 10,50 | 17 | 3854 | 3900 |

The earlier shared-wedge theorem covers the lower values of f. The amplified certificate is an arithmetic relaxation of the link data, not a search through regular graphs. The next budgets do not follow from this version.

```js
const memo=new Map();
function wedge(s,Y){
 const key=s+":"+Y;if(memo.has(key))return memo.get(key);
 let best=-Infinity;
 function go(D,l,sum){
  if(D.length===s){
   if(sum)return;let pref=0;
   for(let k=1;k<=s;k++){pref+=D[k-1];let bound=k*(k-1);for(let i=k;i<s;i++)bound+=Math.min(k,D[i]);if(pref>bound)return;}
   let cnt=D.reduce((a,x)=>a+x*(x-1),0);
   let e=(s+Y)/2,maxTri=0,sumTri=0,heavy=0;
   for(let i=0;i<s;i++){
    const k=D[i],other=s-1-k;
    let costs=0,left=other;
    for(let j=0;j<s&&left;j++)if(j!==i){costs+=D[j];left--;}
    const l=Math.max(0,e-k-Math.min(costs,k*other+other*(other-1)/2));
    maxTri=Math.max(maxTri,l);sumTri+=l;
    heavy+=Math.max(0,D.filter((v,j)=>j!==i&&v+k>=s).length-k);
   }
   cnt=Math.min(cnt-6*Math.max(maxTri,Math.ceil(sumTri/3)),s*(s-1)-2*e-heavy);best=Math.max(best,cnt);return;
  }
  const m=s-D.length-1;
  for(let x=Math.min(l,sum-m);x>=Math.max(1,Math.ceil(sum/(m+1)));x--)go(D.concat(x),x,sum-x);
 }go([],s-1,s+Y);memo.set(key,best);return best;
}
function upper(d,n,f){
 const K=n-Math.floor(d*d/2),c=2+d%2-2*K;
 const p=[];
 for(let t=0;t<=Math.min(d,f);t++)for(let b=0;b<=f-t;b++){
  const s=d-t,u=n-d-1;if((d-t)*(d-2)<2*(u-b))continue;
  let z=-Infinity;
  for(let Y=s%2;Y<=c+t+b;Y+=2){
   if(s<2||Y>s*(s-2))continue;
   let E=c+t+2*b-Y;
   let w=wedge(s,Y);
   z=Math.max(z,2*E+w);
  }if(z>-Infinity)p.push([t,b,z]);
 }
 const T=2*f,B=2*(d-1)*f,U=(T+1)*(B+1);
 let a=new Float64Array(U).fill(-Infinity);a[0]=0;
 for(let i=0;i<n;i++){const v=new Float64Array(U).fill(-Infinity);
  for(let t=0;t<=T;t++)for(let b=0;b<=B;b++){const k=t*(B+1)+b;if(a[k]<0)continue;
   for(const [x,y,z] of p){if(t+x<=T&&b+y<=B){const j=(t+x)*(B+1)+b+y;v[j]=Math.max(v[j],a[k]+z);}}
  }a=v;
 }
 return Math.max(...a.slice(T*(B+1)))}

const tests=[[9,40,9,2322],[9,40,10,2372],[10,50,15,3734],[10,50,16,3794],[10,50,17,3854]];
for(const [d,n,f,z] of tests)if(upper(d,n,f)!==z||z>=2*n*(n-d-1))throw Error([d,n,f,z]);
```
