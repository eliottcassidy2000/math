# Erdős #65(ii): a sharp missing-edge margin for admitting all benchmark even lengths

2026-12-11. [Conjectures.io's Erdős #65(ii)](https://conjectures.io/problems/erdos65-erdos-65-parts-ii) asks whether \(K_{a,b}\) minimizes the sum of reciprocals of **distinct** cycle lengths at the same vertex and edge counts, \(a\le b\). [Montgomery, Milojević, Pokrovskiy and Sudakov](https://arxiv.org/abs/2609.26401) prove a stronger statement for all sufficiently large \(a\). An elementary boundary calculation yields an all-\(a\) result for cuts that are close to complete in an absolute edge budget, and identifies exactly which cuts fail to contain the last even length at the first possible budget.

**Near-cut criterion.** If \(G\) admits a partition \(A,B\) of sizes \(2\le a\le b\), with \(e(G)\ge ab\) and at most \(b-1\) edges lying inside the two parts, then its harmonic cycle sum is at least the one for \(K_{a,b}\). In particular this applies to a graph with a vertex cover of size \(a\) when \(b\ge \binom a2+1\) and \(e(G)\ge ab\).

## Sharp bipartite deletion threshold

Delete at most \(b-2\) edges of \(K_{a,b}\). Every length \(4,6,\dots,2a\) survives. At exactly \(b-1\) deletions, failure of a \(2a\)-cycle occurs exactly as follows:

* \(a\ge3,\ b>a\): all deletions are incident to one vertex in the smaller side.
* \(a=b\ge3\): all deletions are incident to one vertex on either side.
* \(a=2\): the larger-side columns each lose at most one edge, leaving just one full column. This includes \(a=b=2\).

**Balanced closure.** In a balanced \(k\)-by-\(k\) bipartite graph adding a missing edge \(uv\) with endpoint degree sum at least \(k+1\) cannot create Hamiltonicity. If a Hamilton cycle uses that edge, remove it to get a path \(x_1,y_1,x_2,y_2,\dots,x_k,y_k\) with \(u=x_1,v=y_k\). There is an index \(i\) with \(u\sim y_i\) and \(v\sim x_i\) since the two sets of eligible indices have total size more than \(k\). Delete the path edge \(x_i y_i\) and use those two edges to close the spanning cycle. With at most \(k-2\) holes the degree sum at any missing edge is at least \(2k-((k-2)+1)=k+1\), so complete the graph and undo the additions. With exactly \(k-1\) holes, any two vertex-disjoint holes give a missing edge whose two endpoints do not cover all holes. Its degree sum is again at least \(k+1\). Add it, apply the preceding case, then undo. If no two holes are vertex-disjoint then the holes form a star, and its center has degree one.

**Rectangular pruning.** For length \(2k\), restrict to any \(k\) rows on the smaller side. While the larger side is wider than \(k\), drop a column containing a hole if one exists. The invariant “holes \(\le\) remaining number of columns minus 2” is preserved, and the balanced argument finishes. At the boundary \(b-1\), any column containing at least two holes restores the invariant by dropping that column when \(b>a\). So it remains to treat distinct columns with one hole each and a single full column. For \(a\ge3\), if two holes have different rows, retain their two columns, the full column, and enough other columns to reach \(a\). The balanced graph has \(a-1\) holes, not a star, so it is Hamiltonian. If the holes share a row its degree is one. For \(a=2\) a square needs two full columns, giving the last case.

## Adding back the internal edges

Let \(w\) count within-part edges, \(\mu\) count missing cross edges. The edge hypothesis gives \(\mu\le w\le b-1\). If all benchmark even lengths survive in the cross graph, there is nothing to prove. Otherwise \(\mu=w=b-1\).

For \(a\ge3\), the cross graph contains \(K_{a-1,b}\) or, in the balanced symmetric case, its transpose. Thus all shorter even lengths survive. Any within-part edge makes a triangle: on the side with the defective star center, even that center has one cross neighbor shared with every other vertex on its side; on the other side all vertices have a common full opposite row. The triangle contributes \(1/3>1/(2a)\), paying for the missing benchmark length.

For \(a=2\), let the unique full column be \(z\). An internal edge on the two-vertex side makes a triangle with \(z\). If there is no triangle, internal edges on the larger side must join columns with distinct unique cross neighbors; none meets \(z\). There are at least \(b-1\) such edges on \(b-1\) vertices, so some column has two internal neighbors. Those neighbors share their unique cross neighbor, and it closes a square with the two-edge internal path. Again the benchmark is met. This is an all-size result under a cut hypothesis, not a general bound for every small \(a\).

## Three archive draws

1. [Sparse-target separator bands](https://github.com/eliottcassidy2000/math/commit/93f3eef5a8dcf1f78b75480fb0ebfc725d8f0caf) suggested reducing a rectangle to a balanced core while explicitly retaining a budget. Here each dropped column repairs at least one missing-edge unit of budget.
2. [Macroscopic tournament cuts and swap penalty](https://github.com/eliottcassidy2000/math/commit/d0414682901278a7dac8a1cd2ffb48e871b41ad5) suggested counting the defect of a cut rather than its overall density. At the exact threshold the set of holes must have a star shape, apart from the two-row exception.
3. [Pollock's fixed-sum divisor search](https://github.com/eliottcassidy2000/math/commit/d77f05e377c458ac542d877966fe4af81e29cfaa) suggested using an exact conservation condition before pruning choices. The relevant one here is \(e(G)=ab+w-\mu\), which forces every last missing-edge case to have the internal edges that repair it.

## Replay

Check the boundary classification and shorter-cycle survival by direct search on 9,685 cross graphs, and the internal-edge repair on 39,603 fillings. No assumption about cycle spectra is built into the search.

```javascript
const assert=x=>{if(!x)throw Error("missing-edge margin")};
function C(n,k,fn,B=0,i=0){
 if(!k){fn(B);return;}
 for(let j=i;j<=n-k;j++)C(n,k-1,fn,B|1<<j,j+1);
}
function hasCycle(n,adj,k){
 for(let s=0;s<n;s++){
   function f(v,mask,d){if(d===k)return !!(adj[v]&(1<<s));
     for(let w=adj[v]&~mask&~((1<<s)-1);w;w&=w-1){const bit=w&-w;if(f(31-Math.clz32(bit),mask|bit,d+1))return true;}return false;
   }
   if(f(s,1<<s,1))return true;
 }
 return false;
}
let checks=0,full=0;
for(let a=2;a<=4;a++)for(let b=a;b<=Math.min(5,9-a);b++){
 const n=a+b,star=(h,m)=>h.some(x=>x===m);
 const ins=[];
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)if((i<a)===(j<a))ins.push([i,j]);
 for(let m=0;m<b;m++)C(a*b,m,H=>{
   const X=Array(n).fill(0),A=Array(a).fill(0),B=Array(b).fill(0);
   const edge=(X,i,j)=>{X[i]|=1<<j;X[j]|=1<<i;};
   for(let i=0;i<a;i++)for(let j=0;j<b;j++)if(H>>(i*b+j)&1){A[i]++;B[j]++;}else edge(X,i,a+j);
   const fail=m===b-1&&(a===2?B.every(t=>t<=1):star(A,m)||(a===b&&star(B,m)));
   const largest=hasCycle(n,X,2*a);assert(largest!==fail);
   if(m<b-1)for(let j=2;j<=a;j++)assert(hasCycle(n,X,2*j));
   if(fail&&a<=3)C(ins.length,m,Z=>{
     const Y=X.slice();for(let k=0;k<ins.length;k++)if(Z>>k&1)edge(Y,...ins[k]);
     assert(hasCycle(n,Y,3)||(a===2&&hasCycle(n,Y,4)));full++;
   });
   checks++;
 });
}
assert(checks===9685&&full===39603);
```
