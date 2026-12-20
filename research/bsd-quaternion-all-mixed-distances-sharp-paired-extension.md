# Every intermediate mixed-triangle distance has an exact minimum

For k roots and m leaves, 2≤k≤m, a mixed query returns the parity of the three orientation bits on a triangle meeting both shores. Two labelings are identified when they differ by a vertex cut. For every integer **2≤d≤k**, the exact minimum number of distinct mixed queries with switching-class distance d is
```
d [binom(k,2)+binom(m,2)].
```
No primality or wide-shore hypothesis is needed. For d=1 the minimum is instead the switching-space dimension binom(k+m−1,2), since all mixed triangles span (the tetrahedral relation gives a pure triangle from three mixed ones).

This closes the remaining range of the [sparse anchor repair](https://github.com/eliottcassidy2000/math/blob/b770a7219a3eb749e12faa80d8653c9bdd640a8f/research/bsd-quaternion-intermediate-mixed-bank-harary.md) and the [shared-cycle construction for sufficiently wide shores](https://github.com/eliottcassidy2000/math/blob/0e037df8e377fee8d4760f9eae89fe7827105c23/research/gauss-bsd-intermediate-mixed-bank-shared-hamilton-cycles.md). Rather than freeze a rectangular anchor bank, grow both shores together and expose the difference of the two new stars. This is a finite switching theorem. The labels of the [quaternionic volume comparison](https://github.com/eliottcassidy2000/math/blob/1f1e967d34bc9cda4c13385306d003fadeb3186e/research/bsd-quaternion-multiroot-trimmed-bank-optimal-gap.md) need not change, but no arithmetic realization is claimed.

## Lower bound and balanced seed

A single same-shore edge flip represents a nonzero switching class. Thus at least d chosen triangles must contain each such edge. Each query pays exactly one same-shore edge. Our construction pays exactly d at each.

Begin on d roots and d leaves with every mixed triangle. If a class is nonzero, some mixed triangle has nonzero parity (use the four-face relation for pure triangles). Choose any such triangle. From it and each other vertex on the shore where it has only one vertex, that same relation supplies at least one nonzero parity among the three new mixed faces. Those collections of faces are disjoint. Therefore there are at least d nonzero reports.

For all extensions below it suffices to show that a difference invisible on the *old switching class* but not on the enlarged class gives at least d disagreements among the new reads. Indeed if the restriction to old vertices is nontrivial, the old reads already give at least d. If it is trivial, gauge every old edge to zero. No future read reuses a triangle from an earlier stage.

## Add one root and one leaf to two equal shores

Let the old shores both have size h≥d. Add root r and leaf l. After gauging old edges to zero, set X_v and Y_v equal to the edge bits from r and l to each old vertex v, and set z equal to the r–l edge bit. An old opposite-shore edge uv gives legal queries with r and with l. They read the respective rail differences X_u+X_v and Y_u+Y_v. A triangle r,l,v reads X_v+Y_v+z.

Use the cyclic perfect matchings M_s that connect old root j to old leaf j+s (mod h). Consecutive pairs of matchings form alternating Hamilton cycles, as two steps increment the root index by one.

* **Even d=2a.** Pair the first d matchings into a disjoint Hamilton cycles. In cycle i (0≤i<a), remove the M_(2i) edge from root −i to leaf i. This creates a Hamilton path whose endpoints are distinct from the endpoints used on all other paths. Read both rails along that path and the two triangles r,l,v at its endpoints. A zero block forces both rails constant, and its endpoint reading then forces z to be their sum, which is precisely an enlarged vertex cut. The XOR of all queries in this block vanishes: the two rail paths telescope to their endpoints, canceled by the two endpoint triangles. So a nonzero block has at least two nonzero reports. A nontrivial enlargement yields that on every one of the a disjoint blocks, hence at least d disagreements. Each new same-shore edge appears twice per block: an endpoint uses one path edge plus one endpoint triangle, an interior vertex uses two path edges.
* **Odd d≥3.** Pair the first d−1 matchings into cycles. Read both rails on each cycle, and read r,l,v once at every old vertex. If both rails are nonconstant then they each cut every cycle at least twice, giving at least 2(d−1) reports. If exactly one is nonconstant, it supplies d−1, and at least one of the joint readings is nonzero since they are not constant. If both are constant, the joint readings are either all zero (the enlarged class is trivial) or all one (2h≥d). Each new same-shore edge appears d−1 times on its rail plus once in a joint triangle. For d=3 the comparison on the two new stars is the ordinary cut on a prism after switching z to zero.

Repeat until there are k old roots and k old leaves.

## Add a single leaf until reaching m

For a new leaf, take the bipartite graph between all k roots and the old leaves. On the first k leaves keep matchings M_0,…,M_(d−1); attach each remaining old leaf to d distinct roots. Query the new leaf together with every selected bipartite edge. Every existing leaf contributes exactly d triangles on its new same-shore pair. In the old-zero gauge the new triangles read the cuts of the new star on this bipartite graph. Thus we need its edge connectivity at least d.

For even d the first k-by-k graph is a union of d/2 edge-disjoint Hamilton cycles. For odd d group all but M_0,M_1,M_2 into such cycles. The first three matchings give edge connectivity at least three. If a cut crosses M_2, it also crosses the Hamilton cycle M_0 ∪ M_1 at least twice. Otherwise, if the inside root indices are I, the inside leaf indices are I+2, with I nonempty and proper. The first two matchings contribute |I △ (I+2)|+|I △ (I+1)|. The second is at least two. If the first is zero, I is invariant under shift by two. This is impossible at odd k; at even k it forces a parity class, so the second term is k≥4. Therefore the triple gives at least three, and each remaining cycle adds at least two. Attaching an old leaf by d edges preserves that cut lower bound: a cut splitting the earlier graph already costs d, and a cut with that graph entirely on one side cuts d edges per separated attachment. This gives the claimed distance for each extension.

## Replay

The code checks distinctness and exact same-shore counts through 12 leaves. For total size at most seven it enumerates every nonzero switching class in a star gauge and checks the exact distance directly.

```js
function bank(k,m,d){
 if(!(2<=d&&d<=k&&k<=m))throw Error("parameters");
 const R=Array.from({length:k},(_,i)=>i),L=Array.from({length:m},(_,i)=>k+i),T=[];
 const add=(a,b,c)=>T.push([a,b,c].sort((i,j)=>i-j));
 function pairs(A,f){for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)f(A[i],A[j]);}
 function match(h,s,f){for(let j=0;j<h;j++)f(j,(j+s)%h);}
 pairs(R.slice(0,d),(a,b)=>L.slice(0,d).forEach(c=>add(a,b,c)));
 pairs(L.slice(0,d),(a,b)=>R.slice(0,d).forEach(c=>add(a,b,c)));
 for(let h=d;h<k;h++){
   const r=R[h],l=L[h];
   const rails=(i,j)=>{add(r,R[i],L[j]);add(l,R[i],L[j]);};
   if(d%2){
     for(let s=0;s<d-1;s++)match(h,s,rails);
     for(let i=0;i<h;i++){add(r,l,R[i]);add(r,l,L[i]);}
   }else{
     for(let i=0;i<d/2;i++){
       const x=(h-i)%h,y=i;
       match(h,2*i,(a,b)=>{if(a!==x)rails(a,b);});
       match(h,2*i+1,rails);
       add(r,l,R[x]);add(r,l,L[y]);
     }
   }
 }
 for(let h=k;h<m;h++){
   const l=L[h];for(let s=0;s<d;s++)match(k,s,(i,j)=>add(l,R[i],L[j]));
   for(let j=k;j<h;j++)for(let i=0;i<d;i++)add(l,L[j],R[i]);
 }
 return T;
}
function verify(k,m,d,T,brute){
 const n=k+m,E=T.map(x=>x.join());
 if(E.length!==new Set(E).size||E.length!==d*(k*(k-1)+m*(m-1))/2)throw Error("size");
 const counts=new Map(),N=new Set();
 for(const x of T){
  const r=x.filter(v=>v<k),l=x.filter(v=>v>=k);
  if(!r.length||!l.length||new Set(x).size!==3)throw Error("mixed");
  const K=(r.length===2?r:l).join();counts.set(K,(counts.get(K)||0)+1);
 }
 if(counts.size!==T.length/d||[...counts.values()].some(n=>n!==d))throw Error("same-shore");
 if(!brute)return;
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)N.add(i+","+j);
 const M=new Map([...N].map((e,i)=>[e,1<<i])), Q=T.map(([a,b,c])=>(M.get(a+","+b)||0)^(M.get(a+","+c)||0)^(M.get(b+","+c)||0));
 let dist=Infinity;for(let u=1;u<1<<M.size;u++){
  let y=0;for(let q of Q){let z=u&q,b=0;for(;z;z&=z-1)b^=1;y+=b;}
  dist=Math.min(dist,y);
 }if(dist!==d)throw Error([k,m,d,dist]);
}
for(let m=2;m<=12;m++)for(let k=2;k<=m;k++)for(let d=2;d<=k;d++)verify(k,m,d,bank(k,m,d),k+m<=7);

```
