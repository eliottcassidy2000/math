# 54 four-local reads protect the 24 named flags from two errors and one erasure

The [three-local construction](https://github.com/eliottcassidy2000/math/blob/b08db1ca4e0914a4051365cc69871dad98558b9b/research/gilbreath-systematic-three-local-many-faults-transversal-triples.md) needs 64 reads for this distance. Allowing one extra flag per check lowers the exact cost to **54**: the 24 direct reads and 30 XORs of four flags. This is sharp with all direct coordinates mandatory. It also gives the sharp full-classification cost on that note's 441-passing-assignment menu, since an odd-size passing set cannot be invariant under a nonzero translation.

The fixture gives five parallel classes, each partitioning the 24 flags into six disjoint groups of four. No pair meets twice. The first k classes for any 1≤k≤5 have distance exactly k+1, and require the minimum 24+6k reads. Indeed a singleton requires k incidences in any scheme, forcing 6k extra checks. In the fixture a set of s changed flags has ks check incidences. Each pair in a common check can account for at most two units of loss from that count when taking parity. Pair uniqueness gives at least ks−s(s−1) odd checks. Including the direct reads gives s(k+2−s)≥k+1 for 1≤s≤k, and the direct reads alone suffice for larger s. A singleton attains k+1.

The check blocks below were found by search, but the proof uses only the displayed partition and its deterministic verifier. The gain comes from fitting five parallel classes onto 24 flags, not from extrapolating the cyclic distance-five scheme beyond its guarantee. This protects the finite readout, not prime ascent.

```js
const fixture=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23],[20,10,0,5,18,9,1,14,22,17,15,3,12,11,23,4,2,16,6,21,13,19,8,7],[4,10,19,3,5,16,13,9,17,12,2,20,22,6,0,14,7,21,1,11,15,23,8,18],[22,2,7,18,3,11,13,6,17,0,23,9,20,14,4,8,10,16,15,1,19,5,21,12],[8,1,22,12,18,13,0,4,2,5,15,11,3,16,7,23,9,6,20,19,21,17,10,14]];
function verify(P){
 const n=24,pairs=new Set(),checks=[];
 for(const row of P){
  if(row.length!==n||new Set(row).size!==n||row.some(x=>x<0||x>=n))throw Error("partition");
  for(let i=0;i<n;i+=4){
   const q=row.slice(i,i+4); checks.push(q.reduce((v,x)=>v|(1<<x),0));
   for(let a=0;a<4;a++)for(let b=0;b<a;b++){
    const x=Math.min(q[a],q[b])*n+Math.max(q[a],q[b]);if(pairs.has(x))throw Error("repeated pair");pairs.add(x);
   }
  }
 }
 const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 for(let k=1;k<=P.length;k++){
  let min=Infinity;
  function next(i,x,s){
   if(s){let w=s;for(const y of checks.slice(0,6*k))w+=wt(y&x)%2;min=Math.min(min,w);}
   if(s<k)for(;i<n;i++)next(i+1,x|(1<<i),s+1);
  }
  next(0,0,0);if(min!==k+1)throw Error([k,min]);
 }
 return pairs.size;
}
if(verify(fixture)!==180)throw Error("pair total");
```
