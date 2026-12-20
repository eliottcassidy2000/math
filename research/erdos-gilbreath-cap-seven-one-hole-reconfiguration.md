# One uncovered hole makes single-prime cap-seven guard moves sufficient

The [cap-seven guard graph](https://github.com/eliottcassidy2000/math/blob/fcc1e08dc5f576702700743c2564fcac08451d82/research/erdos-gilbreath-cap-seven-guard-reconfiguration.md) needs changes at four primes in one move if all holes stay guarded throughout. If an intermediate phase may leave **one** hole uncovered, the same 96 endpoints become connected by changing only **one prime at a time**. Every move still preserves admissibility at all 13 marks through 37. Zero allowance is insufficient, by the disjointness argument for one-prime moves in the cited proof.

The single-change component containing the full guards has exactly **8,850** vertices. Distances between full guards, measured through that component, have maximum **14**, attained by exactly **7 unordered pairs**. This does not claim that all one-hole phases are in the same component. An upper bound on reachability is certified by generating every allowed one-coordinate neighbor at every reached vertex, not by taking candidate edges only between initially full phases. A second breadth-first search from each full phase gives the exact distances.

Replay: concatenate the JS block of the [96-phase enumeration](https://github.com/eliottcassidy2000/math/blob/fe832e901e46fc03ecc4e1abc77b1a5cd558006a/research/erdos-gilbreath-cap-seven-adjacency-guard-exact-37.md) with this block.

~~~js
function oneHole(phases,r){
 const d=[...phases.values()].map(s=>s.map(([,a])=>a)),p=[...phases.values()][0].map(([p])=>p);
 const {marks,holes}=r,U=(1n<<BigInt(holes.length))-1n;
 const bank=p.map(q=>new Map(Array.from({length:q},(_,a)=>a).filter(a=>marks.every(h=>(a+h)%q)).map(a=>[a,holes.reduce((z,h,i)=>(a+h)%q===0?z|(1n<<BigInt(i)):z,0n)])));
 const key=a=>String.fromCharCode(...a),index=new Map(),q=[],adj=[];
 function add(a){const k=key(a);if(index.has(k))return index.get(k);const i=q.length;index.set(k,i);q.push(a);return i;}
 add(d[0]);
 for(let i=0;i<q.length;i++){
   const s=q[i],m=s.map((a,j)=>bank[j].get(a)),out=[];
   for(let j=0;j<m.length;j++){
     const n=U&~m.reduce((v,z,k)=>k===j?v:v|z,0n);
     for(const [a,b] of bank[j])if(a!==s[j]){
       const gap=n&~b;
       if((gap&(gap-1n))===0n)out.push(add(s.with(j,a)));
     }
   }
   adj.push(out);
 }
 const guards=d.map(a=>index.get(key(a)));
 if(guards.some(i=>i===undefined))throw Error("disconnected");
 let diam=0,pair=[],hist={};
 for(let i=0;i<guards.length;i++){
   const dist=new Int16Array(q.length).fill(-1),L=[guards[i]];dist[guards[i]]=0;
   for(let t=0;t<L.length;t++)for(const v of adj[L[t]])if(dist[v]<0){dist[v]=dist[L[t]]+1;L.push(v);}
   for(let j=0;j<i;j++){const h=dist[guards[j]];hist[h]=(hist[h]??0)+1;if(h>diam){diam=h;pair=[i,j];}}
 }
 return {vertices:q.length,diam,pair,hist};
}
const ans=oneHole(phases,r);
if(ans.vertices!==8850||ans.diam!==14||ans.hist[14]!==7)throw Error(JSON.stringify(ans));
console.log(ans);
~~~

This is a reconfiguration result for congruence covers. An intermediate exposed hole can be composite for some larger prime, or prime; the graph does not decide that.
