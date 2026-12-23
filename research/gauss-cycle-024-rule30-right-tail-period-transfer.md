# Rule30 right-wave finite-width period census

Cycle 39/223, 000024 (cryptographic decoding topic excluded). Standalone cellular automaton, contrasting the proved Rule210 truncation with Rule30.

Use normalized moving-right paired tail p_i(t) of m pairs at physical positions t+2i,t+2i+1, with zero beyond the initial rightmost pair. Rule30 pair update f(p,q) where p=(e,o),q=(x,y):
 f(p,q)=(e XOR (o OR x), o XOR (x OR y)).
For each fixed q the map on p is a permutation (triangular affine map on two bits). Thus the tail of m pairs is a finite bijective machine, and its exact period counts can be transferred from the right boundary with no time cutoff.

## Exact period bank
Let F_p(m) count all 4^m pair words (including ones with leftmost bit zero) fixed by p steps of the tail map. For p=1,2,4,8,16,32 we obtain all-width laws:
 F_1(m)=2 (m>=1);
 F_2(m)=8m-4 (m>=1);
 F_4(m)=16m-16 (m>=2);
 F_8(m)=64m-128 (m>=3);
 F_16(m)=128m-320 (m>=3);
 F_32(m)=4224m-25152 (m>=8).
For exceptional smaller widths: F4(1)=4; F8(1..2)=4,16; F16(1..2)=4,16; F32(1..7)=4,16,64,256,896,2432,4992. Exact period p count is F_p-F_(p/2) for these dyadic periods, not the count of cycles (divide by p for cycles).

Proof/certificate: view each time-periodic pair word as an element of {0,1,2,3}^p. For a fixed word q on its right, enumerate four starts x and apply f successively in time. It yields a word w precisely if the pth update returns x. Draw q->w when so. Starting from zero word at the external right boundary, close the reachable directed graph. A path of length m specifies a unique periodic finite seed, and conversely every periodic seed gives such a path, because its top time row fixes the whole sequence deterministically. Let v_m count paths by terminal word. Evaluate vectors exactly over integers. For each p, the reachable graph has size 2,8,12,36,68,2116 respectively; second difference v_(m+2)-2v_(m+1)+v_m vanishes componentwise first at m=1,1,2,3,3,8. Multiplying by the same transfer matrix proves all later second differences zero. The displayed intercepts and slopes follow from those two consecutive counts. This is finite-exact certification of all m for these six p, not extrapolation.

Replay (no external dependencies):
```js
function f(a,b){
 const e=a&1,o=a>>1,x=b&1,y=b>>1;
 return (e^(o|x))|((o^(x|y))<<1);
}
for(const p of [1,2,4,8,16,32]){
 const zero="0".repeat(p),states=[zero],inds=new Map([[zero,0]]),adj=[];
 for(let i=0;i<states.length;i++){
  const q=states[i],a=[];
  for(let x=0;x<4;x++){
   let v=x,w="";
   for(let t=0;t<p;t++){w+=v;v=f(v,+q[t]);}
   if(v!==x)continue;
   if(!inds.has(w)){inds.set(w,states.length);states.push(w);}
   a.push(inds.get(w));
  }
  adj.push(a);
 }
 const step=v=>{let z=states.map(()=>0n);
  v.forEach((c,i)=>{for(let j of adj[i])z[j]+=c;});return z;};
 let v=states.map((_,i)=>i===0?1n:0n),m=0;
 for(;m<20;m++){
  let w=step(v),u=step(w);
  if(u.every((x,i)=>x-2n*w[i]+v[i]===0n)){
    console.log(p,states.length,m,String(v.reduce((a,b)=>a+b,0n)),String(w.reduce((a,b)=>a+b,0n)));
    break;
  }v=w;
 }
}
```
This is a right-edge moving wave census, not a stationary center-column result; it gives no Rule30 prize proof. In particular Rule210's polynomial Newton normal form cannot be inferred from these period counts.

## Archive joins
- [Rule30 right-edge certificate pairs and clustered runs](https://github.com/eliottcassidy2000/math/commit/d401470cfd28ea000880b7d58dd5846ef1b191c9): random-input descendant certificate versus this deterministic finite-word census.
- [November ribbon-tournament finite transfer](https://github.com/eliottcassidy2000/math/commit/c586c91b31c78abf6579276a2dc11136c2e7c40f): exact closed interface state graph turns all widths into a finite recurrence.
- [March anti-automorphism Burnside orbit analysis](https://github.com/eliottcassidy2000/math/commit/b67453a68541666c28f95f8f9d297c67a23d3738): distinguish fixed-by-period counts from counts of genuine period orbits.
- Peer exact transitive boundary Gram: a finite transfer certificate is a count of named realizations rather than generic state-space size.
