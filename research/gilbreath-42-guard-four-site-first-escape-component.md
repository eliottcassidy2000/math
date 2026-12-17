# Four simultaneous edits first escape the anchored 42-cycle component

Keep the marked edge (0,1103) fixed in the [full-wheel 42-cycle](https://github.com/eliottcassidy2000/math/blob/82e54738fbe8b45e1cd614b09e27aebe3187eb43/research/fermat-gilbreath-full-wheel-sharp-42-cycle-span.md). The [two-site component](https://github.com/eliottcassidy2000/abstract-structures/blob/2dd79e9d076ae92a525454002bba77c5f3e74ff9/research/gilbreath-42-rainbow-guard-anchored-two-site-component.md) has 12 placements and 17 edges.

* At **three** edits, the same 12 placements have 20 edges. Every new edge replaces the triple at positions 19, 20, 21 from (833,270,929) to (719,126,899), with three choices of untouched surroundings.
* At **four**, the component has **51 placements and 181 edges**. A direct escape from the original witness is to replace positions (10,11,12,15) by (216,863,264,683), using zero-based positions. The 12-placement core has 19 boundary edges, leading to 19 distinct new placements.
* The previously best singular series still wins in the 51-placement component (ratio about 5.824482 to the baseline). No placement outside the old core exceeds about 3.052627 times the baseline. Admissibility openings have nonetheless changed: mod 23, five placements now have only residue 17 open, and one has precisely {5,15,17}. Thus the former always-open residue 8 is a local core property, not a four-edit invariant.

| Missing residues mod 23 | Placements at radius four |
|---|---:|
| {8} | 17 |
| {17} | 5 |
| {8,9} | 2 |
| {8,17} | 19 |
| {8,9,17} | 2 |
| {5,17} | 5 |
| {5,15,17} | 1 |

## Why edge-branching gives an exhaustive move search

At fixed span, all edges cross the midpoint. The full wheel at 3 and the parity of every edge force the anchored shores to be 0 and 5 modulo 6. The pool is the 43 allowed primes in that single class, of which every placement uses exactly 42. When a set S of at most four physical sites changes, retain all edges outside its incident set. The remaining label pool comprises the old incident labels and the one unused global label. At the start of a changed run its preceding vertex is known. Choose an unused label from the remaining pool and add or subtract it as the shore requires; that fixes the next changed vertex uniquely. The edge out of a changed run is then forced by its unchanged endpoint. This enumerates all candidate repairs without looping over the Cartesian product of all physical coordinates. Test distinct vertices, distinct legal labels, and every odd wheel prime at most 42. Larger primes miss a residue automatically.

The [prime-gap admissibility atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-gap-admissibility/archive-notes.md) singles out the difference between having one admissible certificate and being able to move from it by prescribed local operations. This calculation compares local components and exact singular-series ratios; it does not give a consecutive-prime occurrence or a global census at span 1103.

## Replay

```js

const W=[0,1103,150,791,234,935,366,1049,18,959,360,1013,426,1073,96,839,30,941,60,833,270,989,396,1055,6,1025,168,1031,48,1061,90,1019,180,1001,114,875,258,1085,24,971,294,1091],H=1103,L=W.length,P=[];
for(let n=2;n<=H;n++)if(!P.some(p=>p*p<=n&&n%p===0))P.push(n);
const pool=P.filter(p=>2*p>H&&p%6===5),ps=P.filter(p=>p>2&&p<=L);
const density=V=>P.filter(p=>p>2).reduce((a,p)=>a*BigInt(p-new Set(V.map(x=>x%p)).size),1n);
function move(W,max){
 const d=W.map((x,i)=>Math.abs(x-W[(i+1)%L])),ix=d.map(v=>pool.indexOf(v)),free=pool.find(x=>!d.includes(x));
 const ans=[],S=[],U=W.slice(),occupied=new Uint8Array(H+1);W.forEach(x=>occupied[x]=1);
 function choose(j){
  if(S.length){
   const edges=[];for(const i of S){if(edges.at(-1)!==i-1)edges.push(i-1);edges.push(i);}
   const Q=[free,...edges.map(i=>d[i])],q=new Map(Q.map((v,i)=>[v,i]));
   for(const i of S)occupied[W[i]]=0;
   function search(k,mask){
    if(k===S.length){
     for(const p of ps)if(new Set(U.map(x=>x%p)).size===p)return;
     ans.push(U.slice());return;
    }
    const i=S[k],last=S[k+1]!==i+1,sgn=i%2?1:-1;
    for(let n=0;n<Q.length;n++)if(!(mask>>n&1)){
     const v=U[i-1]+sgn*Q[n];
     if(v===W[i]||v<=0||v>=H||occupied[v])continue;
     let m=mask|1<<n;
     if(last){const z=q.get(Math.abs(v-W[(i+1)%L]));if(z===undefined||(m>>z&1))continue;m|=1<<z;}
     U[i]=v;occupied[v]=1;search(k+1,m);occupied[v]=0;
    }
   }
   search(0,0);for(const i of S){occupied[W[i]]=1;U[i]=W[i];}
  }
  if(S.length<max)for(let i=j;i<L;i++){S.push(i);choose(i+1);S.pop();}
 }
 choose(2);return ans;
}
function bfs(t,max=10000){const Q=[W],seen=new Map([[W.join(),0]]),edges=[];
 for(let i=0;i<Q.length;i++){if(i>=max)return {Q,edges,open:true};for(const u of move(Q[i],t)){
  const k=u.join();if(!seen.has(k)){seen.set(k,Q.length);Q.push(u);}const j=seen.get(k);if(i<j)edges.push([i,j]);
 }}
 return {Q,edges,open:false};
}

const a=bfs(2),b=bfs(3),c=bfs(4);
const key=u=>u.join(), bkeys=new Set(b.Q.map(key));
if(a.Q.length!==12||a.edges.length!==17||b.Q.length!==12||b.edges.length!==20||
   c.Q.length!==51||c.edges.length!==181||[a,b,c].some(x=>x.open))throw Error("components");
const h={},outer=c.Q.filter(u=>!bkeys.has(key(u)));
for(const U of c.Q){let k=Array.from({length:23},(_,j)=>j).filter(j=>!U.some(x=>x%23===j)).join(",");h[k]=(h[k]||0)+1;}
for(const [k,v] of Object.entries({"8":17,"17":5,"8,9":2,"8,17":19,"8,9,17":2,"5,17":5,"5,15,17":1}))
 if(h[k]!==v)throw Error("mod 23");
const bset=new Set(b.Q.map(key)),exits=b.Q.flatMap(u=>move(u,4).filter(v=>!bset.has(key(v))));
if(exits.length!==19||new Set(exits.map(key)).size!==19)throw Error("boundary");
const best=U=>U.reduce((x,y)=>density(x)>density(y)?x:y);
const ratio=x=>density(x)*1000000n/density(W);
if(ratio(best(c.Q))!==5824482n||ratio(best(outer))!==3052626n)throw Error("ratios");
console.log("12/17, 12/20, 51/181");
```
