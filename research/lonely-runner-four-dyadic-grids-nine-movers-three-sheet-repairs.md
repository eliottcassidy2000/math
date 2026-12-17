# Nine movers through four dyadic grids: exact third- and fourth-grid obstructions

Take 15 positive relative speeds at threshold 1/16, with **exactly nine** speeds of valuation 0 or 1, and no speed divisible by 32. The [sharp two-grid classification](https://github.com/eliottcassidy2000/math/blob/5de05ad2520839fdbe21f0a5709e67367492654e/research/lonely-runner-joint-dyadic-grid-twisted-trace-and-sharp-budget.md) gives 32 physical mark patterns that block both odd grids over 32 and 64. The coherent lifts of these patterns give the following refinement:

- With at most two valuation-two speeds, there is a lonely point on one of the /32, /64, /128 odd grids. Three valuation-two speeds are sharp. At equality, the twelve active speeds have **96 sign-reduced patterns modulo 128**, in three odd-dilation orbits: two all-odd-mover orbits and one with eight odd movers and a valuation-one mover.
- With exactly three valuation-two speeds and **nine odd movers**, there is always a lonely point on the union of the four odd grids up through /256. If there are instead eight odd movers and one valuation-one mover, then exactly **six** of the 4,096 coherent lifts of its orbit representative can still be blocked on /256 by the three remaining speeds. Each of those three speeds must have valuation three, one for each surviving sign class modulo 32.

These are finite grid statements under the stated profile, not the sixteen-runner conjecture. Both the valuation hypothesis and the actual speed-lift marks matter. This is the grid counterpart to [the first failure of the mod-31 endpoint bank](https://github.com/eliottcassidy2000/math/blob/228edea978456fa8ed110cb27a801591b018ea14/research/littlewood-lonely-runner-p31-two-sided-endpoint-bank-sharp-failure-37.md): adding a grid can force genuinely new blockers without exhausting the available times.

## Local arithmetic and proof of the enumeration reduction

For an odd numerator a and speed with valuation s, divide the modulus and the product by 2^s before testing distance. On /128, all speeds of valuation 3 or 4 are uniformly safe. A speed 4w with w odd is bad exactly when wa=±1 mod 32. Each such speed kills a **single sign class modulo 32** and all its odd numerator lifts. For the nine movers, keep both binary speed lifts from their /64 mark; for a chord, lift its odd part mod 32 to mod 64 and double. This gives the same two lifts, differing by 64, for both speed types. Then the minimum number of additional valuation-two speeds equals exactly the number of sign classes of the surviving /128 numerators. At equality the full list of repairs is forced modulo sign and 128. The replay uses the two-grid bit transport directly: choose one odd start per coarse site and add either its sole repairing chord or one antipodal odd start. Duplicate all-odd constructions are removed before counting. Together with the [marked arithmetic carry criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/21e59d12be4f03d80081832b715431c7765d4fe4/abstract-concepts/dyadic-runner-phase-lift-kleene-marked-tensor.md), this exemplifies why the projection of surviving points must occur *after* evaluating one shared lift.

On /256, a valuation-four speed is safe: the nearest possible nonzero product is exactly at the threshold, not strictly below it. A valuation-three speed kills a single sign class mod 32. Therefore the exact minimum cost in higher-valuation speeds is the number of surviving sign classes mod 32. At equality all repairs have valuation three. Common odd dilation permutes the numerator bank and takes a coherent lift to a coherent lift; this reduces the /256 check to the three stated orbits. The finite descent measure here is the number of still-unassigned lift bits, not an unbounded count of denominators.

One four-grid obstruction is the speed tuple
```
129,11,15,27,156,29,172,46,51,180,183,57,40,8,24
```
It is lonely at 1/7, so it is not a counterexample.

## Exact replay

```js
function third(N){
 const L=N/2,D=8*N;
 const mod=(x,m)=>(x%m+m)%m;
 const rep=M=>{let a=1,A=[];for(let i=0;i<M/4;i++){A.push(a);a=a*3%M;}return A;};
 const fine=rep(4*N), tr=rep(8*N), F=(1<<N)-1;
 const inv=(x,m)=>{for(let j=1;j<m;j+=2)if(j*x%m===1)return j;throw Error("inv")};
 const odd=fine.map(a=>inv(a,4*N)),ch=fine.slice(0,L).map(a=>2*inv(a,2*N));
 const bad=v=>tr.map(a=>N*Math.min(v*a%D,mod(-v*a,D))<D);
 const c=vs=>vs.map(v=>[bad(v),bad(v+4*N)]);
 // For valuation-one a lift of the relevant odd part mod 4N adds 4N to its speed.
 const seen=[new Set(),new Set()],bestSets=[new Set(),new Set()];
 const key=V=>V.map(v=>Math.min(mod(v,D),mod(-v,D))).sort((a,b)=>a-b).join(',');
 const scans=[new Map(),new Map()], ex=[null,null], all=[0,0], pts=[new Set(),new Set()];
 function scan(vs,type){
  const rows=c(vs);
  for(let s=0;s<1<<vs.length;s++){
   const lifted=vs.map((v,i)=>v+((s>>i)&1)*4*N), id=key(lifted);if(seen[type].has(id))continue;seen[type].add(id);
   let h=0,q=0;const hits=[];
   for(let k=0;k<tr.length;k++)if(!rows.some((r,i)=>r[s>>i&1][k])){
     h|=1<<(k%L);q++;hits.push(tr[k]);
   }
   let n=0;for(let m=h;m;m&=m-1)n++;
   const stat=n+":"+q;scans[type].set(stat,(scans[type].get(stat)||0)+1);all[type]++;
   if(n===3){const repair=Array.from({length:L},(_,k)=>k).filter(k=>h>>k&1).map(k=>4*inv(tr[k],2*N));bestSets[type].add(key([...lifted,...repair]));}
   if(!ex[type]||n<ex[type].n)ex[type]={n,q,vs:vs.map((v,i)=>v+((s>>i)&1)*4*N),hits};
  }
 }
 for(let u=0;u<1<<L;u++){
   let f=0;const O=[];for(let k=0;k<L;k++){const i=k+((u>>k)&1)*L;O.push(odd[i]);f|=(1<<i)|(1<<((i+1)%N));}
   for(let i=0;i<L;i++){
     if((f|1<<i|1<<(i+L))===F)scan([...O,ch[i]],1);
     const j=i+(((u>>i)&1)^1)*L;
     if((f|1<<j|1<<((j+1)%N))===F)scan([...O,odd[j]],0);
   }
 }
 const orbits=bestSets.map(B=>new Set([...B].map(k=>tr.map(a=>key(k.split(',').map(v=>a*Number(v)))).sort()[0])));return {N,all,minCounts:bestSets.map(s=>s.size),orbits:orbits.map(x=>[...x]),ex};
}
function fourth(V){
 const counts=Array(9).fill(0);
 for(let mask=0;mask<4096;mask++){
   const W=V.map((v,i)=>v+128*(mask>>i&1));
   let h=0;
   for(let a=1;a<128;a+=2)if(W.every(v=>{const r=v*a%256;return 16*Math.min(r,256-r)>=256;}))
     h|=1<<(Math.min(a%32,32-a%32)>>1);
   let n=0;for(let t=h;t;t&=t-1)n++;
   counts[n]++;
 }
 return counts;
}
const r=third(16);
if(r.all.join()!=="8192,8192"||r.minCounts.join()!=="64,32"||r.ex.some(e=>e.n!==3))throw Error("third");
if(r.orbits.map(s=>s.length).join()!=="2,1")throw Error("orbits");
const t=r.orbits.flat().map(k=>fourth(k.split(",").map(Number)));
if(t.map(a=>a.findIndex(n=>n>0)).join()!=="4,4,3"||t.map(a=>a[3]).join()!=="0,0,6"||t.some(a=>a.reduce((x,y)=>x+y,0)!==4096))throw Error("fourth");
const safe=(V,a,D)=>V.every(w=>16*Math.min(w*a%D,D-w*a%D)>=D);
const V=[129,11,15,27,156,29,172,46,51,180,183,57,40,8,24];
for(const D of [32,64,128,256])for(let a=1;a<D;a+=2)if(safe(V,a,D))throw Error("four-grid witness");
if(!safe(V,1,7))throw Error("lonely witness");
```
