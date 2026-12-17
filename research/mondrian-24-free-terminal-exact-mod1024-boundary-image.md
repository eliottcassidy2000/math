# The two tenth-bit Mondrian charts impose exactly the same free boundaries

The [free-terminal four-tile contradiction](https://github.com/eliottcassidy2000/math/commit/4b8bb5cdeea2bb5f77ee1c453adb80762b691397) kills the alternative valuation word at modulus 2048. Before that veto, the two named valuation charts have **identical** images on the free terminal pair at modulus 1024:
```
W ≡ 256 mod 512,
normalized height H ≡ 0 mod 4,
```
with no cross-condition between W and H. There are 512 terminal pairs. Each fiber has exactly 2^80 marked coordinate assignments in each chart, so all 2^89 free-boundary assignments are equally distributed. Not only does the published pair admit the rival: **no tenth-bit boundary-only observation distinguishes the two charts**, even with both values read in full. This is conditional on these two already identified valuation words; it does not classify other words after freeing the boundaries.

The proof is affine linear over F₂. Keep lower origins pinned and leave both upper terminals as variables in the tenth-bit borrow equations. Reduce the twenty terminal coordinate-bit functionals against the resulting echelon system. The high width bit (bit 9) and the eight height bits 2 through 9 have joint rank nine; all other width bits are fixed to the mask 256 and both lower height bits vanish. The absence of additional relations follows from the rank, not from independent single-bit support checks. The fixed-terminal count was already computed in the [tenth-bit census](https://github.com/eliottcassidy2000/math/commit/0dabc027391af371ba01495eeee50b0b845f9cd2); affine fibers of one projection have equal size.

```js
const G=[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]]];
const word=[[8,8,8,7,7,1,1,0,0,1,0,1,0,3,7,6,4,3,7,8,6,4,8,8],[8,8,8,7,7,4,4,3,2,2,0,0,3,0,7,6,4,0,7,8,6,4,8,8]];
function equations(w){
 let n=0;
 const maps=[14,13].map((s,j)=>Array.from({length:s},(_,v)=>
  Array.from({length:11},(_,b)=>v===0?0n:1n<<BigInt(++n))));
 const base=new Map;
 function insert(x){
  while(x>1n){const j=x.toString(2).length-1;
   if(!base.has(j)){base.set(j,x);return;}
   x^=base.get(j);
  }
  if(x)throw Error("mod-1024 inconsistency");
 }
 function normal(x){
  for(let i=n;i>=1;i--)if(base.has(i)&&((x>>BigInt(i))&1n))x^=base.get(i);
  return x;
 }
 const f=w.map((k,e)=>{
  let q=0n,terms=[];
  for(let s=0;s<2;s++){
   const [u,v]=G[s][e],[a,b]=[maps[s][u],maps[s][v]],d=s===0?k:8-k;
   for(let j=0;j<=d;j++)insert(a[j]^b[j]^BigInt(j===d));
   q^=a[d+1]^b[d+1]^a[d];terms.push([a[d+2]^b[d+2],a[d+1],b[d+1],a[d]]);
  }
  insert(q);return terms;
 });
 const bit=(x,i)=>Boolean(x>>BigInt(i)&1n);
 const support=x=>Array.from({length:n+1},(_,i)=>i).filter(i=>bit(x,i));
 const mon=(i,j)=>{if(i<j)[i,j]=[j,i];return !j||i===j?i:n+1+i*(i-1)/2+j-1;};
 function mul(a,b){
  let x=0n;for(const i of support(a))for(const j of support(b))x^=1n<<BigInt(mon(i,j));return x;
 }
 const pol=f.map(t=>t.reduce((P,values)=>{
  const [d,a,b,z]=values.map(normal);return P^d^mul(a,1n^b)^mul(1n^a^b,z);
 },1n));
 return {n,base,mon,pol,bit,maps,normal};
}

for(const [i,w] of word.entries()){
 const {n,maps,normal,base}=equations(w);
 const rows=maps.flatMap(A=>A.at(-1).slice(0,10).map(normal));
 const piv=new Map();
 for(let v=1;v<=n;v++){
  let c=rows.reduce((x,r,i)=>x|Number(r>>BigInt(v)&1n)<<i,0);
  while(c){let j=c&-c;if(!piv.has(j)){piv.set(j,c);break;}c^=piv.get(j);}
 }
 const b=rows.reduce((x,r,i)=>x|Number(r&1n)<<i,0);
 let allowedMask=(1<<9)|(255<<12);
 if(piv.size!==9||(b&~allowedMask)!==256||
    [...piv.values()].some(x=>x&~allowedMask))throw Error([i,piv.size,b]);
}

```
