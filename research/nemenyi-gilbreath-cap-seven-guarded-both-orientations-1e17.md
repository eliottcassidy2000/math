# The 96 cheapest cap-seven guard phases miss through 10¹⁷ in both orientations

For half-gap word 765154515673, take the 96 cutoff-37 guard classes of the [exact phase census](https://github.com/eliottcassidy2000/abstract-structures/blob/2f84f24555ed03acfa5c8fdf9a51e86740922dff/abstract-concepts/gilbreath-cap-seven-guard-37-exact-phase-census.md). I rebuilt all 96 by a residual mask DP and tested every start through 10¹⁷. The forward and reflected tape have separate counts:

| Orientation | Guarded starts | Survive marked wheel through 997 | Largest first rejecting prime |
|---|---:|---:|---:|
| Forward | 1,293,671 | 296 | 101,573 |
| Reflected | 1,293,668 | 287 | 35,983 |

Every candidate has a proper divisor at a selected address. The last forward veto is start 19,190,055,984,850,523 at offset +110; the last reverse veto is 91,800,685,332,485,147 at +44 (last refers to the rejecting-prime order, not the start order). The proof therefore excludes simultaneous primality on those guarded classes, not just a failure of adjacency. It does not exclude unguarded phases. Indeed the known genuine nine-run is outside these classes. This extends the earlier 10¹⁵ forward guarded exclusion; it is not an exclusion of all runs of this shape.

## Standalone verification

Use numerical arithmetic only on safe residue and lift indices; retain the height and surviving starts as BigInt. Reflect the start residue by −110−a, not just −a, so the endpoints of the marked tape remain aligned. For each later wheel prime the mark table stores a rejecting shifted residue. All candidates exceed every prime used in the sieve, so no divisor can merely equal the marked number.

```js
const Z=[0,14,26,36,38,48,56,66,68,78,90,104,110];
const H=Array.from({length:54},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
const R=H.filter(x=>(x+2)%3&&(x+3)%5), P=[7,11,13,17,19,23,29,31,37];
const full=(1<<R.length)-1;
const D=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(h=>(h+r)%p))
 .map(r=>[r,R.reduce((b,h,i)=>b|((h+r)%p?0:1<<i),0)]));
let layer=[new Set([0])];
for(const a of D)layer.push(new Set([...layer.at(-1)].flatMap(s=>a.map(([,b])=>s|b))));
let back=new Map([[full,[[]]]]);
for(let i=P.length-1;i>=0;i--){
 const o=new Map;
 for(const u of layer[i])for(const [r,b] of D[i]){
  const L=back.get(u|b);if(!L)continue;let f=o.get(u);if(!f)o.set(u,f=[]);
  for(const q of L)f.push([[P[i],r],...q]);
 }
 back=o;
}
const M=7420738134810, X=100000000000000000n;
const E=back.get(0).map(q=>{
 let a=0,m=1;for(const [p,r] of [[2,1],[3,2],[5,3],...q]){
  while(a%p!==r)a+=m;m*=p;
 }
 if(m!==M||H.some(h=>[[2,1],[3,2],[5,3],...q].every(([p,r])=>(h+r)%p)))
  throw Error("guard");
 return a;
});
if(new Set(E).size!==96)throw Error("phases");
const flags=new Uint8Array(101574),ps=[];
for(let p=2;p<flags.length;p++)if(!flags[p]){
 ps.push(p);for(let j=p*p;j<flags.length;j+=p)flags[j]=1;
}
for(const rev of [false,true]){
 const z=rev?Z.map(h=>110-h).reverse():Z;
 const T=ps.filter(p=>p>37&&p<=997).map(p=>{
  const a=new Int16Array(p);a.fill(-1);
  for(const h of z)a[(p-h%p)%p]=h;return [p,M%p,a];
 });
 let total=0,kept=[],max=0;
 for(const a of E){
  const b=rev?(M-(a+110)%M)%M:a;
  if(b<=101573)throw Error("small start");
  const lim=Number((X-BigInt(b))/BigInt(M));
  total+=lim+1;
  const rows=T.map(([p,m,v])=>[p,b%p,m,v]);
  outer:for(let k=0;k<=lim;k++){
   for(const [p,r,m,v] of rows)if(v[(r+m*(k%p))%p]!==-1)continue outer;
   kept.push(BigInt(b)+BigInt(M)*BigInt(k));
  }
 }
 for(const b of kept){
  let done=false;
  outer:for(const p of ps){if(p<=997)continue;
   const r=Number(b%BigInt(p));
   for(const h of z)if((r+h)%p===0){max=Math.max(max,p);done=true;break outer;}
  }
  if(!done)throw Error("unresolved "+b);
 }
 const want=rev?[1293668,287,35983]:[1293671,296,101573];
 if(String([total,kept.length,max])!==String(want))throw Error("census");
 console.log({rev,total,kept:kept.length,max});
}
```
