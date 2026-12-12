# Exact two-packet precision Pareto frontier at dyadic half-length 16

Extend [Gauss's equal-depth packet tests](https://github.com/eliottcassidy2000/math/commit/d67cb42496b4bf7961fb5fca46c2893e0ff852cb) to unequal depths and every exponent. For each pair of odd exponents at half-length 16, choose how many uniformizer digits to read from each packet. Minimize (total digits, deepest read). Across all banks of at most two packets the complete nondominated set is
```
(total, deepest) = (26,26), (38,21).
```
The first is the single quartic (or the exponent-5 packet). The second is exponent 1 read to depth 17 and exponent 3 read to depth 21. Equal depth 21,21 wastes four digits. No pair saves total digits over a single packet, even though parallel reads save five levels of depth. This is for the 2048 physical rotation classes, not arbitrary integral lifts.

With exponents (1,3), the least depth needed on exponent 3 is 26 when exponent 1 is read to depth 0,...,16, and 21 for depths 17,...,32. With (1,5) the corresponding split is after depth 20 instead of 16. This gives a marked difference between the two packets that are equally good when used alone at this scale. These tables include the possibility of a zero-depth packet.

Exhaustiveness: modulo 4 all units have exponent dividing 32 by the [dyadic unit theorem](https://github.com/eliottcassidy2000/math/commit/f7f9a007b5a99397b29a00737a1b9023d105bf65); the Galois automorphism also depends only on the exponent modulo 32. Thus 16 residues, all prefix depths from 0 to 32, and rotation normalization exhaust the model. Run a monotone frontier scan, incrementing the first depth and testing whether the second depth can fall. Concatenate fixed-length prefixes and test injectivity. Across the frontier search there were 6,120,725 successful hash insertions, plus the first repeated key on each failing test.

## Replay

```js
const gen = (d,A)=>{const mask=(1<<d)-1,rot=x=>((x<<1)&mask)|(((x>>(d-1))^1)&1), seen=new Set(),tab=new Map(),out=[];
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
function divpi(c){const b0=(c[0]-c.slice(1).reduce((a,b)=>a+b,0))/2;const b=[b0];for(let i=1;i<d;i++)b[i]=b[i-1]+c[i];return b;}
let max=0,ans=[];
for(let u=0;u<=mask;u++){if(seen.has(u))continue;let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
const p=Array.from({length:d},(_,i)=>1-2*(u>>i&1)), a=p.map((x,i)=>(x-(i?p[i-1]:-p[d-1]))/2),t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-A*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});let z=t,s="";for(let k=0;k<A;k++)z=mul(z,a);
for(let j=0;j<2*d;j++){const b=z.reduce((a,b)=>a+b,0)&1;s+=b;z[0]-=b;z=divpi(z).map(x=>x&3);}
out.push(s); }return out;};
const d=16,V=Array.from({length:d},(_,i)=>gen(d,2*i+1)), rows=[];
for(let i=0;i<d;i++)for(let j=i;j<d;j++){
 let y=2*d+1;
 for(let x=0;x<=2*d;x++){
  function ok(t){
   const seen=new Set();
   for(let u=0;u<V[i].length;u++){
    const k=V[i][u].slice(0,x)+V[j][u].slice(0,t);
    if(seen.has(k))return false;seen.add(k);
   }
   return true;
  }
  if(y===2*d+1&&ok(2*d))y=2*d;
  while(y>0&&y<=2*d&&ok(y-1))y--;
  if(y<=2*d)rows.push([x+y,Math.max(x,y),2*i+1,2*j+1,x,y]);
 }
}
rows.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
let best=Infinity;
for(const r of rows)if(r[1]<best){console.log(r);best=r[1];}
```
