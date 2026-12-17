# Nine quartic tracks: sharp span 32 and a forced shared mod-13 kill

For the rail f(j)=j⁴+3j, normalize distinct even offsets D to min D=0. The bank {3,5,7,11,13} stops D if every integer intercept b allows one j for which each f(j)+b+d has some bank divisor. Extends the [four-prime CRT saturation check](https://github.com/eliottcassidy2000/math/commit/117c9057d2ce4202363e6a06d76404726d2fa361). The assertion that the older bank has global maximum eight is **not** needed.

Exact minimum span: **32**. All five palettes:
- 0, 2, 4, 6, 14, 20, 24, 30, 32
- 0, 2, 4, 10, 14, 22, 24, 30, 32
- 0, 2, 8, 10, 16, 22, 24, 30, 32
- 0, 2, 8, 10, 18, 22, 28, 30, 32
- 0, 2, 8, 12, 18, 26, 28, 30, 32

The first and last, and second and fourth, are reflections; the third is self-reflected. There are 12,870 candidates up to span 32 (choose eight from sixteen positive slots); 6,435 have smaller span. For the first palette at b=605 the unique tuple of killed subsets in prime order is {4}, {0,20,30}, {0,14}, {2,24}, {6,32}. In particular 6 and 32 cannot be assigned elsewhere. The reflected pair 0,26 on the last palette is forced at b=1306 by a separate mask check; reflection of the offsets does not in general reflect the quartic image or the intercept. For the middle three palettes, every phase has a cover leaving exactly one track exclusively to 13. For each outer palette this holds on 2144/2145 phases, with respective unique exceptions 605 and 1306, where two tracks are necessary. None of the five palettes has a four-prime cover at even one phase. An exclusive count of one does not mean the 13 mask itself is a singleton.

## Exact checker

At p, each local image v of f makes the residue class d≡−b−v available as a kill mask. Local choices glue by CRT. At 7, f is a permutation, so this mask bank never depends on b. Thus only 2145 intercept representatives are needed. The sum of local maximum mask sizes is a necessary precheck; the subsequent four-mask search and residual mask containment test are exact.

```js
const P=[3,5,11,13,7], V=P.map(p=>[...new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p))]);
function census(m,n){
 let tested=0,good=[], rejected=0;
 function pass(D){
  const H=(1<<n)-1;
  const L=P.map((p,k)=>{
   const a=Array(p).fill(0);D.forEach((d,j)=>a[d%p]|=1<<j);
   const w=x=>{let s=0;for(;x;x&=x-1)s++;return s};
   const ret=[];for(let b=0;b<(k===4?1:p);b++){
    const B=V[k].map(v=>a[(2*p-b-v)%p]).filter(Boolean);
    if(!B.length)B.push(0);
    let mx=Math.max(...B.map(w));ret.push({B,mx,b});
   }ret.sort((a,b)=>a.mx-b.mx);return ret;
  });
  if(L.reduce((s,a)=>s+a[0].mx,0)<n){rejected++;return false;}
  for(const a of L[0])for(const b of L[1])for(const c of L[2])for(const d of L[3]){
   let ok=false;
   outer:for(const x of a.B)for(const y of b.B)for(const z of c.B)for(const v of d.B){
    let missing=H&~(x|y|z|v);
    for(const u of L[4][0].B)if(!(missing&~u)){ok=true;break outer;}
   }
   if(!ok)return false;
  }return true;
 }
 function go(D,j){
  if(D.length===n-1){const a=D.concat(2*m);tested++;if(pass(a))good.push(a);return}
  for(;j<=m-(n-D.length-1);j++)go(D.concat(2*j),j+1);
 }
 go([0],1);return {m,tested,rejected,good};
}
let total=0, survivors=[];
for(let m=8;m<=16;m++){
 const r=census(m,9);total+=r.tested;survivors.push(...r.good);
}
const expected=[[0,2,4,6,14,20,24,30,32],[0,2,4,10,14,22,24,30,32],[0,2,8,10,16,22,24,30,32],[0,2,8,10,18,22,28,30,32],[0,2,8,12,18,26,28,30,32]];
if(total!==12870||JSON.stringify(survivors)!==JSON.stringify(expected))throw Error("census");

const ps=[3,5,7,11,13];
function covers(D,b) {
 const local=ps.map(p=>[...new Set(Array.from({length:p},(_,x)=>
  D.reduce((m,d,i)=>(x**4+3*x+b+d)%p?m:m|1<<i,0)))]);
 const full=(1<<D.length)-1, out=[];
 for(const a of local[0])for(const c of local[1])for(const d of local[2])
 for(const e of local[3])for(const f of local[4])
  if((a|c|d|e|f)===full)out.push([a,c,d,e,f]);
 return out;
}
const display=(D,b)=>covers(D,b).map(z=>z.map(m=>D.filter((_,i)=>m>>i&1)));
if(JSON.stringify(display(expected[0],605))!=="[[[4],[0,20,30],[0,14],[2,24],[6,32]]]"
 ||JSON.stringify(display(expected[4],1306))!=="[[[28],[2,12,32],[18,32],[8,30],[0,26]]]")throw Error("forced pairs");
for(const [i,D] of expected.entries())for(let b=0;b<2145;b++){
 const w=x=>x.toString(2).replace(/0/g,"").length;
 const min=Math.min(...covers(D,b).map(([a,c,d,e,f])=>w(f&~(a|c|d|e))));
 const want=(i===0&&b===605)||(i===4&&b===1306)?2:1;
 if(min!==want)throw Error("exclusive count");
}
```

Only wheel divisibility is asserted. A checkpoint might include a value equal to its own bank divisor, and live values need not be prime. The transfer to Gilbreath is the exact gluing of selected residue classes and the distinction between a necessary shared mark and a merely possible one, not a statement that prime gaps follow this polynomial rail.
