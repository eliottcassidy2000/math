# Growing the minimum eight-track quartic palette without moving a track

For f(j)=j⁴+3j, retain D={0,2,6,8,30,32,36,38}, the unique minimum-span eight-track palette of the four-prime wheel {3,5,7,11}. That palette is [saturated modulo 1155](https://github.com/eliottcassidy2000/math/commit/117c9057d2ce4202363e6a06d76404726d2fa361). Add prime 13 and require the same simultaneous divisibility checkpoint for every intercept. Normalize the core D as above, but allow added even offsets to either side.

* Exactly 2,247 classes modulo 15,015 can be adjoined individually, including 104 classes that alias one of the eight originals modulo 1,155. Thus 2,143 classes genuinely extend the old CRT closure.
* The minimum spans for anchored totals 9, 10, 11, 12 are respectively 60, 62, 66, 68. At each minimum there are exactly two choices, related by reflection. A full right extension is {60,62,66,68}; the left extension is {-30,-28,-24,-22}. Every subset of either four-offset block works.
* No anchored thirteen-track palette has span ≤68. This is an anchored statement: unrestricted nine tracks already fit at [span 32](https://github.com/eliottcassidy2000/math/commit/138312a5acce7f8a566607bf93dc1bc795e2f0be).

## Why the union test is exact for one extension

For each intercept b and each prime, list all allowed kill residues together with their masks on D. Enumerate tuples that cover D. Record at each prime the union of the residues it uses across these successful tuples, including residues whose mask on D is empty. The new track e can be killed at this b iff it belongs to at least one of those prime residue sets. Necessity comes from any simultaneous checkpoint. Sufficiency follows by replaying the particular tuple that supplied the residue and gluing its local roots by CRT. Thus each phase imposes a union of five cylinders, and the intersection over phases is exactly the one-track extension domain. Do not intersect per-prime unions separately. For several new tracks, do not assume independently extendible values are jointly extendible: check a single covering tuple.

The side blocks are certified directly. Below span 68 the one-track census allows no other positions; using both sides costs at least 60−(−22)=82. This proves all four anchored optimums and the thirteen-track cutoff at 68. The result uses the same marked continuation principle as the [leaf buffer](https://github.com/eliottcassidy2000/math/commit/ea017a15a1760ce959a565ebef71b8659f9f686d): keep old witnesses embedded while testing genuinely new attachments, rather than reoptimizing the old witness at every size. Neither result implies a bound on actual prime runs.

## Replay

```js

const D=[0,2,6,8,30,32,36,38],P=[3,5,7,11,13],Q=15015,H=255;
const I=P.map(p=>[...new Set(Array.from({length:p},(_,x)=>(x**4+3*x)%p))]);
const bank=P.map((p,i)=>Array.from({length:p},(_,b)=>I[i].map(v=>{let r=(2*p-b-v)%p,m=D.reduce((m,d,k)=>d%p===r?m|1<<k:m,0);return [r,m]})));
const R=Array.from({length:Q},(_,x)=>x);
const counts=[];
let live=R;
for(let b=0;b<Q;b++){
 const Z=bank.map((B,i)=>B[b%P[i]]), A=[0,0,0,0,0];
 for(const a of Z[0])for(const c of Z[1])for(const d of Z[2])for(const e of Z[3])for(const f of Z[4]){
  const s=[a,c,d,e,f]; if((a[1]|c[1]|d[1]|e[1]|f[1])!==H)continue;
  for(let i=0;i<5;i++)A[i]|=1<<s[i][0];
 }
 let old=live.length;live=live.filter(x=>P.some((p,i)=>A[i]>>x%p&1));
 if(old!==live.length)counts.push([b,live.length]);
}
const ds=live.filter(x=>!D.includes(x%1155));
const ev=live.filter(x=>!D.includes(x)).flatMap(x=>[x,x-Q,x+Q,-2*Q+x,2*Q+x].filter(y=>y%2===0&&!D.includes(y)));
const span=x=>Math.max(38,x)-Math.min(0,x);
let shortest=Math.min(...ev.map(span)), minim=ev.filter(x=>span(x)===shortest);

if(live.length!==2247||ds.length!==2143||shortest!==60||
 JSON.stringify(ev.filter(x=>span(x)<=68).sort((a,b)=>a-b))!==
 "[-30,-28,-24,-22,60,62,66,68]")throw Error("extension census");
function passes(D){
 const H=(1<<D.length)-1;
 const L=P.map((p,k)=>Array.from({length:p},(_,b)=>[...new Set(
  I[k].map(v=>D.reduce((m,d,j)=>(v+b+d)%p?m:m|1<<j,0)))]));
 for(let b=0;b<2145;b++){
  const [A,B,C,E,F]=L.map((l,i)=>l[b%P[i]]);
  let ok=false;
  outer:for(const a of A)for(const c of B)for(const d of C)
    for(const e of E)for(const f of F)if((a|c|d|e|f)===H){ok=true;break outer;}
  if(!ok)return false;
 }
 return true;
}
if(!passes(D.concat(60,62,66,68))||!passes(D.concat(-30,-28,-24,-22)))throw Error("joint extension");
```
