# One fixed nonmonotone bit of gap nine suffices

The raw gap-nine confusability graph is **bipartite**, even allowing the two tapes to choose separate wheel starts. This is different from the [complete graph on the four ordered bins](https://github.com/eliottcassidy2000/math/blob/b1d2a5fdd72c0fff4c1b1ca7709c4c6ea9fba8e4/research/gilbreath-slot-nine-quantizer-confusability-k4-and-binary-faults.md). The following one-bit function of the ninth half-gap x works for every width-13 pinned four-gram record:

- Normally return 1 precisely when x mod 15 belongs to {1,3,4,8}.
- Return 1 at x=12 and return 0 at x=16.

The two explicit exceptions are important: [no periodic function of just this slot suffices](https://github.com/eliottcassidy2000/math/blob/70c37dbcafbe677a47eeea0730cc4de4464c2744/research/gilbreath-fourgram-gap-nine-no-periodic-read.md). This bit is eventually periodic, not periodic. It partitions the raw positive integers, not the four ordered bins. One bit is necessary by any of the [literal ambiguous common-wheel records](https://github.com/eliottcassidy2000/math/blob/dfda73c8425c5dc01df46a9c22945c59add9ac15/research/gilbreath-width-thirteen-universal-slot-nine-quantizer.md). The pinned record supplies the two candidate depths for decoding.

## Proof structure

Use the [finite list of 36 marked first-hit templates](https://github.com/eliottcassidy2000/math/blob/27112dba58a6e9db1963f188851145819308ca96/research/gilbreath-fourgram-sharp-fixed-two-comparison-bits.md). In every template at least one value at slot 9 is already fixed. If the other value is free, the mod-3 and mod-5 admissibility tests confine its residue modulo 15 to the following disjoint lists. These are upper bounds, not assertions of realization.

| Fixed value at gap nine | Residues of the other value mod 15 |
|---:|---|
| 2 | 3 |
| 4 | 7 |
| 8 | 0,9,12 |
| 10 | 4 |
| 16 | 1 |

Thus each possible unresolved residue attaches to just one listed anchor. The fixed ninth-gap pairs on the literal templates are (4,10), (6,8), (6,12), and (8,12). The first three already have opposite colors. The **only** potentially bad pair, including when one value was initially free, is (8,12). With those values inserted, all remaining freedom is in the common last gap. If the prefixes already differ, independent residue feasibility of the last gap is necessary. If both prefixes are still live, invert their right edges to list every tail that could cause a disagreement. These finite checks reject (8,12) even with separate starts. This is exact for the wheel model and does not certify any consecutive-prime pair.

## Replay

Retain the pinned source JavaScript up through `const K=[...keep.values()];` and append this block. The initial source already defines the right-edge inversion `ex`.

```js

const P=[3,5,7,11,13,17,19,23]; const d=w=>{let j=0;while(w.length&&w[0]===1){w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));j++;}return j;};
function test(a,b,V,joint){const T=a[12], v=V.slice();
function admit(){return P.every(p=>{const m=w=>{let x=0,h=1;for(let j of w){x=(x+v[j])%p;h|=1<<x;}return h;};
const full=(1<<p)-1;return joint?(m(a)|m(b))!==full:m(a)!==full&&m(b)!==full;});}
if(v[T]!=null)return admit()&&d(a.map(i=>v[i]))!==d(b.map(i=>v[i]))?v:null;
const A=a.slice(0,12).map(i=>v[i]),B=b.slice(0,12).map(i=>v[i]),x=d(A),y=d(B);
if(x===y){if(x!==12)return null;for(const t of new Set([...ex(A),...ex(B)])){if(v.includes(t))continue;v[T]=t;if(admit()&&d([...A,t])!==d([...B,t]))return v;}return null;}
let z=0,n=1;
for(const p of P){let got=false;for(let r=0;r<p;r++){v[T]=r;let e=(w)=>{let x=0,h=1;for(let i of w){x=(x+v[i])%p;h|=1<<x;}return h;};const f=(1<<p)-1;if(joint?(e(a)|e(b))===f:e(a)===f||e(b)===f)continue;while(z%p!==r)z+=n;n*=p;got=true;break;}if(!got)return null;}
v[T]=z+n;return v;}

const color=x=>x===12?1:x===16?0:+[1,3,4,8].includes(x%15);
const residue=Array.from({length:15},()=>new Set()), fixed=new Set();
for(const [a,b,V0] of K){
 const A=a[8],B=b[8],v=V0.slice(),j=v[A]==null?A:v[B]==null?B:-1;
 if(v[A]==null&&v[B]==null)throw Error('two free ninth gaps');
 if(j>=0){
  const u=v[A]??v[B];
  for(let r=0;r<15;r++){
   v[j]=r;
   if([3,5].every(p=>ad(a,b,v.length,p,[1,2,4,v[3]].map(t=>t%p),false)&&
    (function check(){
     const f=w=>{let z=0,m=1;for(const i of w){z=(z+v[i])%p;m|=1<<z;}return m!==((1<<p)-1);};
     const t=v.indexOf(null);
     if(t<0)return f(a)&&f(b);
     for(let s=0;s<p;s++){v[t]=s;if(f(a)&&f(b)){v[t]=null;return true;}}v[t]=null;return false;
    })()))residue[r].add(u);
  }
  v[j]=null;
  if(u!==8||v.includes(12))continue;
  v[j]=12;
 }else fixed.add([v[A],v[B]].sort((x,y)=>x-y).join());
 if(v[A]!==v[B]&&color(v[A])===color(v[B])){
  if([v[A],v[B]].sort((x,y)=>x-y).join()!=='8,12')throw Error('unexpected pair');
  if(v.some((x,i)=>x==null&&i!==a[12]))throw Error('layout');
  if(test(a,b,v,false))throw Error('8 and 12 confusable');
 }
}
if([...fixed].sort().join('|')!=='4,10|6,12|6,8|8,12')throw Error('core');
if(JSON.stringify(residue.map(s=>[...s]))!=='[[8],[16],[],[2],[10],[],[],[4],[],[8],[],[],[8],[],[]]')throw Error('residue map');
for(let x=1;x<=31;x++)for(const u of residue[x%15])if(x!==u&&color(u)===color(x)&&!(x===12&&u===8))throw Error('color');
```
