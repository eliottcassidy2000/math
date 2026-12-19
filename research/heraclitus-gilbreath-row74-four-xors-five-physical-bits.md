# Four XOR reports on five physical bits are exact for the eight-row reset at depth 74

December 19, 2026. Keep eight full off-wall color rows, source residues modulo 8, cap 36 and the existing early wall certificate on the finite 8,192-gap panel. In the [raw reset frontier](https://github.com/eliottcassidy2000/math/blob/496f992e069eb0697cc68e34617a2e5d378bf1d4/research/heraclitus-gilbreath-eight-nine-rows-sharp-reset-read-frontier.md), rows 74–75 required five raw bits. [Cauchy's disjoint-splice lower bound](https://github.com/eliottcassidy2000/math/blob/bd2254f294ea47feb4dfee70c5232795417a2c13/research/cauchy-gilbreath-disjoint-splices-xor-reset-lower-bounds.md) put arbitrary XOR reports between four and five. The gap closes at **four reports, using exactly five physical bits**.

## Explicit upper bank

Write each address as (append, depth); every bit is the binary 2's digit. Report:

1. the XOR of (136,10) and (153,19),
2. the raw bit at (491,79),
3. the raw bit at (4265,78),
4. the raw bit at (4448,78).

The first report is a function of two cells, not two transmissions. The full scan keeps its running discrepancy parity until append 153, then requires zero. The other reports impose literal bit checks. The scan retains the right integer diagonal, and for each state an OR of flags for earlier nonbinary depths. Only flags still reachable at the very end can refute a whole-panel reset. The measured transcript permits a hot cell at depth 73 but not at 74 or 75 with **this** packet. The proof only needs that rows 74–75 are clear; it does not exclude a different four-report packet for depth 73. No wheel predicates or wall colors are used by the new off-wall scan. The fixed site/bit startup still supplies the wall of that row.

## Why four transmissions and five physical touches are necessary

The four exact bad tapes used here have disjoint discrepancy regions in append order: 153–213, 486–508, 4259–4288, 4434–4490. Each exhibits a hot item at row 75 and replays the complete eight-row inputs and the known early startup. Their shallow and deep diagonals rejoin between regions. Hence any nonempty subset can be combined, giving all fifteen nonzero sums of four independent discrepancy vectors; no disagreement with the true tape remains above row 83. A three-output linear map must kill at least one of these sums, so it cannot certify row 75 (nor the earlier row 74). The replay explicitly tests every nonempty combination. The five-touch lower bound is separate: if a packet touched only four addresses, revealing all four raw values would be at least as informative, contradicting the exact five-read minimum in the raw frontier.

In the uniform translated-pair model, the fifteen deltas furthermore make a 16-word clique on these five physical inputs. Composing the four clean reports above with binary codes for 16 messages therefore gives exact additional report budgets **4, 5, 7, 8** at required distances 1–4, with no change to the five touched addresses. For distance 2 append parity; for distance 3 use the binary [7,4,3] Hamming code and rule out length 6 by the 16 disjoint radius-one balls; distance 4 follows by parity extension for the upper bound and puncturing for the lower. The uniform requirement is important for the nonlinear clique argument. This settles the specific finite observation model, not the unbounded prime conjecture.

## Standalone replay

```js
function panel(){
 const p=[], s=new Uint8Array(90000);
 for(let k=2;p.length<8194;k++)if(!s[k]){p.push(k);for(let i=k*k;i<s.length;i+=k)s[i]=1;}
 return p.slice(2).map((q,i)=>(q-p[i+1])/2);
}
const A=panel();const depth=83;
const di=(v,u)=>{let d=[u];for(let i=0;i<Math.min(v.length,depth);i++)d.push(Math.abs(d[i]-v[i]));return d;};
const T=[[]];for(const u of A)T.push(di(T.at(-1),u));
const code=d=>String.fromCharCode(...d);



function scan(C,early,late){
 const E=new Map();for(const [n,j,b] of early){if(!E.has(n))E.set(n,[]);E.get(n).push([j,b]);}
 const L=new Map();for(const [n,j,b] of late){if(!L.has(n))L.set(n,[]);L.get(n).push([j,b]);}
 const end=Math.max(0,...E.keys());let S=[{d:[],p:0,h:0}],seen=0;
 for(let n=1;n<=8192;n++){
   const a=T[n],Q=new Map();
   for(const s of S)for(let u=a[0]%8||8;u<=36;u+=8){
     const f=di(s.d,u);
     if(f.some((z,j)=>j>0&&j<=C&&j!==n-1&&((z^a[j])&7)))continue;
     if((L.get(n)??[]).some(([j,b])=>(f[j]^a[j])&(1<<b)))continue;
     let p=s.p;for(const [j,b] of E.get(n)??[])p^=((f[j]^a[j])>>b)&1;
     if(n===end&&p)continue;
     let h=s.h;
     for(let r=73;r<=76;r++)if(r<n-1&&f[r]>1)h|=1<<(r-73);
     const k=code(f)+"|"+p,o=Q.get(k);if(o)o.h|=h;else Q.set(k,{d:f,p,h});
     seen|=h;
   }
   S=[...Q.values()];if(!S.length)throw Error("actual tape lost");
 }
 const decode=h=>[73,74,75,76].filter((r,i)=>h&(1<<i));
 return {seen:decode(seen),alive:decode(S.reduce((q,s)=>q|s.h,0))};
}
function literal(edits,R){
 let a=A.slice(),b=A.slice(),lo=Infinity,hi=-Infinity, maxes=[];
 for(const [i,u] of edits){if(u<1||u>36||(u-b[i])%8)throw Error("edit");b[i]=u;}
 for(let r=0;r<=83;r++){
  let h=[];
  for(let i=0;i<a.length;i++)if(a[i]!==b[i]){
   if(r<=R&&(r===0||i!==0)&&((a[i]^b[i])&7))throw Error("color");
   lo=Math.min(lo,r+i+1);hi=Math.max(hi,r+i+1);
   if(b[i]>1&&r>=74)h.push([i+r+1,b[i]]);
  }
  if(r>=74)maxes.push([r,h]);if(r===83){if(h.length||a.some((x,i)=>x!==b[i]))throw Error("not merged");break;}
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));
 }
 return {lo,hi,maxes};
}
const early=[[136,10,1],[153,19,1]],late=[[491,79,1],[4265,78,1],[4448,78,1]];
const s=scan(8,early,late);
if(s.alive.includes(74)||s.alive.includes(75))throw Error("not a reset");
const E=[[[152,34]],[[485,35],[486,12],[487,14],[490,17],[491,18],[492,27],[493,9],[494,19],[495,21],[496,9],[497,30],[498,21],[500,13],[501,15],[504,11],[505,12]],[[4258,35]],[[4433,36]]];
const intervals=E.map(e=>literal(e,8));
for(let i=0;i<4;i++){
 if(!intervals[i].maxes.find(a=>a[0]===75)?.[1].length)throw Error("witness has no hot cell");
 if(i&&intervals[i-1].hi>=intervals[i].lo)throw Error("witness overlap");
}
for(let m=1;m<16;m++){
 const edits=E.flatMap((e,i)=>(m>>i)&1?e:[]);
 const r=literal(edits,8);
 if(!r.maxes.find(x=>x[0]===75)?.[1].length)throw Error("bad combined splice");
}
console.log({s,intervals:intervals.map(r=>[r.lo,r.hi]),combinedWitnesses:15});

```
