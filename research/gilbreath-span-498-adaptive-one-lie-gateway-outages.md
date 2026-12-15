# Only six adaptive residue reads with the hole, nine without it

Use the six-round deadline, 432 destinations and 90 gateways of the [joint one-lie and outage frontier](https://github.com/eliottcassidy2000/math/blob/c334443deaec740bfb1163ad0d2a8de043e3cd0f/research/gilbreath-span-498-joint-one-lie-and-gateway-outages.md). An arbitrary single wrong residue answer may occur. After the reads, the adversary may remove gateways, so one must preserve a common set of feasible gateways for every compatible destination. The marked hole, when supplied, is truthful, free, and not subject to the lie. Adaptive reads can be repeated and count on every use.

| Common gateways required | 15 | 21 | 25 | 27 |
|---|---:|---:|---:|---:|
| Exact adaptive reads, hole supplied | 5 | 6 | 6 | 6 |
| Exact adaptive reads, no hole | 5 | 8 | 9 | 9 |
| Exact fixed reads, hole supplied | 5 | 9 | 10 | 10 |
| Exact fixed reads, no hole | 6 | 9 | 12 | 15 |

Thus the full guarantee of 27 common gateways, enough for 26 subsequent outages, requires **six adaptive reads with the hole and nine without it**, versus ten and fifteen fixed. A destination with only 27 feasible gateways precludes a guarantee of 28 with any strategy. With the hole supplied, the exact read counts at half-offsets (40,43,58,106,151,154,175) are (6,5,5,5,6,3,5). Modulus 97 is an optimal first unmarked read for the 27 target. The counts are worst-case, not averages.

## Exact recurrence and completeness

Let Z be the set of destinations consistent with zero discrepancies so far and E the set consistent with exactly one. They are disjoint. A report can be stopped when the intersection of feasible gateway masks over Z∪E has at least T elements. For a query and an answer with exact fiber F, the successor is
```
Z' = Z ∩ F,
E' = (E ∩ F) ∪ (Z ∖ F).
```
Enumerate the column's allowed values and one additional answer with empty fiber. Ignore empty successor states. A query constant on Z∪E is never necessary in an optimal worst-case tree: the truthful answer reproduces the whole current state, so omitting that query and taking its truthful continuation cannot make the guarantee worse. That includes the constant residue coordinates. Otherwise all six choices are tested, and a node is feasible at depth k iff there is a choice for which every possible report is feasible at k−1. Induction on the depth proves optimality as well as constructing the policy, and keeps the future gateway exclusions outside the computation until after a leaf. The step cannot be run using just Z∪E: the destinations in Z can survive another wrong answer, whereas those in E cannot.

## Reproduction

Use the [pinned pair enumerator](https://github.com/eliottcassidy2000/math/blob/614252e2c67a6b3e3bd5996e6660f06c83cabb42/research/gilbreath-span-498-blocker-batching-exact-graph-metric.md) with `return q;` inserted before its optional distance block, closing the function there. Do not execute the original final call. The loader below uses the [exact seven bridge types](https://github.com/eliottcassidy2000/math/blob/480bf11567550936ce14e4bbd58057d0920d31a2/research/gilbreath_span_498_five_site_triple_gate_certificate_20261215.md) and checks the old/new boundary counts. The same data reproduce the previously published fixed 27 optima and both five-distinct-read guarantees when passed to the fixed solver. Distances use pair moves on either side, with one crossing taking one round, as in the [deadline model](https://github.com/eliottcassidy2000/math/blob/f7efa374110c17c98a6726b4d1f93e87b3b079b6/research/weil_gilbreath_span_498_minimum_gateway_menu_and_reads.md).

```js
const P=R.slice(0,-1).map(r=>r[0]), ix=[47,97,113].map(p=>P.indexOf(p));
const old=component(R,O), U=Array.from({length:250},(_,i)=>i).filter(t=>!O.includes(t));
const h=s=>U.filter(t=>!P.some((p,i)=>t%p===s.charCodeAt(i)));
const cases=[[43,43],[58,79],[57,79],[57,41],[43,79],[78,79],[78,62]];
const e=[];
for(let i=0;i<old.length;i++){
 const a=old[i];
 if(a.charCodeAt(ix[0])!==10||a.charCodeAt(ix[1])!==26)continue;
 for(const [r97,r113] of cases)if(a.charCodeAt(ix[2])===r113){
  const b=a.split("");for(let j=0;j<3;j++)b[ix[j]]=String.fromCharCode([32,r97,10][j]);
  const s=b.join(""); const z=h(s);if(z.length===1&&z[0]===151)e.push([i,s]);
 }
}
const targets=[...new Set(e.map(z=>z[1]))];
if(old.length!==1160||e.length!==154||targets.length!==90)throw Error("bridge count");
const R2=R.map(([p,r],i)=>[p,i<P.length?targets[0].charCodeAt(i):r]),dest=component(R2,O),at=new Map(dest.map((x,i)=>[x,i]));
if(dest.length!==432)throw Error("new");
function graph(rows){const G=rows.map(()=>[]);for(let i=0;i<rows.length;i++)for(let j=0;j<i;j++){
 let d=0;for(let t=0;t<P.length;t++)if(rows[i][t]!==rows[j][t]&&++d>2)break;
 if(d<=2){G[i].push(j);G[j].push(i);}
}return G;}
function bfs(G,i){const d=new Int16Array(G.length).fill(-1),q=[i];d[i]=0;for(let k=0;k<q.length;k++)for(const j of G[q[k]])if(d[j]<0){d[j]=d[q[k]]+1;q.push(j);}
 if(q.length!==G.length)throw Error("disconn");return d;}
const go=graph(old),gn=graph(dest),sd=bfs(go,0), H=dest.map(s=>h(s)[0]);const variable=P.filter((p,i)=>dest.some(s=>s[i]!==dest[0][i]));
const B=dest.map(s=>variable.map(p=>s.charCodeAt(P.indexOf(p))));
const gate=targets.map(s=>{const a=Math.min(...e.flatMap(([i,t])=>t===s?[sd[i]+1]:[])),u=at.get(s);
 return [...bfs(gn,u)].map(x=>a+x);
});
const masks=dest.map((_,i)=>gate.reduce((m,t,j)=>m|(t[i]<=6?(1n<<BigInt(j)):0n),0n));
const data={variable,B,H,masks:masks.map(String),distBank:gate};


function adaptive(data,T,marked){
const {variable,B,H,masks}=data,N=B.length, U=(1n<<BigInt(N))-1n,G=masks.map(BigInt),all=(1n<<90n)-1n;
const A=variable.map((_,j)=>[...new Set(B.map(b=>b[j]))].map(v=>B.reduce((s,b,i)=>s|(b[j]===v?1n<<BigInt(i):0n),0n)));
const idx=new Map(B.map((_,i)=>[1n<<BigInt(i),i]));
const Gc=new Map(),m=new Map();
function pop(x){let k=0;while(x){x&=x-1n;k++;}return k;}
function sufficient(S){
 if(Gc.has(S))return Gc.get(S);
 let z=all,x=S;
 while(x){const b=x&-x;x^=b;z&=G[idx.get(b)];if(pop(z)<T){Gc.set(S,false);return false;}}
 Gc.set(S,true);return true;
}
let call=0;
function solve(Z,E,k){
 if(sufficient(Z|E))return 0;
 if(!k)return -1;
 const tag=(Z+((E)<<BigInt(N))).toString(36)+":"+k;
 if(m.has(tag))return m.get(tag);call++;
 for(let j=0;j<A.length;j++){
  const S=Z|E;
  if(A[j].some(z=>(z&S)===S))continue;
  const steps=[];
  for(const F of [...A[j],0n]){
   const z=Z&F,e=(E&F)|(Z&~F);
   if(z|e)steps.push([z,e]);
  }
  steps.sort((a,b)=>pop(b[0]|b[1])-pop(a[0]|a[1]));
  if(steps.every(([z,e])=>solve(z,e,k-1)>=0)){m.set(tag,j+1);return j+1;}
 }
 m.set(tag,-1);return -1;
}
const start=(marked?[...new Set(H)].sort((a,b)=>a-b):["all"]).map(h=>[h,marked?H.reduce((S,z,i)=>S|(h===z?1n<<BigInt(i):0n),0n):U]);
const out=[];
for(const [h,S] of start){
 let k=0,r;while((r=solve(S,0n,k))<0)k++;
 out.push([h,k,r?variable[r-1]:null]);
}
return {T,marked,call,cache:m.size,out};
}

const cases=[15,21,25,27];
const out=cases.map(T=>[true,false].map(marked=>adaptive(data,T,marked)));
const worst=out.map(pair=>pair.map(v=>Math.max(...v.out.map(z=>z[1]))));
if(String(worst)!=="5,5,6,8,6,9,6,9")throw Error(String(worst));
if(String(out[3][0].out.map(x=>x[1]))!=="6,5,5,5,6,3,5")throw Error("hole detail");
console.log(out);
```

## Archive routes

- [Rule 30 orbit-signalizer]( https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/01-canon/theorems/THM-3511-rule30-orbit-signalizer-gap-renormalization-and-shallow-portrait-hostile.md ) gives an exact static query-bank benchmark and a shallow-portrait collision. The analogy is to preserve the full conditional state across reads, not to transfer the orbit model to blocker assignments.
- [Signed endpoint component split](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/01-canon/theorems/THM-2162-signed-endpoint-cocycle-and-bv-component-split.md) distinguishes two decompositions that lose different witnesses. Here the split records who has already spent the lie, while the intersection is evaluated on both sets together.
- [Cross-time target/future diagonal](https://github.com/eliottcassidy2000/math/blob/9da898f637e9c48c726105b7de2331c3130c596f/01-canon/theorems/THM-2616-cross-time-target-future-diagonal-and-principal-action-no-go.md) keeps the delayed option before imposing consistency. Here the later outage set is deliberately not guessed in advance: all eventual choices must be available from one common intersection at the leaf.

This finite adaptive decision result is for the fixed residue-cover model; it does not imply that an actual consecutive-prime packet traverses a gateway.
