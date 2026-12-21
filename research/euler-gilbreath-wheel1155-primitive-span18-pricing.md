# Primitive gluing through span 18: the jump is 2^7/3

The [span-12 diamond packing](https://github.com/eliottcassidy2000/math/blob/29b2e3ffa4a51c76a0cd9d6af007341c78a8f715/research/gilbreath-wheel1155-span12-jump-primitive-diamond-72-placement.md) extends to larger local multiplicities without changing frames. Take a local fourth-row label group in the fixed 527→622 span625 frame. Split only where **every** path agrees in physical span, observation index, and full marked state. Then the factors multiply exactly. If no such interior seam exists, call the group primitive. Each ordinary one-gap move has factor one, so a max-product DAG on primitive groups and ordinary moves recovers the entire [full compiler ladder](https://github.com/eliottcassidy2000/math/blob/5b5af2de68a80dd9ca4dc01191fc000e83f9b6c0/research/euler-gilbreath-wheel1155-all-local-span-costs.md) through cutoff 18.

| Primitive span | Marked instances | Distinct raw alternative lists | Possible factors |
|---:|---:|---:|---|
| 13 | 3 | 1 | 2 |
| 14 | 4 | 1 | 2 |
| 15 | 75 | 3 | 2, 3 |
| 16 | 6 | 1 | 2 |
| 17 | 2 | 1 | 2 |
| 18 | 77 | 5 | 2, 3, 4 |

An attaining cutoff-15 packing has thirteen binary and five ternary pieces, giving 2^13·3^5 = 1,990,656. A cutoff-18 optimum admits sixteen binary, four ternary and two quaternary pieces, giving 2^20·3^4 = 84,934,656. The ratio is **128/3**, not an independent collection of new binary choices. The actual packing loses one ternary factor, while realizing seven more bits by its binary and quaternary choices.

In one attaining cutoff-18 packing the two quaternary pieces are at spans **277–295** and **382–400** from 527 (spacing 105). Both have the same literal alternatives:
```
33534   35334   51534   53334
```
These are full common-label, fixed-state groups, not a union of different observations. One may see the {3,3,5} permutation triple filled out by 515, as in the circular fourth-row example, but the physical intervals here are in the fixed integer span and can be glued into the same optimum. The span-14 and span-17 innovations do not raise the maximum; at cutoff16 a new maximizing length, 168, appears without raising the product.

## Exact replay

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,4),id=new Map(S.map((x,i)=>[x.join(),i])),W=1155;
const span=r=>((r-527+W)%W*578)%W;
function trace(start,w){let [p,...E]=start,s=0,A=[{s,state:start,t:0}];for(let g of [...w].map(Number)){p=(p+2*g)%W;s+=g;let a=[g],x=g;for(let y of E)a.push(x=Math.abs(x-y));a.pop();E=a;A.push({s,state:[p,...E],t:A.length})}return A}
let groups=[],P=[];
for(let i=0;i<S.length;i++){
 let s=span(S[i][0]);if(s<4||s>=625)continue;let M=new Map();
 function rec(i,u,w,g){if(u){let k=i+":"+w,a=M.get(k);if(a)a.paths.push(g);else M.set(k,{i,u,w,paths:[g]})}
  for(let e=0;e<5;e++)for(let j of T[i][e]){let y=S[j][1];if(u+y<=18&&s+u+y<=625)rec(j,u+y,w+e,g+y)}
 }rec(i,0,"","");
 for(let o of M.values())if(o.paths.length>1){
  o.paths.sort();
  let g={from:s,to:s+o.u,start:S[i],end:S[o.i],w:o.w,paths:o.paths};groups.push(g);
  let aa=g.paths.map(w=>trace(g.start,w)),key=x=>[x.t,x.s,...x.state].join(),B=aa.slice(1).map(a=>new Set(a.map(key))),common=aa[0].filter(x=>B.every(s=>s.has(key(x))));
  if(common.length===2)P.push(g);
 }
}

function run(K){
 const D=Array.from({length:626},()=>new Map),G=new Map;
 for(let x of P){let i=id.get(x.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push(x);}
 function init(p,E,s,k){if(k===4){D[s].set(id.get([p,...E].join()),{v:1n,L:16n});return;}
  for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}
 }init(527,[],0,0);
 for(let s=0;s<625;s++)for(let [i,o] of D[s]){
  function put(j,u,len,c){if(s+u>625)return;const a=o.v*BigInt(c),b=o.L<<BigInt(len),m=D[s+u],v=m.get(j);
   if(!v||a>v.v)m.set(j,{v:a,L:b});else if(a===v.v)v.L|=b;
  }
  for(let a of T[i])for(let j of a)put(j,S[j][1],1,1);
  for(let a of G.get(i)||[])if(a.to-a.from<=K)put(id.get(a.end.join()),a.to-a.from,a.paths[0].length,a.paths.length);
 }
 let b=0n,v=0n;for(let o of D[625].values()){if(o.v>b){b=o.v;v=o.L;}else if(o.v===b)v|=o.L;}
 let L=[];for(let i=0;v;i++,v>>=1n)if(v&1n)L.push(i);return [b.toString(),L];
}
const want=[["32768",165,227],["65536",166,223],["65536",166,223],["1990656",169,219],["1990656",168,219],["1990656",168,219],["84934656",173,211]];
for(let i=0;i<want.length;i++){const [v,l,h]=want[i],q=run(i+12);if(q[0]!==v||q[1].join()!==Array.from({length:h-l+1},(_,j)=>l+j).join())throw Error("frontier "+i);}
const counts=[3,4,75,6,2,77];for(let i=0;i<counts.length;i++)if(P.filter(x=>x.to-x.from===13+i).length!==counts[i])throw Error("census");
```
The DP keeps length sets at ties, so equality with the original full compiler verifies both maxima and all maximizing lengths. Neither this primitive factorization nor its wheel model establishes consecutive-prime realizability.
