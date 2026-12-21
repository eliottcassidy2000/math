# Primitive gluing on the 1155 wheel: exact span-39 jump and forced windows

Continue [Euler's span-18 ladder](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md) and [Riemann's span-21 replacement](https://github.com/eliottcassidy2000/math/blob/620226d28d1c6673fd13d16cf4dd4fcfb5d4531e/research/riemann-gilbreath-wheel1155-span21-two-ternary-replacements.md). Keep the original fixed start 527, end residue 622, total half-gap span 625, and alphabet 1..5. The convention for the initial four gaps is unchanged: they seed the state and have packing weight one.

| Local half-gap cap | Maximum product | All maximizing lengths |
|---|---:|---|
| 18–20 | 84,934,656 | 173–211 |
| 21–27 | 150,994,944 | 173–208 |
| 28–38 | 226,492,416 | 173–204 |
| 39–45 | 339,738,624 | 173–200 |

The next jump after 28 is another factor of 3/2, at 39. One optimum uses fourteen binary, four ternary and four quaternary groups. Its new ternary group at offsets 112–151 has three paths `35154335424`, `35334515424`, and `53334515424`, all giving `10011020011`; start state is (751,4,1,1,0), end state (829,4,2,0,1).

## Which windows are forced?

Disable all primitive edges at a given length and start offset, not the underlying raw paths, and recompute on the primitive DAG. A loss certifies that every optimum at the stated cutoff uses some primitive edge at that window, even if no single marked edge is forced.

| Cutoff | Window disabled | New maximum |
|---|---|---:|
| 21 | 235–256 | 113,246,208 |
| 21 | 340–361 | 113,246,208 |
| 21 | 445–466 | 150,994,944 |
| 28 | 492–520 | 150,994,944 |
| 39 | 7–46 | 339,738,624 |
| 39 | 112–151 | 226,492,416 |

In particular at cutoff 39 the two placements are again spaced by 105, but only the second is forced. Banning any one marked span-39 edge alone does not lower the maximum. Thus a forced interval is not the same as a forced incoming state or label word.

## Why the product is exact

Fix the endpoints and the full fourth-row word of a local group. A seam specifies both its observation index and physical offset as well as the entire machine state. At an all-path seam the original alternatives are the Cartesian product of the two projected sets of subpaths: every prefix/suffix pairing is legal because it joins at the same marked state and recovers the same word, offset and endpoints. Equivalently the path-basis space factors as a tensor product across the seam. This is not true of a union of different states or even of seams prescribed by physical offset alone. A further common seam of a factor would lift to a common seam of the original group; hence taking all common seams gives the unique finest such factorization. Factoring never increases allowed span, and preserves length as well as multiplicity. This explains why the full and primitive compilers agree, independently of the census. The calculation is about the wheel language; it does not certify prime adjacency or infinite renewal.

## Replay

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,4),id=new Map(S.map((x,i)=>[x.join(),i])),W=1155;
const span=r=>((r-527+W)%W*578)%W;
function trace(start,w){let [p,...E]=start,s=0,A=[{s,state:start,t:0}];for(let g of [...w].map(Number)){p=(p+2*g)%W;s+=g;let a=[g],x=g;for(let y of E)a.push(x=Math.abs(x-y));a.pop();E=a;A.push({s,state:[p,...E],t:A.length})}return A}
let groups=[],P=[];
for(let i=0;i<S.length;i++){
 let s=span(S[i][0]);if(s<4||s>=625)continue;let M=new Map();
 function rec(i,u,w,g){if(u){let k=i+":"+w,a=M.get(k);if(a)a.paths.push(g);else M.set(k,{i,u,w,paths:[g]})}
  for(let e=0;e<5;e++)for(let j of T[i][e]){let y=S[j][1];if(u+y<=45&&s+u+y<=625)rec(j,u+y,w+e,g+y)}
 }rec(i,0,"","");
 for(let o of M.values())if(o.paths.length>1){
  o.paths.sort();
  let g={from:s,to:s+o.u,start:S[i],end:S[o.i],w:o.w,paths:o.paths};groups.push(g);
  let aa=g.paths.map(w=>trace(g.start,w)),key=x=>[x.t,x.s,...x.state].join(),B=aa.slice(1).map(a=>new Set(a.map(key))),common=aa[0].filter(x=>B.every(s=>s.has(key(x))));
  if(common.length===2)P.push(g);
 }
}

function run(K,ban){
 const D=Array.from({length:626},()=>new Map),G=new Map;
 for(let x of P){let i=id.get(x.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push(x);}
 function init(p,E,s,k){if(k===4){D[s].set(id.get([p,...E].join()),{v:1n,L:16n,R:[]});return;}
  for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1);}
 }init(527,[],0,0);
 for(let s=0;s<625;s++)for(let [i,o] of D[s]){
  function put(j,u,len,c,edge){if(s+u>625)return;const a=o.v*BigInt(c),b=o.L<<BigInt(len),m=D[s+u],v=m.get(j);
   if(!v||a>v.v)m.set(j,{v:a,L:b,R:edge?[...o.R,edge]:o.R});else if(a===v.v)v.L|=b;
  }
  for(let a of T[i])for(let j of a)put(j,S[j][1],1,1);
  for(let a of G.get(i)||[])if(a.to-a.from<=K&&!(ban&&ban(a)))put(id.get(a.end.join()),a.to-a.from,a.paths[0].length,a.paths.length,a);
 }
 let b=0n,v=0n,R;for(let o of D[625].values()){if(o.v>b){b=o.v;v=o.L;R=o.R;}else if(o.v===b)v|=o.L;}
 let L=[];for(let i=0;v;i++,v>>=1n)if(v&1n)L.push(i);return [b.toString(),L,R];
}
const expect=[
 [18,20,"84934656",211],[21,27,"150994944",208],
 [28,38,"226492416",204],[39,45,"339738624",200]
];
for(let [lo,hi,m,h] of expect)for(let k=lo;k<=hi;k++){
 const [v,L]=run(k);
 if(v!==m||L.join()!==Array.from({length:h-172},(_,i)=>173+i).join())throw Error("ladder "+k);
}
for(let [k,p,v] of [[21,235,"113246208"],[21,340,"113246208"],[21,445,"150994944"],[28,492,"150994944"],[39,7,"339738624"],[39,112,"226492416"]]){
 if(run(k,e=>e.from===p&&e.to-e.from===k)[0]!==v)throw Error("window "+p);
}
const G=P.slice();for(let k of [25,28,39,45]){
 P=G;const a=run(k);P=groups;const b=run(k);
 if(a[0]!==b[0]||a[1].join()!==b[1].join())throw Error("split "+k);
}
```

## Why the earlier window cannot compete at any price

The earlier candidate at 7 is not a reachable packing edge. The earliest legal four-gap initialization ends at offset 10, uniquely with `1243`. The entire initialization menu is `1243,1245,3432,3435,3453,3454`, ending at spans 10,12,12,15,15,16 respectively. Since span increases strictly, the local census at 7 contributes no full skeleton at any price. The late site has exact price threshold 2: with its price set to t the maximum at cutoff 39 is 226,492,416·max(1,t/2). Indeed the two rows (without/with the late site) have unit-price products 226,492,416 and 113,246,208. The unit-price row can equivalently be checked in the replay by setting the span-39 edge weight to one and augmenting the DP key by a bit denoting whether the edge has been used; collect the two maxima separately. At t=2, the maximizing length set is 173–204, since the with-site support 173–200 is contained in the without-site support.
