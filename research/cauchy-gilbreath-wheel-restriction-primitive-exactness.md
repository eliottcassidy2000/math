# Filtering the primitive catalog is exact when the half-gap cap stays fixed

[Gauss's restricted old-catalog calculation](https://github.com/eliottcassidy2000/math/blob/ded5b2a26ccffc253da6d5181599dc7be6e9f0ff/research/gauss-gilbreath-old-primitive-price-under-new-wheel-primes.md) leaves room for new tiles when the connector cap increases. At the original cap 5, there is no such gap: filtering the complete old primitive catalog is sufficient for the **exact full marked packing optimum** on any stronger wheel, at every local span cutoff covered by the catalog.

**Proof.** Fix the root residues for all added primes. At a fixed start state, fixed physical interval, end state and fixed fourth-row word, the stronger-wheel group is precisely the old group intersected with the requirement that every visited site lie in the surviving site set. If an old group splits at a common marked seam, all the old prefixes concatenate with all the old suffixes. The new requirements depend separately on the sites in a prefix and those in a suffix, with the seam fixed in both. Restriction therefore commutes with this Cartesian product. The filtered factors may acquire more seams but cannot lose an old one. Split every stronger-wheel group at all its old common seams: this gives a product of filtered old primitives and deterministic paths, with exactly the same weight and length. Each factor obeys the original local span cutoff. Conversely, every filtered old factor is itself a legal stronger-wheel group at its endpoints, and deterministic paths can be played as ordinary moves. This proves equality of optima, including all maximizing lengths if one tracks lengths at ties. The argument applies to arbitrary fixed masks on physical sites, not only residue masks. It does not justify using a cap-5 catalog if larger half-gaps are permitted inside the new groups.

## Exact census at local span cutoff 39

Same span-625 frame and four-gap initialization as before. Values are full marked packing maxima for each viable residue of the root at the indicated added prime. Omitted phases cannot carry even an unmarked tape. Added primes 13,17,19,23 permit no cap-5 tape in this frame.

| Added prime | root residue: optimum |
|---:|---|
| 29 | 21: 9,437,184; 28: 18,874,368 |
| 31 | 23: 11,943,936 |
| 37 | 1: 2,654,208 |
| 41 | 28: 47,775,744 |
| 43 | 10: 28,311,552; 24: 28,311,552 |
| 47 | 6: 63,700,992; 7: 63,700,992 |
| 53 | 17: 37,748,736; 25: 28,311,552; 31: 113,246,208; 38: 113,246,208; 44: 28,311,552; 52: 18,874,368 |
| 59 | 1: 226,492,416; 15: 127,401,984; 17: 150,994,944; 25: 150,994,944; 27: 95,551,488; 41: 226,492,416 |

In particular, the selected old observation words can all fail modulo 53 even though the exact reoptimized packing there still has multiplicity 113,246,208. The multiplicity is not an upper bound on an unrestricted full observation fiber: that fiber can escape the chosen seams, as [Riemann's comparison](https://github.com/eliottcassidy2000/math/blob/6f3928e837e365ce6eabb49f6da5f0e44cd3c907/research/riemann-gilbreath-optimal-skeleton-vs-observation-fiber.md) already shows. Nothing here certifies consecutive primes.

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
  for(let e=0;e<5;e++)for(let j of T[i][e]){let y=S[j][1];if(u+y<=39&&s+u+y<=625)rec(j,u+y,w+e,g+y)}
 }rec(i,0,"","");
 for(let o of M.values())if(o.paths.length>1){
  o.paths.sort();
  let g={from:s,to:s+o.u,start:S[i],end:S[o.i],w:o.w,paths:o.paths};groups.push(g);
  let aa=g.paths.map(w=>trace(g.start,w)),key=x=>[x.t,x.s,...x.state].join(),B=aa.slice(1).map(a=>new Set(a.map(key))),common=aa[0].filter(x=>B.every(s=>s.has(key(x))));
  if(common.length===2)P.push(g);
 }
}

const G=new Map();for(const e of P){let i=id.get(e.start.join());if(!G.has(i))G.set(i,[]);G.get(i).push({...e,j:id.get(e.end.join()),offsets:e.paths.map(w=>{let s=e.from;return [...w].map(k=>s+=Number(k))})});}
function run(p,r){let good=s=>(r+2*s)%p;if(!good(0)||!good(625))return 0n;const D=Array.from({length:626},()=>new Map);
function init(s,E,k){if(k===4){D[s].set(id.get([(527+2*s)%W,...E].join()),1n);return;}for(let g=1;g<=5;g++){let n=s+g,q=527+2*n;if(!good(n)||![3,5,7,11].every(q0=>q%q0))continue;let A=[g],x=g;for(let e of E)A.push(x=Math.abs(x-e));init(n,A,k+1);}}init(0,[],0);
for(let s=0;s<625;s++)for(const [i,v] of D[s]){
 function put(j,n,q){let m=D[n];if(q>(m.get(j)||0n))m.set(j,q);}
 for(const a of T[i])for(const j of a){let n=s+S[j][1];if(n<=625&&good(n))put(j,n,v);}
 for(const e of G.get(i)||[]){let c=e.offsets.filter(a=>a.every(good)).length;if(c>1)put(e.j,e.to,v*BigInt(c));}
}
let m=0n;for(const v of D[625].values())if(v>m)m=v;return m;}
function row(p){const A=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(q=>(527+2*s)%q));let out=[];for(let r=0;r<p;r++){let B=A.filter(s=>(r+2*s)%p);if(B[0]!==0||B.at(-1)!==625||B.some((x,i)=>i&&x-B[i-1]>5))continue;out.push([r,String(run(p,r))]);}return out;}
const Q=[29,31,37,41,43,47,53,59], want=[[29,[[21,"9437184"],[28,"18874368"]]],[31,[[23,"11943936"]]],[37,[[1,"2654208"]]],[41,[[28,"47775744"]]],[43,[[10,"28311552"],[24,"28311552"]]],[47,[[6,"63700992"],[7,"63700992"]]],[53,[[17,"37748736"],[25,"28311552"],[31,"113246208"],[38,"113246208"],[44,"28311552"],[52,"18874368"]]],[59,[[1,"226492416"],[15,"127401984"],[17,"150994944"],[25,"150994944"],[27,"95551488"],[41,"226492416"]]]];
if(JSON.stringify(Q.map(p=>[p,row(p)]))!==JSON.stringify(want))throw Error("phase table");
```
