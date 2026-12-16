# First rejoining triple and quadruple over the width-eight 770 stem

Continue the fixed stem `(50,10)^4, 210^8, (770,10)^4` with exactly two width-eight blocks on each arm. The two masks are alternating `(E,10)^4` and full `E^8`. Marks are of the form `10+40a`; each arm has marks `E>1540, F>2E`. A pooled arm collection must have a common integer endpoint and, at each prime, one starting residue that avoids every address of its union. This extends the [sharp two-arm cap](https://github.com/eliottcassidy2000/math/blob/a8796a0419957caa3a73c975a7c5b8c063c5f6d5/research/ramanujan-gilbreath-first-sharp-recombining-diamond-width-eight.md).

| Arms | Sharp cap | First (unique unordered) mark/mask collection | Exit | Distinct addresses |
| --- | ---: | --- | ---: | ---: |
| 3 | 16010 | AA (3770,16010), AA (4250,15530), AA (5930,13850) | 84240 | 69 |
| 4 | 67970 | AA (8450,67970), AA (12650,63770), AA (16370,60050), AF (2090,37170) | 310800 | 84 |

A means alternating, F means full. The triple adds just one arm to the sharp two-arm diamond. The sharp quadruple changes the exit and uses a full block on one arm. CRT-safe starting representative for the triple is `5118347045916503506082441` modulo the product of primes through 69; for the quadruple it is `244352568661388233608512963231321` modulo the product of primes through 84.

## Pairwise feasibility makes a false three-arm certificate

The least cap for three rejoining arms for which **each pair** can share a starting residue on every wheel but **all three cannot** is **49970**. The unique first fake has AA (3410,49970), AA (5930,47450), FA (12810,27770), and endpoint 218640. Modulo 23 the three pairs have singleton safe starting residues 17, 6, and 11 respectively. Their intersection is empty; 23 is the only wheel veto for the triple. Thus a graph of pairwise legal arms may be used for pruning, not as the full certificate.

## Exhaustion

The stem has only residues 0 and 2 modulo 3, and ends at 0. A legal full block is stationary modulo 3, and a legal alternating mark is 2 modulo 3 since its short mark is 1 modulo 3. Both legal blocks return to 0, so the same restriction applies at the second seam. Combined with the 40-mark step this gives the progressions 90 and 50 modulo 120. The replay exhausts both masks at each seam under the claimed caps; it groups by exact integer exit and prunes pairs only when they already fill a wheel. At most `25+15k+1` distinct addresses appear for k arms, so primes beyond 86 are unnecessary for k≤4 (the largest prime ≤86 is 83). The replay explicitly verifies the depth-eight first hit at every occupied seam of each displayed arm. In the lower-bound direction it is safe to enumerate a superset without testing first-hit legality at every node.

## Archive draws and scope

* [Tournament sunflower test](https://github.com/eliottcassidy2000/math/commit/ecb6cfe4861dbf09cdbe1f6d0a8fc6b6d3dd5ba4): keep the fixed stem separate from the petals; a shared core and pairwise petal checks do not establish a pooled conclusion.
* [Steiner tournament/quasigroup test](https://github.com/eliottcassidy2000/math/commit/22b937bb4f0492e66021b4c1ae7b35362ecf780d): distinguish pair incidence from ternary incidence. Here the projected pair graph has a triangle absent from the actual simplicial complex of compatible families.
* [Tropical tournament comparison](https://github.com/eliottcassidy2000/math/commit/e655fb8612b896acf7a333bf1c63ceefe7d15697): use the max of the final marks as the cap; the weighted compatibility problem uses that max and an independent wheel test, not a sum of costs or an additive tournament invariant.

The shared-height and same-address atlas cards motivate retaining integer exits rather than their residues. The nearby full-ending wheel gates answer a different width-dependent question. Late layered or rejoining constructions at prescribed limits do not give these finite minima at a frozen early stem. Neither the synthetic finite tapes nor these exact cutoffs imply an occurrence among actual consecutive primes, let alone the prime-2 boundary of Gilbreath.

## Exact replay (Node.js)

```js

const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1};
const P=Array.from({length:84},(_,i)=>i+2).filter(prime);
const tape=(D,t)=>Array.from({length:8},(_,i)=>!t&&i%2?10:D);
const base=[...tape(50,0),...tape(210,1),...tape(770,0)];
const offsets=(g)=>{let o=[0];for(let v of g)o.push(o.at(-1)+v);return o};
const full=(a,p)=>new Set(a.map(x=>x%p)).size===p;
const bad=A=>P.filter(p=>p<=A.length&&full(A,p));
const union=G=>[...new Set(G.flatMap(o=>o.X))];

function search(cap,k,phantom=false){
 const bins=new Map;let singles=0;
 for(const a of [0,1])for(const b of [0,1])for(let E=a?90:50;2*E<cap;E+=120){
   if(E<=1540)continue;
   const g=[...base,...tape(E,a)];
   if(bad(offsets(g)).length)continue;
   for(let F=b?90:50;F<=cap;F+=120){
    if(F<=2*E)continue;
    const X=offsets([...g,...tape(F,b)]);
    if(bad(X).length)continue;
    singles++; const end=X.at(-1),Y=bins.get(end)??[];
    Y.push({mark:[a,b,E,F],X});bins.set(end,Y);
   }
 }

 const rows=[];
 for(const [end,B] of bins){
  function visit(G,i){
   if(G.length===k){const U=union(G),v=bad(U);
    if(phantom?v.length:!v.length)
     rows.push({end,c:Math.max(...G.map(g=>g.mark[3])),G:G.map(g=>g.mark),v,n:U.length});
    return;
   }
   for(let j=i;j<=B.length-(k-G.length);j++){
    if(!G.every(h=>!bad(union([h,B[j]])).length))continue;
    visit([...G,B[j]],j+1);
   }
  }
  visit([],0);
 }
 return rows;
}
function certify(o){
 const G=o.G.map(([a,b,E,F])=>{const g=[...base,...tape(E,a),...tape(F,b)];
 for(let j=0;j+8<g.length;j+=8){let row=g.slice(j,j+9),v=row[0],R=[v];
  while(row.length>1){row=row.slice(1).map((x,k)=>Math.abs(x-row[k]));R.push(row[0]);}
  if(R.findIndex(x=>x>v)!==8)throw Error('first-hit failure');
 }
 return {X:offsets(g)};});
 const holes=(A,p)=>Array.from({length:p},(_,i)=>i).filter(z=>!A.some(x=>(x+z)%p===0));
 const U=union(G);let r=0n,M=1n;
 for(let p of P.filter(p=>p<=U.length)){let h=holes(U,p)[0];if(h===undefined){r=null;break;}
  while(r%BigInt(p)!==BigInt(h))r+=M;M*=BigInt(p);
 }
 return {r:String(r),M:String(M),h23:[holes(union([G[0],G[1]]),23),holes(union([G[0],G[2]]),23),holes(union([G[1],G[2]]),23)]};
}
const A=search(16010,3),B=search(67970,4),C=search(49970,3,true);
const same=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
same(A,[{end:84240,c:16010,G:[[0,0,3770,16010],[0,0,4250,15530],[0,0,5930,13850]],v:[],n:69}]);
same(B,[{end:310800,c:67970,G:[[0,0,8450,67970],[0,0,12650,63770],[0,0,16370,60050],[0,1,2090,37170]],v:[],n:84}]);
same(C,[{end:218640,c:49970,G:[[0,0,3410,49970],[0,0,5930,47450],[1,0,12810,27770]],v:[23],n:69}]);
const W=[...A,...B,...C].map(certify);
same(W[2].h23,[[17],[6],[11]]);
same(W.map(x=>x.r),["5118347045916503506082441","244352568661388233608512963231321","null"]);
```
