# The actual fixed-phase theta can pin either row, with sharp guard ceiling 53

The [six actual phase-271 prime blocks](https://github.com/eliottcassidy2000/math/blob/28d2853e511ed74d3a59aee4b91c882fbfd3b7cb/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md) form a theta board, but their three integer row differences are unequal. [Littlewood](https://github.com/eliottcassidy2000/math/blob/824e29e21afeb3181aa08052c2833c4b8b87bced/research/littlewood-gilbreath-prime-theta-pinned-top-row-common-translation.md) pinned three earlier mixed-phase roots and found a common-translation 33-form family, with guard ceiling 47. Pinning either actual row of the new phase-271 board instead gives the following two **admissible 33-form families**, both keeping all six roots in the original phase. The translated row always has roots X_j+d, with X_j the pinned roots of the opposite row.

| Pinned row | d mod M | M |
|---|---:|---:|
| Upper | 249915986047097370 | 757887406446280110 |
| Lower | 473137249354312620 | 693386350578511590 |

For these specific pinned roots the guard ceiling is exactly **53 in either direction**, even if an alternative construction is allowed to change the translated row's wheel phase. In the upper-pinned direction, the obstruction through 47 is particularly simple: **the omission at +40 in the third translated block has no legal guard through 47 at all**. In the lower-pinned direction each individual omission has a legal guard through 47, but no single choice of residues can supply them all. In fact the unique smallest obstruction has ten omitted sites, classified by the replay below. The two directions fail for different reasons even though the extremal prime is the same.

[Cauchy also independently obtains ceiling 53 for this upper pin and an alternate upper pin](https://github.com/eliottcassidy2000/math/blob/df6b810fe25c3642d68269f9b759fc454676f8c5/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md). The lower pin and the distinction between the single-hole and shared-residue obstructions are separate here.

## Pinned rows and CRT certificates

Use paired words in the order of the actual fixed-phase board:
```
upper roots 127405557782851, 308138266721941, 118168431421
upper tapes 3263453436, 3263615436, 3263435436
lower roots 93181304641, 93592581661, 328201591681
lower tapes 5423453436, 5423615436, 5423435436
```
In the upper-pinned direction choose d residues
```
[[2,0],[3,0],[5,0],[7,0],[11,0],[13,0],[17,0],[19,0],[23,10],[29,12],[31,0],[37,0],[41,38],[47,40],[53,30]]
```
and in the lower-pinned direction choose
```
[[2,0],[3,0],[5,0],[7,0],[11,0],[13,12],[17,0],[19,3],[23,7],[29,14],[31,25],[37,36],[41,25],[43,30],[53,7]].
```
Both keep d≡0 mod 2310. For each included prime these residues avoid all retained forms. Every omitted offset in each interval [0,78] is divisible by an included prime. Every prime ≤33 is included, while any prime not dividing M has at most 33 forbidden residues. Therefore the 33 distinct forms are admissible; omitted sites are necessarily composite for n≥0. For large n the translated and fixed blocks are disjoint, so Dickson would give infinitely many actual additive completions of either pinned row. No current actual additive completion is claimed.

## Sharpness replay

First pin every prime through 47 for which admissibility allows only one residue; use those residues to remove the holes they cover. For every remaining hole, record the (prime,residue) choices through 47 that guard it while preserving *all* retained sites. One residue per prime may be chosen. In the upper case the empty row is the one specified above. In the lower case, test every subset of the remaining 12 holes; the unique smallest inconsistent subset has ten holes, namely (column, offset):
```
(1,40), (1,42), (1,76), (2,12), (2,36), (2,76),
(3,18), (3,40), (3,46), (3,76).
```
The exact certificate and minimality check:
```js
const X=[[127405557782851,308138266721941,118168431421],[93181304641,93592581661,328201591681]];
const G=[["3263453436","3263615436","3263435436"],["5423453436","5423615436","5423435436"]];
const W=[[[2,0],[3,0],[5,0],[7,0],[11,0],[13,0],[17,0],[19,0],[23,10],[29,12],[31,0],[37,0],[41,38],[47,40],[53,30]],[[2,0],[3,0],[5,0],[7,0],[11,0],[13,12],[17,0],[19,3],[23,7],[29,14],[31,25],[37,36],[41,25],[43,30],[53,7]]];
const D=[249915986047097370n,473137249354312620n],M=[757887406446280110n,693386350578511590n];
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47];
for(let a=0;a<2;a++){
 const S=G[1-a].map(w=>[...w].reduce((t,g)=>t.concat(t.at(-1)+2*+g),[0]));
 const K=S.flatMap((t,j)=>t.map(o=>X[a][j]+o));
 let H=S.flatMap((t,j)=>Array.from({length:79},(_,o)=>o).filter(o=>!t.includes(o)).map(o=>[j+1,o,X[a][j]+o]));
 const ok=(p,r)=>K.every(k=>(k+r)%p!==0);
 if(K.length!==33||new Set(K).size!==33||D[a]%2310n||
    W[a].reduce((m,[p])=>m*BigInt(p),1n)!==M[a]||
    W[a].some(([p,r])=>D[a]%BigInt(p)!==BigInt(r)||!ok(p,r))||
    H.some(([, ,x])=>!W[a].some(([p,r])=>(x+r)%p===0))||
    P.filter(p=>p<=33).some(p=>!W[a].some(([q])=>q===p)))throw Error("progression");
 const singleton=P.flatMap(p=>{
  const Z=Array.from({length:p},(_,r)=>r).filter(r=>ok(p,r));return Z.length===1?[[p,Z[0]]]:[];
 });
 H=H.filter(([, ,x])=>!singleton.some(([p,r])=>(x+r)%p===0));
 const C=H.map(([, ,x])=>P.flatMap(p=>{const r=(p-x%p)%p;return ok(p,r)?[[p,r]]:[]}));
 if(a===0){if(JSON.stringify(H.filter((_,i)=>!C[i].length).map(h=>h.slice(0,2)))!=="[[3,40]]")throw Error("upper");continue;}
 function possible(ids,i=0,pins=[]){
  if(i===ids.length)return true;
  for(const [p,r] of C[ids[i]])if(pins[p]===undefined||pins[p]===r){
   const old=pins[p];pins[p]=r;if(possible(ids,i+1,pins))return true;pins[p]=old;
  }
  return false;
 }
 let best=Infinity,L=[];
 for(let b=1;b<1<<H.length;b++){
  const ids=H.flatMap((_,i)=>b>>i&1?[i]:[]);
  if(ids.length>best||possible(ids.sort((i,j)=>C[i].length-C[j].length)))continue;
  if(ids.length<best){best=ids.length;L=[];}L.push(ids);
 }
 if(H.length!==12||best!==10||L.length!==1)throw Error("lower");
}
```
This is an exact common-translation gluing calculation on the finite theta board, and a conditional implication of Dickson for prime completions. It does not prove Gilbreath or change the six individually verified blocks.
