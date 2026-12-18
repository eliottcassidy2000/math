# Forty-nine is optimal for anchored septenary menus built from complete translations

For the anchored seven-symbol menu problem, suppose rows are balanced matchings between two copies of F₇ and are selected in **complete target-translation orbits**. In this class exactly **49 rows** are needed: the known seven base permutations and their translates attain it, and six base permutations cannot suffice. This leaves the [39–49 unrestricted anchored bracket](https://github.com/eliottcassidy2000/math/blob/5274213fc1c15abec7bf3e43c7976cab7aeaa567/research/hardy-septenary-anchored-rainbow-width-at-least-39.md) unchanged. Translation completion is a genuine constraint.

## Why only five normalized pair cases need search

For any named source triple there are five target triple orbits under the seven translations. With six bases, every source triple must send its six images to the five orbits, with exactly one duplicate. Thus among the 15 pairs of bases, the total number of same-orbit coincidences across the 35 source triples is exactly 35. Some pair has at most floor(35/15)=2 coincidences. If there are fewer than six bases, fill to six distinct bases; adding further translation rows cannot destroy coverage, and duplicate bases never improve coverage.

Relabel the source by the first permutation of such a pair, making it the identity. Independently translate each base output to normalize its value at 0. There are 6!=720 normalized permutations. The second permutation has at most two coincidences with the identity. Conjugation by any affine map of F₇ fixes the identity and permutes target translation orbits. Under affine conjugation and normalization the eligible second bases have **five classes**. The integer replay generates representatives of all five, not just of examples.

## Exact completion test

In a branch with k positions left to fill, a source triple with more than k missing target orbits makes the branch impossible. If it has exactly k missing, each remaining permutation must contribute a missing orbit there. No orbit may occur three times. Pick an uncovered source-orbit requirement with the fewest legal candidate bases and branch on which candidate fills it; after testing a candidate, omit it from subsequent siblings so the same set need not be tried again. This is an exhaustive finite search on the exact orbit labels, not a heuristic.

The five representative searches visit 222, 202, 153, 343 and 344 nodes, respectively, and all five fail even before imposing the pair-transport requirements. The upper replay checks every required pair and triple orbit for the [known 49-row translated construction](https://github.com/eliottcassidy2000/math/blob/3f1d59abbcf2bfdd9f20d77c0cd3add835789b9a/research/riemann-septenary-rainbow-anchored-lower-bound-unbalanced.md); singleton transports are automatic under a full translation orbit.

```js
const VM=Array.from({length:128},(_,i)=>i),pc=x=>x.toString(2).replaceAll("0","").length;
function shift(a,t){return ((a<<t)|(a>>(7-t)))&127;}
const rep=a=>Math.min(...Array.from({length:7},(_,i)=>shift(a,i)));
const E=VM.filter(x=>pc(x)===2||pc(x)===3),target=[[],[],[...new Set(E.filter(x=>pc(x)===2).map(rep))],[...new Set(E.filter(x=>pc(x)===3).map(rep))]];
let N=0;const base=E.map(x=>{const z=N;N+=target[pc(x)].length;return z;});
const tuples=[],map=new Map();function enumP(p,s){if(!s.length){map.set(p.join(""),tuples.length);tuples.push(p);return;}for(const j of s)enumP([...p,j],s.filter(x=>x!==j));}
enumP([0],[1,2,3,4,5,6]);
const comp=tuples.map(p=>E.map((x,i)=>{const y=p.reduce((t,v,j)=>x>>j&1?t|(1<<v):t,0);return base[i]+target[pc(x)].indexOf(rep(y));}));
const D=E.map((x,i)=>[x,i]).filter(([x])=>pc(x)===3).map(([x,i])=>i);
const C=comp.map(p=>D.map(i=>p[i]-base[i])),V=Array.from({length:720},(_,i)=>i);
let count=0;const init=Array.from({length:35},()=>new Uint8Array(5)),seen=new Set(),cases=[];
for(let i=1;i<720;i++){
 const o=C[i].reduce((s,x,j)=>s+(x===C[0][j]),0);if(o>2||seen.has(i))continue;
 cases.push(i);
 for(let a=1;a<7;a++)for(let b=0;b<7;b++){
  const ai=Array.from({length:6},(_,i)=>i+1).find(v=>v*a%7===1);
  const p=tuples[i],q=Array.from({length:7},(_,j)=>(a*p[((ai*(j-b))%7+7)%7]+b)%7);
  const z=q[0];seen.add(map.get(q.map(x=>(x-z+7)%7).join("")));
 }
}
function visit(ids,avail,k){
 count++;
 const must=[],n3=[];
 for(let j=0;j<35;j++){
  let missing=0,bits=0,blocked=0;
  for(let k=0;k<5;k++){const x=init[j][k];if(!x){missing++;bits|=1<<k;}else if(x===2)blocked|=1<<k;}
  if(missing>k)return null;
  if(missing===k&&k)must.push([j,bits]);
  if(blocked)n3.push([j,blocked]);
 }
 if(!k)return ids;
 const good=avail.filter(i=>{const r=C[i];for(const [j,b] of must)if(!(b>>r[j]&1))return false;for(const [j,b] of n3)if(b>>r[j]&1)return false;return true;});
 if(good.length<k)return null;
 let J=null,L=null;
 for(let j=0;j<35;j++)for(let v=0;v<5;v++)if(!init[j][v]){
  const L0=good.filter(i=>C[i][j]===v);
  if(!L0.length)return null;
  if(!L||L0.length<L.length){L=L0;J=[j,v];}
 }
 if(!L){const t=good[0];C[t].forEach((v,j)=>init[j][v]++);const r=visit([...ids,t],good.filter(x=>x!==t),k-1);C[t].forEach((v,j)=>init[j][v]--);return r;}
 const omit=new Set();for(const t of L){
  omit.add(t);C[t].forEach((v,j)=>init[j][v]++);
  const r=visit([...ids,t],good.filter(x=>!omit.has(x)),k-1);
  C[t].forEach((v,j)=>init[j][v]--);if(r)return r;
 }
 return null;
}
const outs=[];
for(const a of cases){
 const old=count;for(const t of [0,a])C[t].forEach((v,j)=>init[j][v]++);
 const z=visit([0,a],V.filter(i=>i!==0&&i!==a),4);
 for(const t of [0,a])C[t].forEach((v,j)=>init[j][v]--);
 outs.push([a,count-old,z]); if(z)break;
}
if(JSON.stringify(outs)!=="[[10,222,null],[13,202,null],[37,153,null],[346,343,null],[533,344,null]]"||count!==1264)throw Error("cover census");
const seven=[[0,3,1,2,6,4,5],[0,5,6,3,4,2,1],[0,6,3,2,4,1,5],
 [0,5,3,1,2,6,4],[0,3,1,6,4,2,5],[0,3,4,2,5,6,1],[0,1,5,6,2,3,4]];
if(new Set(seven.flatMap(p=>comp[map.get(p.join(""))])).size!==N)throw Error("upper");
console.log({outs,count});
```

The result rules out reductions that merely look for six complete translation families. It does not rule out fewer rows in a design that uses partial families or breaks the translation symmetry.
