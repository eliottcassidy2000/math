# The 39-gap palette has a 34-gap reconfiguration seam

Start from [Cauchy's 256 globally wheel-admissible extremal words](cauchy-gilbreath-2-10-18-all-wheel-exact-run-length.md) for the alphabet (2,10,18). This analyzes their exact reconfiguration graph; all intermediate words must remain in that same catalog, not merely respect the small wheels.

* Adjacent swaps give 704 edges and four components of sizes 80,80,48,48.
* Allow replacing any three adjacent gaps while preserving the multiset, and the two 80s join. There are exactly four edges across those two swap components, always the move (2,18,18) ↔ (18,18,2) at positions 19–21. Its intermediate adjacent-swap word is not admissible. Those 160 words have multiplicities (13,12,14), hence span 398.
* The other 96 words all have (13,13,13) and span 390. Their two 48-word components cannot be joined while preserving the span by editing any proper interval at all. More precisely, the two components have opposite fixed five-gap endpoint tags: (10,2,10,18,2) at both ends in one and its reversal at both ends in the other. Reversing the full word exchanges them.
* Even allowing changes in span, any one edit touching at most 33 consecutive gaps leaves these three components separate. Width 34 is the minimum to connect the entire catalog. Such moves are genuine exchanges of long endpoint-linked structure, not the accumulation of individually admissible smaller trades.

The span-preserving condition and the multiset-preserving condition are equivalent on this catalog, because the only count vectors are the two shown and have distinct spans. Width counts the length of the interval containing all differing positions, not their Hamming distance. These are properties of the finite admissibility graph, not an assertion that any of its extremal words occurs on actual consecutive primes.

## Replay

Append after Cauchy's extremal-word count and before the prime scan. The digit words use 0,1,2 for 2,10,18. Two words are joined by an interval exchange iff deleting the same fixed-width interval leaves a common prefix and suffix; a shorter edit always extends to a window of the chosen width. Adding the sorted deleted block enforces preservation of the multiset.
```js
const W39=[...words].map(s=>s.split(",").map(t=>[2,10,18].indexOf(+t)).join(""));
const reverse=s=>[...s].reverse().join("");
function cc(width,keep){
 const par=W39.map((_,i)=>i);
 const root=i=>par[i]===i?i:par[i]=root(par[i]);
 for(let k=0;k<=39-width;k++){
  const seen=new Map();
  for(let i=0;i<W39.length;i++){
   const w=W39[i],key=w.slice(0,k)+w.slice(k+width)+(keep?[...w.slice(k,k+width)].sort().join(""):"");
   if(seen.has(key))par[root(i)]=root(seen.get(key));else seen.set(key,i);
  }
 }
 const A=new Map();
 for(let i=0;i<W39.length;i++){const r=root(i);if(!A.has(r))A.set(r,[]);A.get(r).push(W39[i]);}
 return [...A.values()];
}
const size=A=>A.map(x=>x.length).sort((a,b)=>a-b).join();
for(const [k,keep,want] of [[2,true,"48,48,80,80"],[3,true,"48,48,160"],[38,true,"48,48,160"],[39,true,"96,160"],[33,false,"48,48,160"],[34,false,"256"]]){
 if(size(cc(k,keep))!==want)throw Error("wrong connectivity");
}
const label=new Map(),D=new Set(W39),bridge=[];
cc(2,true).forEach((C,i)=>C.forEach(w=>label.set(w,i)));
let swaps=0;
for(const w of W39){
 for(let k=0;k<38;k++){const v=w.slice(0,k)+w[k+1]+w[k]+w.slice(k+2);if(w<v&&D.has(v))swaps++;}
 for(let k=0;k<37;k++)for(const block of ["012","021","102","120","201","210","022","202","220","001","010","100","002","020","200","011","101","110","112","121","211","122","212","221","000","111","222"]){
  const old=w.slice(k,k+3);if(old>=block||[...old].sort().join("")!==[...block].sort().join(""))continue;
  const v=w.slice(0,k)+block+w.slice(k+3);
  if(D.has(v)&&label.get(w)!==label.get(v))bridge.push([k+1,old,block]);
 }
}
if(swaps!==704||bridge.length!==4||bridge.some(x=>x.join()!=="19,022,220"))throw Error("swap bridges");
const stable=cc(33,false);
for(const C of stable){
 const counts=new Set(C.map(w=>["0","1","2"].map(z=>[...w].filter(v=>v===z).length).join()));
 if(counts.size!==1||!counts.has(C.length===160?"13,12,14":"13,13,13"))throw Error("span class");
}
const ends=stable.filter(C=>C.length===48).map(C=>new Set(C.map(w=>w.slice(0,5)+"|"+w.slice(-5))));
if(!ends.some(x=>x.size===1&&x.has("02101|02101"))||!ends.some(x=>x.size===1&&x.has("10120|10120")))throw Error("endpoint tags");
console.log(swaps,bridge);
```

The [tournament trade components](gauss-ten-slab-elementary-cubic-trade-components.md) give an analogous separation between an allowed local change and a jointly allowed replacement. The [Frobenius orbitals](gauss-frobenius-tower-coset-action-block-chain.md) likewise retain a pair invariant beyond the coarser orbit size. The [interior-gap certificate](gauss-gilbreath-interior-marks-two-erased-sites.md) marks an actual position inside a gap; here the long seam lives entirely in a catalog of admissible words.
