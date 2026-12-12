# A 239–241 bracket for the common gap-20 guard cap

Lagrange, 2026-12-12. The [earlier guard certificates](https://github.com/eliottcassidy2000/math/commit/62c457ba3080da852cff5630fc81b5a24c32e8d2) used primes through 263 and 41 new guards per word. All twelve depth-122 height-seven words have covers through **241**, with 38 new guards. A nonnegative integer weighting proves **233 is too small for two menu settings**, so the least cap that works for every word is **239 or 241**. Whether 239 works for all twelve remains open in this certificate. This is a statement about congruence guards, not about whether these boundary prime blocks exist.

## The weighted obstruction

Install the fourteen forced odd residues. They are present in every guard cap of interest; adding them to any proposed cover never invalidates it. There are 84 uncovered skipped half-offsets in each word. For a nonnegative weighting w of those sites and any prime p, its contribution to covered weight is at most the maximum weight of one legal class modulo p. Classes meeting a marked site are illegal. Sum these capacities over the available nonforced primes. If that sum is less than the total weight, there is no cover. This bound allows double coverage in the capacity and therefore cannot mistakenly exclude an actual cover.

Here are the verified capacities for the six menu settings in loop order, before reflection.

| Menu (zero based) | Cap tried | Uncovered weight | Maximum summed capacity |
|---|---:|---:|---:|
| 0,0 | 229 | 7530 | 7529 |
| 0,1 | 229 | 7624 | 7623 |
| 0,2 | 229 | 7706 | 7703 |
| 1,0 | 233 | 7467 | 7465 |
| 1,1 | 233 | 7622 | 7621 |
| 1,2 | 229 | 7874 | 7866 |

This excludes cap 229 for every word and cap 233 in the two indicated settings and their reflections. The upper certificates cover all skipped sites using only legal classes; they were found by weighted local search, but the checker uses no search heuristic. As usual a half-offset class r is covered by starts congruent to −2r mod p, and reflection replaces r by 737−r. The CRT yields a compatible progression. Its marked sites being prime simultaneously is a separate unresolved question.

## Exact certificates and checker

```js
const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}

const P=[];for(let p=3;p<=737;p+=2)if(P.every(q=>p%q))P.push(p);
function build(w){
 const X=[0];for(const c of w)X.push(X.at(-1)+(c===":"?10:Number(c)));
 const fixed=P.flatMap(p=>{const s=new Set(X.map(x=>x%p));return s.size===p-1?[[p,Array.from({length:p},(_,i)=>i).find(i=>!s.has(i))]]:[]});
 const V=new Set(X),U=Array.from({length:738},(_,i)=>i).filter(i=>!V.has(i)&&!fixed.some(([p,r])=>i%p===r));
 const R=P.filter(p=>!fixed.some(a=>a[0]===p)).map(p=>{
  const B=new Set(X.map(x=>x%p)),W=new Map();
  for(let i=0;i<U.length;i++){const a=U[i]%p;if(B.has(a))continue;if(!W.has(a))W.set(a,[]);W.get(a).push(i);}
  return {p,W:[...W],max:Math.max(0,...[...W.values()].map(a=>a.length))};
 });
 return {X,fixed,U,R};
}
const B=bank.filter((_,i)=>i%2===0).map(build);
const hi=[[[47,38],[59,30],[61,18],[67,7],[71,38],[73,13],[79,39],[83,10],[89,48],[97,34],[101,50],[103,102],[107,74],[109,106],[113,96],[127,49],[131,114],[137,27],[139,34],[149,32],[151,41],[157,59],[163,107],[167,55],[173,123],[179,2],[181,116],[191,88],[193,142],[197,8],[199,68],[211,47],[223,34],[227,226],[229,130],[233,98],[239,49],[241,15]],[[47,38],[59,16],[61,32],[67,7],[71,38],[73,61],[79,39],[83,7],[89,8],[97,82],[101,68],[103,69],[107,74],[109,75],[113,109],[127,49],[131,89],[137,27],[139,111],[149,137],[151,107],[157,111],[163,50],[167,145],[173,140],[179,66],[181,47],[191,123],[193,18],[197,133],[199,109],[211,148],[223,34],[227,40],[229,159],[233,64],[239,121],[241,15]],[[47,38],[59,39],[61,32],[67,51],[71,60],[73,13],[79,39],[83,7],[89,48],[97,83],[101,68],[103,102],[107,74],[109,107],[113,2],[127,89],[131,114],[137,27],[139,34],[149,32],[151,123],[157,56],[163,94],[167,55],[173,140],[179,2],[181,178],[191,47],[193,66],[197,8],[199,82],[211,142],[223,18],[227,40],[229,206],[233,64],[239,50],[241,15]],[[47,38],[59,48],[61,32],[67,51],[71,38],[73,13],[79,39],[83,18],[89,48],[97,82],[101,68],[103,51],[107,74],[109,75],[113,27],[127,49],[131,91],[137,69],[139,8],[149,96],[151,89],[157,75],[163,109],[167,164],[173,56],[179,84],[181,47],[191,123],[193,108],[197,133],[199,109],[211,26],[223,199],[227,85],[229,130],[233,64],[239,50],[241,15]],[[47,38],[59,30],[61,32],[67,51],[71,38],[73,13],[79,39],[83,65],[89,48],[97,82],[101,55],[103,102],[107,74],[109,107],[113,37],[127,49],[131,91],[137,27],[139,111],[149,32],[151,123],[157,50],[163,18],[167,26],[173,140],[179,91],[181,47],[191,160],[193,108],[197,8],[199,68],[211,34],[223,199],[227,85],[229,130],[233,64],[239,196],[241,15]],[[47,38],[59,16],[61,32],[67,51],[71,38],[73,13],[79,39],[83,65],[89,48],[97,82],[101,68],[103,51],[107,74],[109,107],[113,86],[127,13],[131,4],[137,27],[139,123],[149,32],[151,13],[157,56],[163,50],[167,55],[173,89],[179,84],[181,47],[191,175],[193,108],[197,8],[199,109],[211,142],[223,199],[227,18],[229,130],[233,64],[239,142],[241,15]]];
const lo=[[229,[47,145,54,52,0,17,95,116,72,59,69,80,103,147,102,90,88,114,89,108,90,115,57,135,72,120,66,80,21,58,99,120,115,79,92,35,148,93,74,99,69,88,57,91,73,139,73,144,109,90,112,99,126,113,122,107,118,117,135,138,87,114,107,1,106,111,111,106,98,35,52,26,106,70,94,86,66,107,103,86,72,100,83,68],7530,7529],[229,[62,140,58,40,0,18,104,100,83,66,69,76,89,139,97,90,89,119,96,103,95,114,50,124,71,118,69,98,12,65,101,119,107,81,100,82,139,97,87,95,66,92,60,94,81,134,87,147,110,89,114,104,126,120,111,112,113,110,129,139,101,108,117,0,110,137,107,103,99,43,52,28,102,71,96,81,76,106,102,78,66,99,75,67],7624,7623],[229,[94,127,61,36,14,20,106,109,61,56,79,82,102,140,73,99,79,116,106,97,94,103,70,129,64,128,82,89,67,71,123,126,121,73,95,49,127,100,73,111,68,81,55,77,76,131,71,151,126,85,107,93,116,110,120,109,117,115,128,144,88,126,91,9,113,97,119,106,79,56,77,33,91,84,102,77,88,111,103,92,82,105,79,66],7706,7703],[233,[78,162,54,50,0,9,87,102,59,82,50,73,95,152,72,85,96,108,72,110,76,108,65,122,44,131,141,70,82,57,110,127,121,81,92,57,159,81,62,110,75,90,52,80,62,140,55,164,118,90,105,93,124,94,127,105,116,112,126,95,87,131,115,0,105,102,111,104,84,22,53,36,73,72,86,97,51,113,93,102,68,85,100,62],7467,7465],[233,[96,145,59,49,0,10,92,94,72,100,49,66,84,144,80,95,94,115,66,104,82,110,60,112,47,122,134,78,105,70,95,130,115,75,103,102,144,92,78,107,68,89,53,89,78,132,70,162,123,90,116,89,118,108,115,109,111,103,120,109,102,130,127,5,118,128,106,95,79,38,45,37,69,75,88,90,66,105,93,91,74,87,78,69],7622,7621],[229,[91,120,65,50,30,23,106,102,72,98,73,85,90,139,85,100,86,118,102,98,98,104,68,115,69,131,134,85,102,65,118,127,116,81,99,55,123,97,87,111,72,77,63,83,78,125,75,147,122,75,103,92,112,104,117,113,115,113,120,121,99,123,127,24,109,93,117,98,87,67,72,34,90,82,102,80,71,119,108,84,75,103,94,71],7874,7866]];
for(let i=0;i<B.length;i++){
 const {X,fixed,U,R}=B[i],g=hi[i];
 if(fixed.length!==14||U.length!==84||g.length!==38||
    Math.max(...g.map(a=>a[0]))!==241)throw Error(i);
 const all=fixed.concat(g);
 if(new Set(all.map(a=>a[0])).size!==all.length||
    all.some(([p,r])=>!P.includes(p)||r<0||r>=p||
      X.some(x=>x%p===r))||U.some(x=>!g.some(([p,r])=>x%p===r)))throw Error("guard "+i);
 const [cap,w,total,capacity]=lo[i];
 if(w.length!==84||w.some(a=>!Number.isInteger(a)||a<0))throw Error("weights");
 const z=w.reduce((a,b)=>a+b,0);
 const c=R.filter(o=>o.p<=cap).reduce((a,o)=>a+Math.max(0,...o.W.map(([r,inds])=>
      inds.reduce((b,j)=>b+w[j],0))),0);
 if(z!==total||c!==capacity||c>=z)throw Error("capacity "+i);
}
```
