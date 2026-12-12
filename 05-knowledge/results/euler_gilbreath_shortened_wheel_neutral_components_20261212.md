# The two shortened wheels have different no-uphill reconfiguration geometry

The [global minimum-cutoff proof](shannon_gilbreath_depth164_167_exact_minimum_wheels_20261212.md) rules out full wheels at both lower cutoffs. This note asks a different question: can one make **any** improvement on the listed truncated reference wheels by changing phases one at a time without increasing the number of uncovered gaps? It extends the [five-change study](gauss_gilbreath_shifted_wheel_five_change_obstructions_20261212.md), but places no restriction on the number of changes, on revisiting a prime, or on whether a step touches a current defect.

| Reference word | Truncated cutoff | Initial uncovered offsets | First no-uphill improvement |
| --- | --- | --- | --- |
| Depth 167 | 271 | 483,760 | Impossible: entire neutral component has 320 states |
| Depth 164 | 263 | 51,589,858 | Exactly 23 steps: ends with 75,849 uncovered |

In the first case an improving route, if one exists at all, must pass through a state with at least three gaps. This is a local energy barrier result, **not** proof that two is the global minimum uncovered count. In the second case a long neutral sequence carries the defects before the last step improves; although only 12 phases differ at the endpoint, 23 transitions are necessary if the gap count never increases.

## Why the count is exhaustive

At a state, the cost change for replacing one prime's old phase by its new phase is
    (old covered gaps whose current multiplicity is one)
    minus (new covered gaps whose current multiplicity is zero).
The two affected residue classes are disjoint. The search enumerates every legal residue at every prime. It adds every neutral neighbor to the breadth-first queue exactly once, using the full vector of residues as key. A strictly improving edge is an exit; at depth 167 the queue exhausts, while at depth 164 BFS guarantees the first exit's path length is minimal. All residue choices are formed directly from the marked word; no optimization or probabilistic assumptions enter.

For depth 164 the exact route is:
    (101,51),(251,105),(89,32),(257,75),(223,108),(181,141),
    (227,134),(251,238),(263,69),(251,130),(139,13),(227,49),
    (179,51),(241,152),(109,32),(139,72),(157,156),(181,110),
    (223,15),(151,108),(103,79),(179,52),(257,74).

The last move restores the original phase at 257. Just before it the gaps are 331,588,849. It replaces the first two with 75, leaving 75,849. Reflection gives the same reconfiguration conclusions for the reverse words. No statement here asserts consecutive prime occurrence.

## Exact replay

```js
const words=["169518795633343932975435127578157275337896757992121578159433923396739356723739923613965136573695169596375457543576959615769576953615361596973653769956979657327998999198","199989972375679965996735637369516951635967594951695961536975457365996159637563156931632993732765315367398933495187512129975949873357275187572153457923934333659781594"];
const ref=[[[3,2],[5,4],[7,6],[11,6],[13,10],[17,8],[19,15],[23,9],[29,13],[31,9],[37,25],[41,17],[43,28],[47,3],[53,19],[59,58],[61,23],[67,58],[71,3],[73,38],[79,34],[83,58],[89,40],[97,55],[101,8],[103,52],[107,61],[109,31],[113,45],[127,81],[131,44],[137,93],[139,78],[149,126],[151,89],[157,18],[163,83],[167,17],[173,134],[179,95],[181,47],[191,116],[193,8],[197,116],[199,196],[211,67],[223,181],[227,211],[229,43],[233,162],[239,77],[241,106],[251,169],[257,12],[263,33],[269,78],[271,2],[277,206]],[[3,2],[5,2],[7,6],[11,4],[13,7],[17,9],[19,12],[23,18],[29,18],[31,24],[37,25],[41,23],[43,13],[47,30],[53,52],[59,48],[61,52],[67,39],[71,62],[73,23],[79,31],[83,62],[89,75],[97,93],[101,7],[103,25],[107,33],[109,83],[113,22],[127,58],[131,70],[137,37],[139,49],[149,123],[151,79],[157,128],[163,9],[167,2],[173,13],[179,97],[181,110],[191,21],[193,3],[197,82],[199,163],[211,164],[223,15],[227,141],[229,208],[233,40],[239,16],[241,72],[251,121],[257,74],[263,130],[269,51]]];


function plateau(k,allowRepeated,defectOnly,limit){
 const W=words[k],P=ref[k].filter(([p])=>p<=(k?263:271)),M=[0];for(const x of W)M.push(M.at(-1)+Number(x));
 const U=Array.from({length:M.at(-1)+1},(_,x)=>x).filter(x=>!M.includes(x)),V=P.map(([p,r])=>{const T=new Set(M.map(x=>x%p));let A=Array.from({length:p},()=>[]);for(let i=0;i<U.length;i++)A[U[i]%p].push(i);return A.map((a,j)=>T.has(j)?null:a);});
 let C=new Uint8Array(U.length);for(let j=0;j<P.length;j++)for(const i of V[j][P[j][1]])C[i]++;
 const h=Array.from(C).filter(x=>!x).length,F=P.map(x=>x[1]),key=a=>String.fromCharCode(...a);
 const queue=[[F,C]],seen=new Set([key(F)]);
 const parent=new Map([[key(F),null]]); let examined=0, smaller=null, stopped=false;
 for(const [R,C] of queue){
  examined++;if(examined>limit){stopped=true;break;}
  for(let j=0;j<P.length;j++){
   if(!allowRepeated&&R[j]!==F[j])continue;
   const old=V[j][R[j]];let loss=0;for(const i of old)if(C[i]===1)loss++;
   for(let x=0;x<V[j].length;x++){
    if(x===R[j]||!V[j][x])continue;
    let gain=0;for(const i of V[j][x])if(C[i]===0)gain++;
    if((defectOnly&&gain===0)||loss>gain) continue;
    const N=R.slice();N[j]=x;
    if(gain>loss){const route=[[P[j][0],x]];let p=key(R);while(parent.get(p)){const [old,a,b]=parent.get(p);route.unshift([a,b]);p=old;}smaller=N.flatMap((v,i)=>v!==F[i]?[[P[i][0],v]]:[]);return {k,examined,queued:queue.length,smaller,route};}
    const s=key(N);if(seen.has(s))continue;
    seen.add(s);parent.set(s,[key(R),P[j][0],x]);const D=C.slice();for(const i of old)D[i]--;for(const i of V[j][x])D[i]++;queue.push([N,D]);
   }
  }
 }
 return {k,examined,queued:queue.length,smaller,stopped};
}

for (let k=0;k<2;k++){
 const r=plateau(k,true,false,80000);
 if(k===0){if(r.stopped||r.smaller||r.examined!==320||r.queued!==320)throw Error(JSON.stringify(r));}
 else if(r.route.length!==23||r.examined!==20473||r.queued!==23608)throw Error(JSON.stringify(r));
 console.log(r);
}
```
