# CRT separation of two different extremal Gilbreath template families

Combine the [five-hot, cap-six hull census](https://github.com/eliottcassidy2000/math/commit/451bb170b6f4224664d5c9f354652625b47deaf1) with the [two-hot, cap-eight-or-nine gap-disjointness card](https://github.com/eliottcassidy2000/abstract-structures/commit/c6b42c246733cae4083a4d662e12aae7da6ad54c). The ten literal depth-37 templates are the six from the first census and the four from the latter card. No quota or cap is imposed on the connector in this result.

**Theorem.** On a tape passing the odd primes through 23, two distinct occurrences from the union of these ten types (including mixed types) must have last-to-first separation of at least **2,319,598 in half-gap coordinates**, or **4,639,196 in prime-value coordinates**. The half-coordinate bound is sharp even for full prime-tuple admissibility, with one unbounded spacer. It does not assert realization in consecutive primes. For consecutive primes above 23 the lower bound is unconditional if the two templates occur. Under normalized spacer cap 9, the connector would require at least 231,960 intervening raw gaps.

**Proof.** For each matched suffix-prefix overlap and every abutting pair, the union exhausts *both* 19 and 23, so these cases are impossible. At positive separation write the first template offsets as S, the second as T+d, with offsets in half-gap coordinates and d the second start. At prime p let C(S), C(T) be the missed residue sets. The joint word passes p exactly when d belongs to C(S)−C(T) modulo p. Any additional points in the connector can only make this condition stricter. Combine the eight finite residue sets via CRT, retaining the same translation d through each test. For each allowed class take its first lift strictly beyond the end of S. The smallest end-to-start difference in the full list is 2,319,598, attained by four ordered pairs of types. To certify sharpness for full admissibility take zero-based types 2 and 8 in the code below at start displacement 2,319,706 and no intermediate offset. The union has 78 offsets, so only odd primes at most 73 can be exhausted; all pass. Physical offsets use twice the half-coordinate offsets, and hence automatically omit one residue at 2. This distinct end-to-start threshold extends the overlapping-template certificate to truly separated cones. Compare the independent [four-template spacing and packing result](https://github.com/eliottcassidy2000/math/commit/bce39ebf56e6784a3f7634c6b58244ecf55bd302), which uses start-to-start distance.

```js
const W=["01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010","01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"];
const core=[3,5,7,11,13,17,19,23];
const all=core.concat([29,31,37,41,43,47,53,59,61,67,71,73]);
const S=W.map(w=>{const a=[0];for(const g of w)a.push(a.at(-1)+1+Number(g));return a;});
function misses(s,p){const a=new Set(s.map(t=>t%p));return Array.from({length:p},(_,r)=>r).filter(r=>!a.has(r));}
const out=[];
const veto=(s,p)=>new Set(s.map(x=>x%p)).size===p;
for(let i=0;i<W.length;i++)for(let j=0;j<W.length;j++){
 for(let s=1;s<=38;s++)if(W[i].slice(s)===W[j].slice(0,38-s)){
   const u=S[i].slice(0,s).concat(S[j].map(x=>x+S[i][s]));
   if(!veto(u,19)||!veto(u,23))throw Error("overlap");
 }
 let R=[0],M=1;
 for(const p of core){
  const Z=new Set(misses(S[i],p).flatMap(u=>misses(S[j],p).map(v=>(u-v+p)%p)));
  R=R.flatMap(r=>Array.from({length:p},(_,k)=>r+k*M).filter(x=>Z.has(x%p)));M*=p;
 }
 const end=S[i].at(-1);
 for(const r of R){const d=r+M*Math.max(0,Math.ceil((end+1-r)/M));out.push([d-end,i,j,d]);}
}
out.sort((x,y)=>x[0]-y[0]);
const [sp,i,j,d]=out[0];
if(sp!==2319598||i!==2||j!==8||d!==2319706)throw Error("minimum");
if(all.some(p=>veto(S[i].concat(S[j].map(x=>x+d)),p)))throw Error("full witness");
console.log({sp,i,j,d,nearest:out.slice(0,4)});

```
