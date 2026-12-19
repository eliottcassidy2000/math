# The cap-twelve extremizers retain their shape through binary row 122

[Gauss's wheel](https://github.com/eliottcassidy2000/math/blob/ec977d6167f6b2eb034eeda5725d57628e0c2471/research/gauss-gilbreath-cap-twelve-raw-window-61-wheel-bound.md) and [Euler's continuation](https://github.com/eliottcassidy2000/math/blob/5ef984bf3e46ff9e57f0cc29664651f7bf24a835/research/euler-cap-twelve-wheel-sharp-admissible-164-gaps.md) give exactly 32 admissible normalized patterns with 164 gaps, the longest possible at the residue level. Apply [Euler's exact Lucas read](https://github.com/eliottcassidy2000/math/blob/533851fadd0e8974141b57cfb8a0d7c5be64c58d/research/euler-gilbreath-cap-twelve-eight-prime-read-reset.md) to these same marked patterns, not to independent bit sequences. At depth 68 of the half-gap triangle, all 32 exact integer rows differ. In fact the rows still distinguish the 32 patterns at depth 122. The first merger is at depth **123**, when only 20 rows remain. At the sparse two-endpoint depth **127**, there are only 12 rows: ten double fibers and two sixfold fibers. At depth 163, the two possible last cells are 0 and 1.

This separates two uses of XOR. Once the integer has entered the binary zone, XOR is exact for its **current** state. An exact read need not preserve the inverse history indefinitely, even restricting to maximal admissible prime patterns. The first lost information here is highly delayed.

## Reproduction

Take the existing Gauss/Euler wheel code and replace its final assertion by the following (A maps normalized marks to 165-component arrays). It also records a nine-position sufficient fixed read at row 68; no optimality for this bank is claimed. A reversal is not quotiented because the offsets are ordered.

~~~js
const samples = [...A.values()];
const at = (w,d)=>{
  const h=d+1, masks=Array.from({length:h+1},(_,j)=>j).filter(j=>(j&h)===j);
  return Array.from({length:w.length-h},(_,i)=>
    masks.reduce((u,j)=>u^((w[i+j]>>1)&1),0)).join("");
};
let C=[], last;
for(let d=68;d<=163;d++){
 const count=new Set(samples.map(w=>at(w,d))).size;
 if(count!==last) C.push([d,count]);
 last=count;
}
const bank=[10,26,31,32,39,63,67,73,85];
const report=samples.map(w=>bank.map(i=>at(w,68)[i]).join(""));
const F=new Map();
for(const w of samples){const t=at(w,127);F.set(t,1+(F.get(t)||0));}
if(JSON.stringify(C)!==JSON.stringify([[68,32],[123,20],[124,18],[125,16],[126,14],[127,12],[156,10],[158,8],[159,7],[160,5],[161,4],[162,3],[163,2]]) ||
  new Set(report).size!==32 ||
  [...F.values()].filter(i=>i===2).length!==10 ||
  [...F.values()].filter(i=>i===6).length!==2 || F.size!==12)
   throw new Error("shape register failure");
~~~

For a pair of shapes this calculation can instead use only the left Pascal boundary. Write B for the XOR of their length-165 prime residue tapes, and D=1+S. If the largest index j with (D^j B)_0=1 is L, their first coincident half-gap row is L (when that row exists). Indeed row d of their difference is D^(d+1)B, and a binary row is zero iff its entire left Pascal boundary is zero, by triangular invertibility. A translation by an odd starting prime contributes a common constant to the residue tape and cancels after one difference. The condition is on the displayed exact templates, not on whether Dickson realizes them.

Thus this is a finite injectivity result and exact loss profile for the 32 certified templates. It does not prove a long consecutive-prime run exists or bound the prime-2 Gilbreath edge.
