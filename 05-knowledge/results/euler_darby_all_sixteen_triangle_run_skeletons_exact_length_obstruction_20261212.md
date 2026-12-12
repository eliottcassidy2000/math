# Every Darby triangle has one of sixteen bare run skeletons

This complements [the symmetric marked schedule census](https://github.com/eliottcassidy2000/math/commit/42a01ab9326c70fdf0e1e11b51d4a6e6fd062960) and [the combined finite group and endpoint reader barrier](https://github.com/eliottcassidy2000/math/commit/9ed9c8c15367322ae7385a75d92870682f53a202). Now do not prescribe the interior lengths or symmetry E(p,k) at all. Use [Darby's nine-run Γ₁ definition](https://doi.org/10.1006/jctb.1999.1903): in the projection to two ordered letters the nine runs alternate, the first letter's three interiors forbid boxes, its flanks forbid triangles too, its middle requires a triangle, and the six other runs each require a box.

Compress a putative triangle's merged sequence to a word of maximal one-letter blocks, naming the three endpoints A,B,C by their first labels. Then the marked grammar allows exactly **16** bare words, in eight reversal pairs. Every one starts ABAB and ends BABA. In particular:
- The first A exterior run in AC is strictly longer than in AB. It includes all of AB's first marked interior A flank, which is nonempty.
- The same strict inequality holds for the last A exterior run, with AB's other flank.

This conclusion holds for *every actual Darby Γ₁ triangle* since the bare marked grammar is necessary, whether or not a particular one of the sixteen words lifts. In the special symmetric grammar the length differences are at least k on both ends. Thus the three edges cannot have identical exact six-run exterior length vectors, no matter how the boxes are padded. Finite residue, capped, and endpoint equality results cannot be upgraded to exact equality by continuing to pad the same triangle. This does not show that any finite palette reading those lengths avoids monochromatic triangles.

## Exact finite certificate

A block can contain b iff neither of the two projections containing its letter places it in run 2,4,6, numbered from zero. It can contain t iff neither puts it in run 2 or 6. As every block can take arbitrary positive length, meeting each box or triangle requirement in at least one permitted block is also sufficient for *abstract* marked realizability. Requirements never conflict by assigning b and t to one block: any block used for a required triangle is in a run 4 somewhere and is ineligible for b. The DFS below advances the three projected run counters; each new block advances at least one, so the enumeration is finite.

```js
const pairs=[[0,1],[0,2],[1,2]], found=[];
let bare=0;
function rec(w,counters,history) {
 if(counters.every(i=>i===8)) {
  ++bare;
  for(let z=0;z<3;z++)for(let r=0;r<9;r++) {
   if(r===2||r===6)continue;
   const forbidden=r===4?[2,6]:[2,4,6];
   const ok=history.some((row,k)=>row[z]===r && pairs[z].includes(w[k]) &&
     !row.some((i,j)=>pairs[j].includes(w[k])&&forbidden.includes(i)));
   if(!ok)return;
  }
  found.push(w.map(i=>"ABC"[i]).join(""));
  return;
 }
 for(let x=0;x<3;x++) {
  if(w.at(-1)===x)continue;
  const next=counters.slice(); let ok=true;
  for(let j=0;j<3;j++)if(pairs[j].includes(x)) {
   if(next[j]>=0&&pairs[j][next[j]%2]===x)continue;
   if(++next[j]>8||pairs[j][next[j]%2]!==x){ok=false;break;}
  }
  if(ok)rec([...w,x],next,[...history,next]);
 }
}
rec([],[-1,-1,-1],[]);
const rev=w=>Array.from(w).reverse().join("");
if(bare!==1585||found.length!==16||
   found.some(w=>!w.startsWith("ABAB")||!w.endsWith("BABA")||w===rev(w)||!found.includes(rev(w))))
 throw Error("Darby skeleton count or exterior order");
```
The check concerns block order, not sampled numeric values or a length cutoff. The remaining route is to exploit the resulting strict shifts of exact exterior lengths in a finite edge palette or, conversely, to prove these shifts still form a Ramsey obstruction.
