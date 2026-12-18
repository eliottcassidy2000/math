# A disjoint 362-slot realization at the sharp sixth-moment mark budget

The [142-mark construction](prouhet-sixth-moment-exact-142-mark-universal-library.md) makes the 14-mark ideal switch and the 128-mark parity switch simultaneously writable in **362** slots. It sharpens the separate-window sizing and is shorter than the parity stencil of [the independent Riemann calculation](riemann-prouhet-sharp-sixth-moment-142-mark-library.md). It does not claim a global minimum, and the alternate 142-mark construction in [the erasure note](prouhet-sharp-sixth-moment-switches-with-prime-field-resultants.md) is a separate useful option.

The ideal stencil has sites {0,1,13,18,27,38,44,58,64,75,84,89,101,102}. Leave the parity stencil with steps (1,23,31,41,47,103,107) on [0,353] and translate the ideal stencil by −8. The supports are disjoint and their common enclosing interval is [−8,353], giving 362 slots. The reflected placement puts the ideal stencil at 259. Translating everything by 8 gives a nonnegative window.

In the following **restricted** census, the ideal stencil is fixed up to translation and global reflection, and the allowed parity lengths, besides 1, are the explicitly listed prime bank. All parity indices used in the winner are certified by the first note, not by a finite radix scan. For the listed bank the scan checks every potential fit of width ≤362 and finds precisely two reflected placements:

```js
const P=[0,1,13,18,27,38,44,58,64,75,84,89,101,102];
const B=[23,31,41,43,47,53,59,79,89,103,107,109,131,137,139,193];
const win=[];
function f(v,i,w,S){
 if(v.length===7){
  for(let h=w-361;h<=259;h++)
   if(Math.max(w,h+102)-Math.min(0,h)<362 && P.every(x=>!S.has(x+h)))
    win.push([w,v,h]);
  return;
 }
 for(let j=i;j<B.length&&w+B[j]<=361;j++){
  const b=B[j],T=[...S].map(x=>x+b);
  if(T.every(x=>!S.has(x)))f([...v,b],j+1,w+b,new Set([...S,...T]));
 }
}
f([1],0,1,new Set([0,1]));
if(JSON.stringify(win)!==JSON.stringify([[353,[1,23,31,41,47,103,107],-8],[353,[1,23,31,41,47,103,107],259]]))throw Error(JSON.stringify(win));
```
