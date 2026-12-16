# Legal sixteen-slot unit switches on both exact octic boards

The [sixteen-flip unit construction](https://github.com/eliottcassidy2000/math/blob/e2fca3211d07fff82c230e2f66031e4768c182cb/research/gilbreath-odd-quartic-unit-exact-sixteen-flips.md) has actual legal unreserved translates. Test the final boards in the [390-/302-toggle octic certificate](https://github.com/eliottcassidy2000/math/blob/7db9c01da6db30121893a46fdbfb32e67e86e1b7/research/gilbreath-octic-1048576-no-reserve-coprime-lag-repair.md). Exclude the four touched-hole pair slots and **every** slot used by the original repair, and require adds to be empty and drops occupied.

| Pair-slot radii to add | Pair-slot radii to remove | (16,320) legal centers (+ / −) | (32,192) legal centers (+ / −) |
|---|---|---|---|
| 12,72,74,156 | 13,55,89,155 | none / none | 2812,126691 / none |
| 12,48,84,134 | 25,35,89,133 | none / none | none / none |
| 36,54,72,76 | 35,59,65,79 | 3218 / 89857 | none / none |
| 36,60,90,120 | 43,67,77,123 | none / 92206 | 126689 / none |
| 56,84,132,138 | 47,101,115,145 | none / none | none / none |

Each radius means both the positive and negative offset from its center. Every row has equal square sums and fourth-power difference 12 on the positive radii; reflection gives fourth-power difference 24 and zero odd central moments. Thus the signed move leaves Newton grades zero through three exactly unchanged and pays one unit at grade four, with the sign reversed when the masks are exchanged. The table exhausts centers for these five masks only.

In (16,320), the +1 at 3218 is disjoint from both −1 choices, giving two more exact octic boards at those same holes, with no reservation or re-use. The paired move is not silent at grade five: a centered quartic unit at c contributes c−2 to the fifth binomial moment (raw fifth difference is five times c times the raw fourth difference). Hence the two net-neutral moves translate the fifth moment by **−86,639** and **−88,988** respectively. On (32,192) the two widely separated legal +1 centers 2812 and 126691 use the same mask, yielding two physical realizations of the same lower jet with grade-five difference 123,879. Neither conclusion says that a nonic exists on these shapes or that the signs occur on actual prime gaps.

## Replay

In each of the two published certificate scripts, take the prefix ending just before `const touched = ...` (spacing aside), so that `S` is the rounded occupancy and `moves` is the published list. Append the function below and call `audit(S,off,moves)`. It returns the five rows in table order, each as a pair of lists (+ centers, − centers).

```js
const units=[[1,[12,72,74,156],[13,55,89,155]],[1,[12,48,84,134],[25,35,89,133]],[1,[36,54,72,76],[35,59,65,79]],[1,[36,60,90,120],[43,67,77,123]],[1,[56,84,132,138],[47,101,115,145]]];
function audit(S,off,moves){
 const used=new Set();
 for(const [k,j,ds,sgn] of moves){
  let v=[[j,sgn]];
  for(const d of ds)v=[...v.map(([p,e])=>[p,-e]),...v.map(([p,e])=>[p+d,e])];
  for(const [p,e] of v){
   if(used.has(p)||off.has(p)||S[p]!==Number(e<0))throw Error("source replay");
   S[p]^=1;used.add(p);
  }
 }
 return units.map(([sgn,E,O])=>{
  const p=(A,k)=>A.reduce((s,a)=>s+a**k,0);
  if(sgn!==1||p(E,2)!==p(O,2)||p(E,4)-p(O,4)!==12)throw Error("not a unit");
  const w=Math.max(...E,...O), out=[[],[]];
  for(let c=w;c+w<S.length;c++)for(let d=0;d<2;d++){
   const ok=(a,e)=>[c-a,c+a].every(x=>!off.has(x)&&!used.has(x)&&S[x]===(e^d));
   if(E.every(a=>ok(a,0))&&O.every(a=>ok(a,1)))out[d].push(c);
  }
  return out;
 });
}
```
