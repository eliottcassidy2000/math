# Cyclic Latin anchors cannot realize the tight fourteen-balanced senary profile

Take the [senary width-16 fourteen-balanced branch](https://github.com/eliottcassidy2000/math/blob/97d46b074cf7bec95e696e648683b17516feb5e0/research/senary-rainbow-sixteen-shell-overlap-necessary-geometry.md), with six matchings crossing the heaviest cut. Consider the subcase where the remaining eight balanced rows have seven of type i=2 and one of type i=3 (i is the number of internal edges on each shore). Suppose neither unbalanced partition covers a distance-one cut, so the six anchor matchings factor K₆,₆. Then their Latin square cannot be the cyclic Z/6Z table, or any relabeled variant. More generally the row test rejects any anchor in this subcase having three rows of the distance-two array with three intercalates each, indexed by disjoint pairs of shore vertices.

## Why the placement matters

The [exact Latin row loss](https://github.com/eliottcassidy2000/math/blob/45df1f2a54e1d701ffebcaedcd5576a2432f82f4/research/rainbow-senary-fourteen-balanced-forced-two-factorizations.md) says a shell-two row indexed by a pair of vertices has six minus the number of associated intercalates covered columns from the anchor matchings. In the cyclic table the three differences of size three give three disjoint row pairs, each with three intercalates (the relative permutation is three disjoint 2-cycles). The other twelve row pairs have none. Thus nine extra columns have to be supplied on a specific matching of row names. Neither unbalanced coordinate can spend the same capacity twice, and a type-i=2 matching covers four columns in each of its four rows. The type-i=3 matching contributes no cells in this shell.

Let U,V be the 15-entry row vectors of the two unbalanced rows; these come from profile (3,2,2,2,1,1). To cover a row with combined capacity x=U_j+V_j needs at least ceil(max(0,9−x)/4) type-i=2 row incidences, or ceil(max(0,12−x)/4) for a marked losing row. There are only 28 type-i=2 incidences available. Of the 716 possible row vectors, only 540 unordered pairs can pass even the unmarked test; 180 spend 27, 360 spend 28. For **every** such pair and every one of the 15 perfect matchings on the six row-shore vertices, imposing the extra loss on its three row pairs pushes the required incidences above 28. This check allows all the unbalanced profiles, even those violating the shell-one hypothesis, so it is an upper relaxation.

## Replay

Regenerate the 716 vectors `V` from the [row-incidence replay](https://github.com/eliottcassidy2000/math/blob/14fcc072642bb270d50d5b56a8104eeba9c474e5/research/rainbow-senary-fourteen-heavy-shell-row-incidences.md), where `A` lists the associated two-bit row masks. Then:

```js
const M=[];
function pair(f,s){
 if(!s.length){M.push(f);return;}
 for(let i=1;i<s.length;i++)pair([...f,A.indexOf((1<<s[0])|(1<<s[i]))],
  s.slice(1).filter((_,j)=>j!==i-1));
}
pair([],[0,1,2,3,4,5]);
const ceil=(k,x)=>Math.ceil(Math.max(0,k-x)/4);
const counts=[0,0];
for(let i=0;i<V.length;i++)for(let j=i;j<V.length;j++){
 const s=V[i].map((x,k)=>x+V[j][k]), d=s.reduce((n,x)=>n+ceil(9,x),0);
 if(d>28)continue;
 if(d<27)throw Error("unmarked lower bound");
 counts[d-27]++;
 if(M.some(q=>d+q.reduce((v,k)=>v+ceil(12,s[k])-ceil(9,s[k]),0)<=28))
  throw Error("marked row placement");
}
if(M.length!==15||counts.join()!=="180,360")throw Error("row census");
```

The cyclic example is rejected by the actual placement of repeated diagonal pairs, not merely by there being nine repeats. The other Latin structures and width 16 in general remain open.
