# The 26-lane five-erasure profile with one seven and eight eights is impossible

Among weight profiles with **no weight-nine row**, the incidence bound permits only nine eights or one seven with eight eights. This note excludes the second. The unrestricted optimum is still 26 or 27.

## From equality to twenty incidence charts

Write R for the only weight-seven row. All eight other named rows have weight eight. The sum of the 26 column loads is 71, so the total number of pairs of rows meeting in a column is at least `2·71−3·26=64` (the pointwise bound is binom(t,2)≥2t−3). The outside-distance constraint gives upper bound `8+2·binom(8,2)=64`. Therefore the eight intersections with R are exactly one, the other pair intersections exactly two, and every column load is 2 or 3.

Each other row has one incidence in the seven columns of R. All seven inside columns must include at least one other row. Exactly one includes two: name that special pair a,b among the eight. The six others inside R consist of the singleton labels coupled with R. Outside R there are 19 columns and 56 incidences, hence eighteen triples and one pair. This outside pair must be a,b. Indeed each label has outside degree seven. The outside number of pair incidences at a label, counted with multiplicity over other labels, is 14 except for a,b, where it is 13 because the inside triple already uses their mutual incidence. Seven outside triples contribute 14; six triples and a pair contribute 13.

The remaining triple columns are distinct. They must cover every edge of the eight-label complete graph twice, except a,b which is already filled and cannot appear. The six triples through a encode a simple 2-factor on the six ordinary labels; similarly for b. The six triples on the ordinary labels alone have degree three at every label. Each four-set among the ordinary labels must contain a central triple: otherwise the XOR of its four rows has outside weight four, since each pair meets twice outside R. By taking complements on the six ordinary labels, the central triples therefore cover every central pair at least once. Explicitly the complements cover all pairs, and the complement family has the same pair counts as the original by degree three. The exceptional multiplicity-two pairs form a perfect matching, since the central triples contribute six pair incidences per label to five neighbors. The two 2-factors are therefore disjoint and partition the octahedral graph K₆ minus that matching.

Fix the matching to 01,23,45. Central triples have exactly one matching edge each: all six triangles together must use the three matching edges twice. Between two matched groups the four cross edges are used once, so their triangles must point in only one direction (two A-to-B triangles giving both B vertices, or vice versa). Each matched group supplies two triangles total. The orientations form a directed 3-cycle, giving exactly two central triangle families. There are ten unordered 2-factor partitions of the octahedral graph, giving only twenty combinations. They **all fail**, already on the split side of ordinary name 0. Relabeling a,b removes the order of the two factors, so the enumeration is exhaustive.

## Replay

```js
const E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const edge=(a,b)=>E.findIndex(([i,j])=>a===i&&b===j);
const T=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++)
 T.push([(1<<a)|(1<<b)|(1<<c),[edge(a,b),edge(a,c),edge(b,c)]]);
const target=new Uint8Array(15).fill(1);
for(const [a,b]of [[0,1],[2,3],[4,5]])target[edge(a,b)]=2;
const rem=E.map((_,i)=>i).filter(i=>target[i]===1);
const F=[];for(let u=0;u<1<<12;u++){
 const d=new Uint8Array(6);
 for(let j=0;j<12;j++)if(u>>j&1){const [x,y]=E[rem[j]];d[x]++;d[y]++;}
 if(d.every(x=>x===2)&&u<(u^4095))F.push(u);
}
const D=[];
function go(pos,sel){
 if(sel.length===6){if(target.every(x=>!x))D.push(sel);return;}
 for(let i=pos;i<T.length;i++){
  const [t,e]=T[i];if(e.some(j=>!target[j]))continue;
  for(const j of e)target[j]--;go(i+1,sel.concat(t));for(const j of e)target[j]++;
 }
}
go(0,[]);
const parity=new Uint8Array(512);
for(let x=1;x<512;x++)parity[x]=parity[x>>1]^(x&1);
let rejected=0;
for(const u of F)for(const B of D){
 const L=[...B,192,448,...Array.from({length:6},(_,i)=>256|(1<<i))];
 for(let j=0;j<12;j++){const[x,y]=E[rem[j]];L.push((1<<x)|(1<<y)|(u>>j&1?64:128));}
 if(L.length!==26||new Set(L).size!==26)throw Error("columns");
 const outside=L.filter(x=>!(x&1));
 if(!Array.from({length:510},(_,j)=>j+2).some(s=>outside.reduce((a,x)=>a+parity[x&s],0)<6))
  throw Error("unexpected candidate");
 rejected++;
}
if(F.length!==10||D.length!==2||rejected!==20)throw Error("count");
console.log({factors:F.length,triangleFamilies:D.length,rejected});
```

This extends the [26-lane quadratic seam](https://github.com/eliottcassidy2000/math/blob/c843d93680bc99cd0b22a81a1bb5df2a789cb567/research/cauchy-elliptic-five-erasure-26-quadratic-gluing-obstruction.md) to a profile without a nine-row. The [triangle-packing cutoff](https://github.com/eliottcassidy2000/math/commit/2bced58026f488834e72925aecc54b6ca652e3c3) motivates testing exact triangle incidence, [packing versus covering](https://github.com/eliottcassidy2000/math/commit/25499c447d4414779c8a55daf07b85430b903eae) motivates enforcing the independent four-set cover, and [the March tiling-class matching structure](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e) motivates keeping the matching labels rather than only the column-load histogram. These are finite trace-bank constraints, not a finite elliptic rank algorithm.
