# Two cubes and two exceptions in the universal Petersen priority chart

Take the [one-center 144-configuration census and induced-subgraph filter](https://github.com/eliottcassidy2000/math/blob/cf03402866767282efd8b81478c083f19f2672fe/research/weil-petersen-one-center-universal-priority-for-six-exits.md). A hidden valid priority chart fixes one direction per Petersen edge, consistently across the six matchings. We want to recover its physical edge orientations, not a total ordering extending them. Read a named edge to see its orientation.

The sixteen acyclic charts form two 3-cubes with disjoint moving edges. With edges ordered
     
    01,04,05,12,16,23,27,34,38,49,57,58,68,69,79

and bit 1 meaning prefer the higher endpoint, the two cubes have representatives/masks (1136,2568) and (31496,1168): XOR the representative with any submask of its moving mask. The two cyclic local charts are 12088 and 24152, both isolated in the one-edge-flip graph. These masks are verified directly from the stated induced-subgraph filter below.

The sharp diagnosis budgets are:
     
                         fixed     adaptive
    sixteen acyclic        7           4
    all eighteen           8           5

Every fixed panel must include all six moving coordinates, since each one flips by itself inside its cube. On these six coordinates the projections of the cubes intersect in one word, and both cyclic exceptions share that word. Thus an acyclic panel needs at least one additional read, and the full panel at least two. The fixed reads 23 and 27 have signatures (1,1) on the first cube, (0,0) on the second, and (1,0),(0,1) on the two exceptions. They give both fixed upper bounds (use just 23 for the acyclic version). Adaptively read these selector bits and then the three moving coordinates of the selected cube, skipping the latter for a cyclic exception. For the acyclic case read only 23 first. The counting lower bounds ceil(log2(16)) and ceil(log2(18)) match. No geometric placement or crossed-edge lengths need to be queried.

This is a marked observation analogue of the [fifteen independent crossing-portfolio switches](https://github.com/eliottcassidy2000/math/blob/83a05217ca32bf298f04e088245769d45d77a859/research/petersen-uniform-crossing-covers-fifteen-independent-switches.md). Here the binary coordinates become readable after selecting a chart, rather than all occupying one common cube.

## Exact replay of the masks

```js
const E=[[0,1],[0,4],[0,5],[1,2],[1,6],[2,3],[2,7],[3,4],[3,8],[4,9],[5,7],[5,8],[6,8],[6,9],[7,9]];
const M=[[0,5,9,10,12],[0,6,7,11,13],[1,3,8,10,13],
         [1,4,5,11,14],[2,3,7,12,14],[2,4,6,8,9]];
const sub=x=>{const s=[];for(let y=x;;y=(y-1)&x){s.push(y);if(!y)return s;}};
const expected=[...sub(2568).map(x=>1136^x),...sub(1168).map(x=>31496^x),12088,24152].sort((a,b)=>a-b);
const got=[],bad=[];
for(let x=0;x<32768;x++){
 if(!M.every(m=>{
  const v=m.map(i=>E[i][x>>i&1]);if(!v.includes(0))return false;
  const t=E.filter(e=>e.every(i=>v.includes(i)));if(t.length!==2)return false;
  const d=t.filter(e=>e.includes(0)).length;
  return t[0].some(i=>t[1].includes(i))?d<2:d===0;
 }))continue;
 got.push(x);
 let remaining=new Set([...Array(10).keys()]);
 while(remaining.size){
  const sink=[...remaining].find(u=>!E.some(([a,b],i)=>
   (x>>i&1 ? b===u&&remaining.has(a):a===u&&remaining.has(b))));
  if(sink===undefined){bad.push(x);break;}
  remaining.delete(sink);
 }
}
if(String(expected)!==String(got)||String(bad)!=="12088,24152")throw Error("charts");
```
