# Scalar inventory frontier for 143 progressions in the named reserve

The [physical exclusion of 146](https://github.com/eliottcassidy2000/math/blob/c9a2d03b676d606f837f1cc9b643f129ba8f16a6/research/tournament-31-named-reserve-146-excluded-by-charge-and-four-cycle.md) makes 143 the next candidate. At 143 there are 12 mixed triangles. The mod-33 layer test and exact clock counts leave precisely nine ordered deficiency profiles, grouped into three cyclic orbits:

| Clock deficiencies (up to cyclic rotation) | Counts of types XXY, YYZ, ZZX in the reference profile | Orbit inventories per profile |
|:--|:--|--:|
| (0,3,4) | (0,7,5) | 330 |
| (1,1,5) | (1,4,7) | 225 |
| (2,2,3) | (3,4,5) | 275 |

There are 2,490 total scalar inventories. Other nonnegative integer deficiency triples summing to seven are excluded by these tests. In the only saturated case the five ZZX triangles use the five X holes, and their ten Z edges have even boundary, by the same path substitution as at 146. Consequently the seven Z singleton edges of the YYZ triangles also have even boundary. They decompose into one 7-cycle or edge-disjoint cycles of lengths 3+4 (which may meet); each singleton edge again fixes its YYZ triangle. This is the next physical test for that profile. The two all-deficient profiles cannot be reduced to a single saturated rainbow cycle in the same way.

The enumeration uses the 15 legal orbit starters in the named reserve and their three integer layer charges. It counts multisets of orbit types, not their translations or disjoint placements. Replaying the source from the link above through (but not including) its declaration `const count={}`, followed by this block, regenerates the result:

```js
const count={};
function walk(k,j,u,w){
 if(!j){if(!w.every(eq11))return;const r=u.map(x=>(x-5)/3);
  if(r.some(x=>x<0||x%1))return;const k=String(r);count[k]=(count[k]||0)+1;return;}
 if(k===V.length)return;const [A,B]=V[k];
 for(let h=0;h<=j;h++)walk(k+1,j-h,u.map((x,i)=>x+h*A[i]),w.map((x,i)=>x+h*B[i]));
}
walk(0,12,[0,0,0],[0,0,0]);const E={"0,3,4":330,"3,4,0":330,"4,0,3":330,
"1,1,5":225,"1,5,1":225,"5,1,1":225,
"2,2,3":275,"2,3,2":275,"3,2,2":275};
if(Object.keys(E).length!==Object.keys(count).length||
 Object.keys(E).some(k=>E[k]!==count[k]))throw Error(JSON.stringify(count));
```

The type counts follow by solving the clock equations, independently of the enumeration. No placement at 143 is asserted.
