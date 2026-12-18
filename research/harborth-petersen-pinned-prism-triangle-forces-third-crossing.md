# Pinning the repaired Petersen prism's outer triangle forces a third crossing

The unrestricted zero-bend integral crossing numbers of K₅, K₃,₃ and Petersen are [1, 1, 2](https://github.com/eliottcassidy2000/math/blob/8152e811f426b4f681c63c773b1ccbd147817429/research/weil-harborth-kuratowski-petersen-integral-crossings.md). But in the explicit [planar prism repair](https://github.com/eliottcassidy2000/math/blob/35cacdef18841293c1b8a97fe46296e54adc88dd/research/integral-drawings-kuratowski-petersen-exact-repair-census.md), keeping the triangular face with two restored-edge ports on its *same side* as the straight-line exterior forces **three** crossings, even with unrestricted real lengths. Three are attainable with integer lengths and integer coordinates. The constraint is the marked exterior cycle, not the arithmetic.

This is a finite example of the distinction in [Kintali's preprint](https://hexagonmath.org/pdf/2612.03660v1): building with a selected boundary is not the same as drawing a new chord through a boundary with all old ports and faces fixed. It does not test the preprint's general planar claim.

## Proof of the pinned lower bound

Label Petersen vertices by two-subsets of {0,1,2,3,4}; adjacent subsets are disjoint. In the named repair, remove e=(01,23) and f=(02,14). The outer prism triangle is 03–04–12, with actual outer boundary 03–14–23–04–12–03. The inner triangle is 24–13–34, with 01 on side 24–34 and 02 on side 13–34. The three spokes are 03–24, 04–13 and 12–34. Let L be the quadrilateral face between outer side 03–04 and inner side 24–13. Name the other two quadrilateral faces U (adjacent to 01) and D (adjacent to 02), and the bounded triangle I.

Neither missing edge has endpoints incident with a common bounded face: e starts in U or I and ends in L, while f starts in D or I and ends in L. An original straight segment stays inside the convex outer triangle. Each new edge must therefore cross at least one existing edge. If there are only two crossings total, e and f each cross exactly one old edge and cannot cross one another. The old edge for e is either the spoke 03–24 (U to L) or the inner side 24–13 (I to L). The old edge for f is either the spoke 04–13 (D to L) or the same inner side 24–13.

If one chooses that inner side, the two old crossed edges share a vertex (or are the same edge). Deleting their common vertex would remove both crossings and give a plane drawing of Petersen minus a vertex, which is impossible because it contains the archived K₃,₃ subdivision. So a two-crossing drawing must use both spokes. But within L, the endpoints of e and f then alternate around the boundary: 14 (f), 23 (e), the crossing on 04–13 (f), the crossing on 24–03 (e). The two chords in L must cross. Hence at least three crossings are needed. The argument works at every placement with this marked straight triangular exterior, not just the symmetric specimen.

## An attaining integer drawing

Start with the outer triangle (50,0),(−14,48),(−14,−48), and shrink by one half about the origin for the inner triangle. Put 01=(9,12) and 02=(9,−12) on the inner sides. Slide the outer ports to 14=(−14,56/3) and 23=(−14,−56/3). Each restored edge has displacement magnitudes 23 and 92/3, hence length 115/3. Scale by 3. The exact crossings are e with f, e with 13–24, and f with 13–24, in a 192-by-288 integer box.

The arithmetic is not why the pinned minimum is higher. Keeping either rational inner port fixed with horizontal coordinate different from the vertical boundary, the rational-distance outer ports are dense along that boundary: the required difference in heights is d·2t/(1−t²) for a rational t and rational horizontal separation d. This uses one rational degree of freedom per restored chord and preserves any open placement chamber reached this way. It cannot change the alternating endpoints above.

The replay also lists independent compact straight-line one-crossing certificates for K₅ and K₃,₃. For K₅ the five points have **all ten** distances integral in an 819-by-416 box. For K₃,₃ the sole restored edge is the paid chord from (−56,117) to (100,0), with length 195, in a 256-by-384 box. No box optimality is asserted.

~~~js
const det=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
function test(V,E,expected){
 const k=Object.keys(V),out=[],lens=[],sym=(...v)=>v.sort().join("-");
 const on=(a,b,c)=>det(a,b,c)===0&&c.every((x,i)=>x>=Math.min(a[i],b[i])&&x<=Math.max(a[i],b[i]));
 if(new Set(Object.values(V).map(String)).size!==k.length)throw "vertex collision";
 for(let i=0;i<E.length;i++){
  const [x,y]=E[i],a=V[x],b=V[y],l=Math.sqrt((a[0]-b[0])**2+(a[1]-b[1])**2);
  if(l%1||k.some(z=>z!==x&&z!==y&&on(a,b,V[z])))throw ["bad edge",x,y,l];
  lens.push(l);
  for(const [z,w] of E.slice(0,i)){
   if([z,w].includes(x)||[z,w].includes(y))continue;
   const c=V[z],d=V[w];
   if(det(a,b,c)*det(a,b,d)<0&&det(c,d,a)*det(c,d,b)<0)out.push(sym(sym(x,y),sym(z,w)));
  }
 }
 const box=[0,1].map(i=>Math.max(...Object.values(V).map(x=>x[i]))-Math.min(...Object.values(V).map(x=>x[i])));
 if(String(out.sort())!==String(expected.sort()))throw out;
 return {box,out,lens:lens.sort((a,b)=>a-b)};
}
const k={a:[714,0],b:[-105,208],c:[-105,-208],d:[0,0],e:[0,152]};
const ek=Object.keys(k).flatMap((x,i)=>Object.keys(k).slice(i+1).map(y=>[x,y]));
const b={a0:[-56,117],a1:[0,0],a2:[200,0],b0:[100,0],b1:[-56,192],b2:[-56,-192]};
const eb=[0,1,2].flatMap(i=>[0,1,2].map(j=>["a"+i,"b"+j]));
const p={"03":[-42,144],"04":[-42,-144],"12":[150,0],"24":[-21,72],"13":[-21,-72],"34":[75,0],"14":[-42,56],"23":[-42,-56],"02":[27,-36],"01":[27,36]};
const L=["01","02","03","04","12","13","14","23","24","34"];
const ep=L.flatMap((x,i)=>L.slice(i+1).filter(y=>[...x].every(k=>!y.includes(k))).map(y=>[x,y]));
const result=[test(k,ek,["b-d-c-e"]),test(b,eb,["a0-b0-a1-b1"]),test(p,ep,["01-23-02-14","01-23-13-24","02-14-13-24"])];
console.log(result);
~~~
