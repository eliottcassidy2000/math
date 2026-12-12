# The Darby Γ pattern has a nested-edge palette, but its center word does not give a finite palette

This is a concrete test of [the finite-edge-color route to Erdős #592](https://github.com/eliottcassidy2000/math/commit/a3322f53e294a88a2f6f538c149b83d38b9be4f6). We use the explicit nine-run condition from Carl Darby's [Negative partition relations for ordinals](https://doi.org/10.1006/jctb.1999.1903), Definition 3.5 (see [notation audit](https://erdosproblems.ai/wiki/library/set_theory/darby_1999_negative_partition_relations_ordinals/definitions)). This is the Darby marked-word formulation, not an assumption that a particular reading of Schipperus's levels is equivalent.

## Nesting in a triangle

A word has distinct ordered coordinates, some marked box and some triangle. For an edge a→b, merge the two coordinate lists into runs. There are five a-runs A0,...,A4, alternating with four b-runs. The outer a-runs and all b-runs contain boxes. None of the three inner a-runs contains a box, and only the middle one, A2, contains any triangle mark (at least one). Call that run the **center word**, and its inclusive convex hull the central interval I(a,b). The endpoint orientation is determined by the pattern: a starts and ends the merged list.

If a→b→c and a→c, then all c-coordinates are in a single gap of consecutive box coordinates of b: for edge b→c the three internal b-runs are box-free and both outer b-runs contain a box. Within such a gap the c-span can encounter at most one of the a-runs relative to b; otherwise a whole b-run with a box lies between two c-coordinates. The neighboring box endpoints also keep the c-span inside the a,b shared interior, away from A0 and A4. For edge a→c, the c-span meets a triangle mark of a. Therefore the only a-run it can encounter is A2 relative to a,b. In particular the three nonempty inner a-runs relative to a,c all lie there. Hence
```
A2(a,c) is a subword of A2(a,b), missing at least one letter on each side.
```
Consequently the length of A2 is a triangle-breaking edge color. A uniform bound K on these lengths on a subhost gives a K-color edge cover by triangle-free graphs. To apply the ordinal reduction the subhost must still have full type and no full independent set. Countably many colors do not suffice for that reduction.


## No finite palette of just the center's marked word on the abstract host

Let u mean unmarked and t a triangle mark. For every p>q≥0 there are three abstract marked words forming a triangle with central words
```
a→b : u^p t u^p       a→c : u^q t u^q       b→c : u^q t u^q.
```
To build them, the c's first a-relative run has four c-blocks separated by the three inner b-runs. The last c-block in this split continues through the remaining three c-runs relative to a. Insert the two flanking inner a-runs of length p−q, on either side of A2(a,c)=u^q t u^q, and put boxes at all the c coordinates. The explicit schedule below verifies all nine runs in each pair. An infinite sequence u^j t u^j has two indices of the same color under any finite palette depending only on the central marked word, so the corresponding triangle is monochromatic. This failure concerns the abstract mark-word host. It does **not** transfer automatically to Darby's canonical ordinal host: an expansion proof preserving the marks and the three run patterns is needed.

The immediate next test is to keep an endpoint or at least one flank in the palette, or prove a bounded-center full-type subhost using the actual ordinal prefix constraints. No finite edge palette for that host has been derived and #592 remains open.

## 5,050 exact schedules

```js
const block=(letter,n,tag="u")=>Array.from({length:n},()=>[letter,tag]);
function triangle(p,q){
 const A=(n,t)=>block("A",n,t),B=(n,t)=>block("B",n,t),C=()=>block("C",1,"b");
 return [...A(1,"b"),...B(1,"b"),...A(1),...B(1,"b"),...C(),...B(1),...C(),
   ...B(q),...B(1,"t"),...B(q),...C(),...B(1),...C(),
   ...A(p-q),...C(),...A(q),...A(1,"t"),...A(q),...C(),...A(p-q),...C(),
   ...B(1,"b"),...A(1),...B(1,"b"),...A(1,"b")];
}
function center(w,a,b){
 const runs=[];
 for(const [k,t] of w)if(k===a||k===b){
  if(runs.at(-1)?.[0]!==k)runs.push([k,""]);
  runs.at(-1)[1]+=t;
 }
 if(runs.map(z=>z[0]).join("")!==(a+b).repeat(4)+a)throw Error("run pattern");
 for(const k of [0,1,3,5,7,8])if(!runs[k][1].includes("b"))throw Error("box");
 for(const k of [2,6])if(/[^u]/.test(runs[k][1]))throw Error("outer interior");
 if(runs[4][1].includes("b")||!runs[4][1].includes("t"))throw Error("central");
 return runs[4][1];
}
let checked=0;const T=n=>"u".repeat(n)+"t"+"u".repeat(n);
for(let p=1;p<=100;p++)for(let q=0;q<p;q++){
 const w=triangle(p,q);
 if(center(w,"A","B")!==T(p)||center(w,"A","C")!==T(q)||center(w,"B","C")!==T(q))throw Error([p,q]);
 checked++;
}
if(checked!==5050)throw Error(checked);
```
