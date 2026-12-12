# Darby's abstract triangle pattern: both complete flanks still cannot give a finite palette

2026-12-12. Follow-up to [the center-only obstruction](https://github.com/eliottcassidy2000/math/blob/e1369f3f3dc8007c4f6f655bbae90c76a13cecde/05-knowledge/results/ramanujan_erdos592_darby_nested_center_palette_barrier_20261212.md) for the nine-run marked pattern from [Darby, Definition 3.5](https://doi.org/10.1006/jctb.1999.1903). Work here is in the **abstract marked-word host**. No assertion that the schedules are realizable in Darby's actual ordinal-prefix representation is made.

## Claim

For an oriented pattern edge a→b, let (A1,A2,A3) be the three complete inner marked words of a, in their original order. Any finite palette depending only on this triple creates a monochromatic triangle on the abstract host. Thus knowing both flanks, even their exact lengths, not just a finite synopsis or one chosen flank, is insufficient there.

Write u for an unmarked coordinate, t for a triangle coordinate, and define the triple
`E(s,k) = (u^k, u^s t u^s, u^k)`
for s≥0 and k≥1. We use the following freely variable triangle:
```
for every p>q≥0 and k≥1, put d=p−q:
a→b has E(p,k);   a→c and b→c both have E(q,d).
```
It is the center construction with the first edge's two outer interior runs independently set to k, and the two flanks of b relative to c set to d. The explicit word below verifies every run.

## Palette argument

Let S_s be the nonempty set of all colors of E(s,k) as k ranges over positive integers. To avoid a monochromatic triangle, the color of E(q,p−q) must not belong to S_p: if it did, choose a k witnessing membership, and the displayed schedule realizes a monochromatic triangle. But that color belongs to S_q. Consequently S_q is not a subset of S_p whenever q<p. A finite palette has only finitely many possible subsets, so some S_q and S_p coincide, a contradiction.

The proof is quantitative: if there are r colors, then among the first 2^r values of s there are two with the same S_s, since these sets are nonempty. There is no bound on the needed k from the subset argument alone. The exact witness family makes the role of the flanks explicit: they matter to individual edge colors, but varying the long edge's flanks turns the obstruction into finite set inclusion.

## Exact schedule and replay

```js
const block=(letter,n,tag="u")=>Array.from({length:n},()=>[letter,tag]);
function triangle(p,q,k){
  const d=p-q;
  const A=(n,t)=>block("A",n,t),B=(n,t)=>block("B",n,t),C=()=>block("C",1,"b");
  return [...A(1,"b"),...B(1,"b"),...A(k),...B(1,"b"),
    ...C(),...B(d),...C(),...B(q),...B(1,"t"),...B(q),...C(),...B(d),...C(),
    ...A(d),...C(),...A(q),...A(1,"t"),...A(q),...C(),...A(d),...C(),
    ...B(1,"b"),...A(k),...B(1,"b"),...A(1,"b")];
}
function read(w,a,b){
  const r=[];
  for(const [x,t] of w) if(x===a||x===b){
    if(r.at(-1)?.[0]!==x)r.push([x,""]);
    r.at(-1)[1]+=t;
  }
  if(r.map(z=>z[0]).join("")!==(a+b).repeat(4)+a)throw Error("run pattern");
  for(const j of [0,1,3,5,7,8])if(!r[j][1].includes("b"))throw Error("box");
  for(const j of [2,6])if(!/^u+$/.test(r[j][1]))throw Error("flank");
  if(r[4][1].includes("b")||!r[4][1].includes("t"))throw Error("center");
  return [r[2][1],r[4][1],r[6][1]].join("|");
}
const E=(s,k)=>["u".repeat(k),"u".repeat(s)+"t"+"u".repeat(s),"u".repeat(k)].join("|");
let schedules=0;
for(let p=1;p<=40;p++)for(let q=0;q<p;q++)for(let k=1;k<=12;k++){
  const w=triangle(p,q,k);
  if(read(w,"A","B")!==E(p,k)||read(w,"A","C")!==E(q,p-q)||read(w,"B","C")!==E(q,p-q))throw Error([p,q,k]);
  schedules++;
}
if(schedules!==9840)throw Error(schedules);
console.log(schedules+" exact marked triangle schedules");
```

A finite palette can still look at the exterior runs, actual numeric coordinates, both endpoints' prefix ranks, or other data outside (A1,A2,A3). In particular this does not rule out finite edge coloring of the actual four-clique-free ordinal graph, and does not decide [Erdős #592](https://www.erdosproblems.com/592).
