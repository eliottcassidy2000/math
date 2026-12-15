# A twelve-state continuation register for the mixed Gilbreath collar

The [shared-input collar](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md) has a three-XOR cap-four test after its first extension. I kept that exact row, and asked what survives under repeated appending. The answer is a **minimal twelve-state register**, identifiable in four adaptive cap experiments, but requiring **five** worst-case raw XORs. Two extra cold bits cannot always be discarded: appending the single fixed even height 24 already raises the raw-query price from three to five.

## Transfer and exact compression

For a finite row let its right edge E list its rightmost height at every depth, shallow to deep. Appending x gives the new edge Q, with Q[0]=x and Q[j+1]=|Q[j]−E[j]|. This follows cell by cell from the absolute-difference rule. In particular equality of E implies equality in every future experiment; no growing two-dimensional triangle need be retained.

In zero-based indexing, let a,b,c be the toggles at sites 1,5,7, and u,v at sites 17,18. In every allowed completion of the actual-data collar the full edge is

    [4v, 4(u XOR v), 2,2,2,0,2,0,0,0,2,2,0,2,2,0,2,2,H],

where the value of H in order a+2b+4c is [8,4,0,0,4,0,4,0]. The finite identity is checked for each of the 2^11 completions in the replay, with a transparent direct fold. All twelve combinations of (H,u,v) occur. The original row is actual data from the linked proof; the toggles and additional heights are test inputs, not claims about subsequent prime-derived heights.

For one more appended x≥0, put k=v+(u XOR v) and g(x)=dist(x,4Z). The new apex is

    H + g(x) if H=0, or H−g(x) if H>0, for 0≤x≤22+4k;
    |x−(20+4k+H)| otherwise.

This follows by composing the edge folds: for H=0 the 0/2 part is g below its terminal turn and x−(20+4k) above; applying the last H fold gives the statement. Alternatively the replay checks all breakpoints (for integer centers a composition has integer breakpoints and is affine between them), then the common linear tail beyond the sum of the centers. Thus a single future exact-height read as a function of x cannot distinguish (u,v)=(1,0) from (1,1), at any x. Yet at H=8 the two-step append (0,20) separates them even at cap four: the former is safe, the latter breaches.

At x=24 the breach predicate is 1[H=8]·(u OR v). Over F₂ its degree is five, with top monomial abcuv. Thus at least five adaptive parity queries are needed: each leaf has an indicator which is a product of at most the query depth many affine forms, and summing the accepting leaves gives a polynomial for the predicate. Reading all five active coordinates meets the bound. The same lower bound applies to computing the continuation state itself. At x=0 only H=8 breaches, hence exactly three raw reads. Both bounds allow parity queries involving all eleven inputs.

## Minimality as a future interface

A cap experiment supplies a known word of one or two even heights, starts again from the same edge, and reports whether the final apex exceeds 4. The five experiments

    (0), (0,18), (0,22), (4,26), (8,34)

give distinct signatures on the twelve states (replay below). Therefore no state merger preserves all cap answers to all future words. In particular four bits of stored state are necessary and sufficient, distinct from the five raw reads needed to compute it. Four adaptive experiments suffice: start with (0). On breach use (6,34), then (0,16) or (0,20), according as that breaches or not. On no breach use (0,22), followed by (4,26) in either case. After those, the final word is (6,38) for outcomes 11 or 00 on the two latter reads, (0,18) for 10, and (0,26) for 01. Four are necessary by 12>2³. The existential experimental menu is not itself an assertion of access to prime inputs.

Three archive transfers: [twisted Zeckendorf wraps](https://github.com/eliottcassidy2000/math/commit/5b5a8006e5cf05ee40f2178788e034110c87865a) retain a marked wrap before cyclic averaging; here a two-step continuation exposes the order of equal-cost folds. [Petersen adaptive seam reads](https://github.com/eliottcassidy2000/math/commit/63e669ab75c1d5f7c0e8006f85875c9f41824850) distinguish a small target by branching on the seam; here the same idea compresses the experimental menu. [Positive frieze trimming](https://github.com/eliottcassidy2000/math/commit/60a826d704b6638cebf4f68227f86135352b71e6) keeps a representative under future multiplication; here representatives are exact and the allowed operation is a reflected tail. [Parity-preserving overlapping checks](https://github.com/eliottcassidy2000/abstract-structures/commit/82b62a48445e41e3a3f59b136ebf729490f33338) motivate retaining the same physical bits on the overlap, not independently reassigning them.

## Replay
```js
const base=[24,0,2,0,2,4,6,4,4,0,0,0,2,2,2,0,2,0,0];
const I=base.flatMap((x,i)=>x===0||x===4?[i]:[]);
function edge(row) {
  const E=[];
  while(row.length){E.push(row.at(-1));row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));}
  return E;
}
function step(E,x){const Q=[x];for(const e of E)Q.push(Math.abs(Q.at(-1)-e));return Q;}
const cap=(E,w)=>+(w.reduce(step,E).at(-1)>4);
const states=new Map;
for(let m=0;m<2048;m++){
  const row=base.slice();
  I.forEach((i,j)=>{if(m>>j&1)row[i]=4-row[i];});
  const H=[8,4,0,0,4,0,4,0][(m&1)|((m>>1)&6)], u=m>>9&1, v=m>>10&1;
  const E=edge(row), want=[4*v,4*(u^v),2,2,2,0,2,0,0,0,2,2,0,2,2,0,2,2,H];
  if(E.join()!==want.join())throw Error(m);
  states.set([H,u,v].join(),E);
}
const menu=[[0],[0,18],[0,22],[4,26],[8,34]];
const distinct=new Set, adaptive=new Set;
for(const [key,E] of states){
  const [H,u,v]=key.split(",").map(Number),k=v+(u^v);
  for(let x=0;x<=48;x++){
    const g=Math.min(x%4,4-x%4);
    const a=x<=22+4*k?H+(H?-g:g):Math.abs(x-20-4*k-H);
    if(step(E,x).at(-1)!==a)throw Error([key,x]);
  }
  if(E.reduce((a,b)=>a+b,0)!==20+4*k+H)throw Error("tail");
  if(cap(E,[24])!==+(H===8&&(u||v)))throw Error("formula");
  distinct.add(menu.map(w=>cap(E,w)).join(""));
  const a=cap(E,[0]), b=cap(E,a?[6,34]:[0,22]);
  const d=cap(E,a?(b?[0,16]:[0,20]):[4,26]);
  const e=a?0:cap(E,b?(d?[6,38]:[0,18]):(d?[0,26]:[6,38]));
  adaptive.add([a,b,d,e].join(""));
}
if(distinct.size!==12||adaptive.size!==12)throw Error("separation");
if(cap(states.get("8,1,0"),[0,20])!==0||cap(states.get("8,1,1"),[0,20])!==1)throw Error("hidden fold");
```
