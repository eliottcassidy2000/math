# Four-link whole-shore budgets: ten forbidden mask patterns and a sparse rule at every order

This extends [Euler’s three-link census](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/research/erdos600-three-link-tu-mask-forbidden-patterns.md). Fix one row class, and use the whole-row budget and one budget for each individual active link. Its column masks are binary. Bits outside the active row mask must first be erased. The statement concerns whether *every* legal aggregate budget lifts, not feasibility of one specified profile and not the whole Erdős problem.

## Four active links

Up to permuting the four link labels (not complementing them), there are exactly **ten minimal forbidden patterns**, with **26 labeled triples, 42 labeled quadruples, and no new five-mask obstruction**. The last point is significant: the matrix has five constraint rows, yet every failure is already witnessed on at most four opposite-shore mask classes and [two physical rows](https://github.com/eliottcassidy2000/math/blob/5474811160b9adc8fdae577dd9fca3518f857e60/research/erdos600-two-row-witness-for-every-nontu-budget.md). This is an exhaustive finite classification.

| Forbidden representative | Minor row labels, bits 1,2,4,8 and total | Orbit size |
| --- | --- | --- |
| {3,5,6} | 1, 2, 4 | 4 |
| {7,9,10} | 1, 2, 8 | 12 |
| {7,11,12} | 1, 4, 8 | 6 |
| {7,11,13} | 2, 4, 8 | 4 |
| {1,2,4,7} | total, 1, 2, 4 | 4 |
| {1,2,4,15} | total, 1, 2, 4 | 4 |
| {2,4,7,9} | total, 1, 2, 4 | 12 |
| {3,4,8,15} | total, 1, 4, 8 | 6 |
| {3,5,8,15} | total, 2, 4, 8 | 12 |
| {3,5,9,15} | total, 2, 4, 8 | 4 |

For the full four-link menu, a universally safe collection has at most **nine distinct masks**. There are **27** size-nine collections, **220** inclusion-maximal size-eight collections, and **three** inclusion-maximal size-six collections. In particular, safe-but-saturated menus can get stuck well below nine. For instance {0,5,6,9,10,15} is saturated at six; its pair masks are a 4-cycle, and the full mask stops every attempted enlargement. A largest example is {0,1,2,4,5,6,8,9,10}. More strongly, any bad four-link menu requires the total row or one of the three-link projections for its least obstruction; there is no obstruction genuinely requiring all four link rows, whether or not total is available. The witness rows in the table make this projection test immediate.

Proof of exhaustiveness: by the balanced-lift TU criterion, a given menu fails iff some square minor has absolute determinant larger than one. Size at most two is automatic. Ascend sizes three through five; check every column set and row set of the size, discarding a column set once it contains an earlier obstruction. This enumerates exactly the inclusion-minimal failures because a failure already contains the columns of a failing square minor. Canonicalize under all 24 permutations of the link labels, then count the complement of the upward closure among the 65,536 possible collections. Integer arithmetic is exact for these dimensions.

## Arbitrarily many links if each opposite class touches at most two

Form a graph on the active link labels with one edge for each present weight-two mask. Weight-zero and weight-one masks are allowed arbitrarily. Then **all link budgets together with the total budget are universally liftable iff this graph is bipartite.**

Use the [Ghouila-Houri criterion](https://www.numdam.org/item/10.24033/asens.1132.pdf#page=21). For a subset of rows not containing total, sign them by the two colors of the graph; a column has at most two ones and any such pair has opposite signs, so the signed sum is 0 or ±1. For a subset containing total, sign total positively and every selected link negatively. The signed sum is 1 minus an integer between zero and two. Hence the augmented matrix is TU. Conversely the vertex-edge incidence submatrix of any simple odd cycle is a bad determinant-two minor, as its determinant consists of two terms of the same sign. This explains the triple {3,5,6} as the first sparse obstruction and identifies long odd cycles as exactly the sparse obstruction at higher link counts. It also supplies a simple compression check without enumerating all mask sets. The total can become an independent obstruction only with higher multiplicity of coverage.

In the sparse class, the sharp maximum number of distinct masks is `1+n+floor(n²/4)`. The first two parts count the empty and singleton masks; the last is the maximum number of edges in a bipartite graph, attained only by the balanced complete bipartite graph (and the unique trivial edge set when n≤1). In particular only three of the 27 extremal four-link menus are sparse, one for each unordered 2+2 partition of the links. The other 24 reach nine with larger masks but not through this sparse mechanism.

## Exact replay (Node)

```js
const comb=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(y=>[x,...y]));
const perms=a=>a.length===0?[[]]:a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(y=>[x,...y]));
const det=a=>a.length===1?a[0][0]:a[0].reduce((s,v,i)=>s+v*(-1)**i*det(a.slice(1).map(r=>r.filter((_,j)=>i!==j))),0);
const bits=[1,2,4,8], rows=[0,...bits], masks=Array.from({length:16},(_,i)=>i), P=perms(bits);
const enc=xs=>xs.reduce((x,y)=>x|(1<<y),0), contained=(a,b)=>(a&b)===a;
const change=(x,p)=>p.reduce((y,e,i)=>y|((x&bits[i])?e:0),0);
const orbit=S=>Array.from(new Set(P.map(p=>enc(S.map(x=>change(x,p)))))).sort((a,b)=>a-b);
const decode=a=>masks.filter(x=>a&(1<<x));
const bad=[];
for(let k=3;k<=5;k++)for(const S of comb(masks,k)){
 const n=enc(S);
 if(bad.some(b=>contained(b.n,n)))continue;
 const W=comb(rows,k).find(R=>Math.abs(det(R.map(r=>S.map(x=>Number(r===0||Boolean(x&r))))))>1);
 if(W)bad.push({S,n,W});
}
const reps=bad.filter(({S,n})=>orbit(S)[0]===n).map(({S,W})=>[S,W,orbit(S).length]);
const safe=Array.from({length:1<<16},(_,n)=>n).filter(n=>!bad.some(b=>contained(b.n,n)));
const safeSet=new Set(safe), max=safe.filter(n=>masks.every(x=>Boolean(n&(1<<x))||!safeSet.has(n|(1<<x))));
const ct=b=>Array.from({length:17},(_,k)=>b.filter(x=>decode(x).length===k).length);
const maxReps=max.filter(n=>orbit(decode(n))[0]===n).map(n=>decode(n));
console.log(JSON.stringify({reps,counts:ct(bad.map(b=>b.n)),safe:ct(safe),max:ct(max),maxReps}));
```

The orbit rows and totals above are the frozen output of this replay. The archived [marked frieze diamond](https://github.com/eliottcassidy2000/math/blob/ee7a2d35593a78aa7287114a9d253a8e689e98a0/research/frieze_wedge_factoring_and_quadratic_polynomial_hierarchy.md) likewise distinguishes a joint load from two individually supplied ones; [chessboard parity scaffolds](https://github.com/eliottcassidy2000/math/blob/9f5abf3a3b675219e5303b478c4c017ce6c26b77/05-knowledge/results/chessboard_weave_20261006.md) give the correct type of two-color invariant for the sparse branch; [signed Sierpiński CRT neighbor budgets](https://github.com/eliottcassidy2000/math/blob/e79a49b0c17c78027961d95fd1663aa20b5d4aa5/research/sierpinski-signed-prime-crt-neighbor-ledger.md) illustrate why named disjoint bins matter for a joint quota, without identifying the arithmetic obstruction with these graph minors.
