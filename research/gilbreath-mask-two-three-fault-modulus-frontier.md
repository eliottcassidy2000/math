# Seven reads modulo 11, nine modulo 16: two and three bad mask reports

This extends the [one-error threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md), not the prime conjecture. As there, an allowed query is an address (0\le s\le15) and a guard mask (S); for input mask (x) it reports the product of `max(1,s+1-4*j)` over (j∈x∩S), reduced modulo a single fixed (q). Repeated queries are distinct physical reads. Every statement concerns the same four-bit abstract mask, with adversarial symbol substitutions.

## Exact frontier close to the distance bound

For two errors, the smallest modulus admitting five reads is 17. Six never helps lower that modulus. For seven reads the smallest modulus is 11. For three errors, the smallest modulus admitting seven or eight reads is 17, for nine reads it is **16**, and for ten it is **11** (no smaller modulus permits ten). A bank may always be padded if extra reads are allowed.

An explicit seven-read bank modulo 11 uses the rows
```
(9,14), (13,11), (13,15), (15,15)   with multiplicities 2,2,2,1.
```
Every pair of distinct rows separates all masks. Thus a pair of masks can agree on at most two physical positions. Multiplicities 3,3,2,2 on the same four rows give ten reads of minimum distance at least seven.

At modulus 16 take the nine reports
```
(9,15), (10,15), (13,10), (13,11), (13,14),
(14,13), (14,13), (14,15), (14,15).
```
Any three positions jointly identify the input, including triples containing two copies of the same row. No two-mask pair can agree on three reports. This bank is longer than doubling any valid pair-test clique modulo 16, so the triple test is not merely duplicated pair testing. Modulo 17, repeat the injective row (15,15).

## Finite lower certificate and why it is exhaustive

Let (B_r) be the set of unordered input-mask pairs that collide in report row (r). Two report positions separate iff their collision sets have empty intersection. Three positions separate iff the three-way intersection is empty. A bank of (n\) rows tolerates (e\) errors iff every (n-2e\)-position projection is injective. Before modulus 17 no row is injective, as checked below. Thus a pair-test bank has no repeated row, and a triple-test bank cannot have three copies of any row. Constant rows can be replaced by an arbitrary nonconstant row without losing any separation, so they need not be searched. Exact maxima:

| q | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Every pair separates | 1 | 1 | 1 | 2 | 1 | 3 | 3 | 2 | 2 | 4 | 2 | 4 | 3 | 4 | 4 |
| Every triple separates | 2 | 2 | 2 | 5 | 2 | 6 | 6 | 4 | 5 | 8 | 5 | 8 | 6 | 8 | 9 |

The ten-read lower bound for three errors uses projections onto four positions. Here is a separate exact replay for that lower bound and the table: the recursion imposes every new intersection with the last chosen row and keeps rows in nondecreasing order. Every search includes zero and nonunit reports.
```js
function census(q) {
  const R = new Map();
  for (let s=0;s<16;s++) for(let S=1;S<16;S++) {
    const a=Array.from({length:16},(_,x)=>{
      let y=1;
      for(let j=0;j<4;j++) if(((S&x)>>j)&1) y=y*Math.max(1,s+1-4*j)%q;
      return y;
    });
    if(new Set(a).size>1) R.set(a.join(),{a,s,S});
  }
  const A=[...R.values()], n=A.length, V=A.map((_,i)=>i);
  const M=A.map(({a})=>{
    let b=0n,k=0n;
    for(let i=0;i<16;i++) for(let j=i+1;j<16;j++,k++)
      if(a[i]===a[j]) b|=1n<<k;
    return b;
  });
  if(M.includes(0n)) return {q,injective:true};
  const P2=M.map((u,i)=>V.filter(j=>j>i&&(u&M[j])===0n));
  let max2=0;
  function c2(l,P) {
    max2=Math.max(max2,l);
    for(let k=0;k<P.length&&l+P.length-k>max2;k++)
      c2(l+1,P.slice(k+1).filter(j=>P2[P[k]].includes(j)));
  }
  c2(0,V);
  const T=M.map((u,i)=>M.map((v,j)=>j<i?null:M.map(w=>(u&v&w)===0n)));
  let best=[];
  function c3(L,P) {
    if(L.length>best.length) best=L;
    for(let k=0;k<P.length&&L.length+2*(P.length-k)>best.length;k++){
      const u=P[k];
      c3([...L,u],P.slice(k).filter(w=>L.every(v=>T[v][u][w])));
    }
  }
  c3([],V);
  return {q,max2,max3:best.length,bank:best.map(i=>[A[i].s,A[i].S])};
}
const expected=[[1,2],[1,2],[1,2],[2,5],[1,2],[3,6],[3,6],[2,4],[2,5],
 [4,8],[2,5],[4,8],[3,6],[4,8],[4,9]];
for(let q=2;q<=16;q++){
 const z=census(q);
 if(String([z.max2,z.max3])!==String(expected[q-2]))throw Error('census '+q);
}
if(!census(17).injective)throw Error('injective');
```

For the ten-read lower bound, instead of assuming four-projection failure follows from the triple table, use this direct search (it allows up to three occurrences of each noninjective row). 

```js
function four(q) {
  const R = new Map();
  for (let s=0;s<16;s++) for(let S=1;S<16;S++) {
    const a=Array.from({length:16},(_,x)=>{
      let y=1;
      for(let j=0;j<4;j++) if(((S&x)>>j)&1) y=y*Math.max(1,s+1-4*j)%q;
      return y;
    });
    if(new Set(a).size>1) R.set(a.join(),{a,s,S});
  }
  const A=[...R.values()], n=A.length, V=A.map((_,i)=>i);
  const M=A.map(({a})=>{
    let b=0n,k=0n;
    for(let i=0;i<16;i++) for(let j=i+1;j<16;j++,k++)
      if(a[i]===a[j]) b|=1n<<k;
    return b;
  });
  if(M.includes(0n)) return {q,injective:true};
  const C=M.map((u,i)=>M.map((v,j)=>j<i?null:u&v));
  const D=C.map((row,i)=>row.map((b,j)=>j<i?null:M.map((w,k)=>k<j?null:M.map(t=>(b&w&t)===0n))));
  function visit(L,P) {
    if(L.length===10)return L;
    for(let k=0;k<P.length&&L.length+3*(P.length-k)>=10;k++){
      const j=P[k];
      const Q=P.slice(k).filter(z=>L.every((i,a)=>L.slice(a+1).every(h=>D[i][h][j][z])));
      const s=visit([...L,j],Q);if(s)return s;
    }
    return null;
  }
  return visit([],V)?.map(i=>[A[i].s,A[i].S])??null;
}
for(let q=2;q<=10;q++)if(four(q))throw Error('ten-read counterexample '+q);
```

## A uniform budget, not just the first three fault levels

At (q=11,13,15), the exact minimum number of reports of distance (d) is `ceil(4*d/3)`. This includes any combination of (t) wrong reports and (e) flagged erasures by taking (d=2t+e+1). Here are four input pairs covering the collision sets in each case:

| q | Four pairs (at least one collides in every allowed row) |
|---|---|
| 11 | (0,12), (0,8), (2,6), (0,2) |
| 13 | (0,11), (0,8), (0,1), (0,2) |
| 15 | (0,8), (0,2), (6,7), (1,5) |

Each row can separate at most three of the four pairs, and all pairs must be separated at least (d) times. A pair-test four-clique attains that bound by assigning the `ceil(4*d/3)` reads to its rows as evenly as possible: the worst pair can agree at most `ceil(n/4)` times. The four-cliques at moduli 13 and 15 are respectively (5,15),(13,15),(14,13),(15,15) and (11,15),(13,11),(13,13),(15,15). At modulus 16 the five pairs (0,8), (0,2), (0,10), (0,4), (6,12) similarly give the lower bound `ceil(5*d/4)`, but that bound is already not attained at (d=4) or (d=8), by the two projection maxima above.

This support certificate is the same type of witness as the [all-budget modulus-five result](https://github.com/eliottcassidy2000/math/blob/7ed41df3e99c9b083d877fa4a59a2520ce39ae23/research/heraclitus-gilbreath-mod-five-four-mask-all-fault-budgets.md), but the row families here admit a four-clique. These are fixed readouts, not lower bounds for adaptive readout or for actual prime gaps. The known [adaptive one-error thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/c80b12b6a7ee8e70289ac230e46649bd02026eb0/research/gilbreath-four-mask-adaptive-modulus-thresholds.md) do not imply the corresponding higher-error thresholds.

```js
for(const [q,pairs] of [
 [11,[[0,12],[0,8],[2,6],[0,2]]],[13,[[0,11],[0,8],[0,1],[0,2]]],
 [15,[[0,8],[0,2],[6,7],[1,5]]],[16,[[0,8],[0,2],[0,10],[0,4],[6,12]]]
])for(let s=0;s<16;s++)for(let S=0;S<16;S++){
 const f=x=>[0,1,2,3].reduce((u,j)=>(((S&x)>>j)&1)?u*Math.max(1,s+1-4*j)%q:u,1);
 if(!pairs.some(([a,b])=>f(a)===f(b)))throw Error('cover '+q);
}
```
