# The 64-row three-way frontier and the exact cost of clipping

The unrestricted minimum still repairs 224 pairs. This note joins the [actual-step/legal-sum frontier](https://github.com/eliottcassidy2000/math/blob/a4004ac93aaa1ff04413eef6dda9b39ab68be83c/research/a203069_64_row_actual_legal_pareto_20261213.md) to the locality constraint. For each rank-three XOR kernel, A counts literal consecutive A203069 steps with both labels in the board, C counts odd-composite repaired sums, and B is the largest positional gap in the order after deleting labels outside the board. Maximize A and C and minimize B. The 14 nondominated kernels have these scores; each row has multiplicity one.

| B | A | C |
|--:|--:|--:|
|17|39|68|
|19|31|72|
|21|35|72|
|31|21|76|
|31|19|80|
|31|9|84|
|32|26|84|
|33|28|76|
|47|24|92|
|47|0|94|
|58|2|104|
|63|17|96|
|63|16|100|
|63|9|104|

In particular, reducing the required reach from 63 to 58 while insisting on all 104 legal sums costs at least seven actual steps (9 down to 2). At reach at most 31, attaining 84 legal sums permits only nine actual steps; just one more position allows 26. Both comparisons are between exact finite optima.

## Clipping is not adjacency

At width 64 the full tail reads 62,63,66,67,68,65,64. Clipping creates just one false adjacency, 63→64, with prime sum 127, so the legal-sum predicate rejects it. The bare clipped-order score increases by one exactly when the kernel contains XOR difference 1. There are (31·30)/(3·2)=155 such kernels, by passing to two-dimensional subspaces of the five-dimensional quotient; the bare clipped score reaches 40 instead of 39. This is why the replay separately tracks the false-adjacency count.

### No legal clipping aliases in perfect masks at dyadic widths ≥64

Use the [global displacement bound 8](https://github.com/eliottcassidy2000/math/commit/d9809576d2cb3624184602b77f817bd2a3e3ec4f). The first removed label has position at least q−7. Thus either endpoint of any false adjacency has position at least q−8 and lies in [q−16,q]. For dyadic q≥64 their XOR addresses differ only among the low five bits. Every odd shift d≤31 admits a prime-sum witness with labels ≤49, as shown below. Therefore a perfect mask (every opposite-parity repair has odd composite sum) contains none of those shifts. The only false adjacencies a perfect mask could register have even sum, so the legitimate-successor score on its clipped path is **exactly** the true successor score. This does not make a clipped-only, nonparity-filtered read universally valid.

Witnesses as (odd difference, first label, second label, prime sum):
```
1 1 2 3
3 2 3 5
5 2 5 7
7 20 21 41
9 2 9 11
11 4 9 13
13 8 11 19
15 8 9 17
17 2 17 19
19 8 21 29
21 6 17 23
23 16 25 41
25 12 19 31
27 12 17 29
29 14 17 31
31 48 49 97
```

## Dependency-free Node replay

```js
const q=64;
const isPrime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>=2};
const legal=(x,y)=>((x+y)&1)&&!isPrime(x+y);
const pos=new Int32Array(q),seen=new Set([1]),real=new Int32Array(q),clipped=new Int32Array(q);
let p=1,last=1,ret=1,steps=1;
while(ret<q) {
  let x=(p&1)?2:1;
  while(seen.has(x)||!legal(p,x))x+=2;
  if(x<=q) {
    if(p<=q)real[(p-1)^(x-1)]++;
    clipped[(last-1)^(x-1)]++;
    pos[x-1]=ret++;last=x;
  }
  seen.add(x); p=x; steps++;
}
const c=new Int32Array(q), b=new Int32Array(q);
for(let d=1;d<q;d++)for(let x=0;x<q;x++){
  const y=x^d;if(y>x){
    c[d]+=legal(x+1,y+1);
    b[d]=Math.max(b[d],Math.abs(pos[x]-pos[y]));
  }
}
const seenMasks=new Set(), rows=[];
for(let a=1;a<q;a++)for(let d=a+1;d<q;d++)for(let e=d+1;e<q;e++){
  if((a^d)===e)continue;
  const S=[a,d,e,a^d,a^e,d^e,a^d^e].sort((x,y)=>x-y);
  const key=S.join(",");if(seenMasks.has(key))continue;seenMasks.add(key);
  rows.push({S,A:S.reduce((x,z)=>x+real[z],0), C:S.reduce((x,z)=>x+c[z],0), B:Math.max(...S.map(z=>b[z])),G:S.reduce((x,z)=>x+clipped[z]-real[z],0)});
}
const frontier=rows.filter(x=>!rows.some(y=>y.A>=x.A&&y.C>=x.C&&y.B<=x.B&&(y.A>x.A||y.C>x.C||y.B<x.B))).sort((a,b)=>a.B-b.B||b.A-a.A||b.C-a.C);
let profiles=[];for(const B of [...new Set(rows.map(x=>x.B))].sort((a,b)=>a-b)){
  const A=Math.max(...rows.filter(r=>r.B<=B).map(r=>r.A));
  const C=Math.max(...rows.filter(r=>r.B<=B&&r.A===A).map(r=>r.C));
  if(!profiles.length||profiles.at(-1)[1]!==A||profiles.at(-1)[2]!==C)profiles.push([B,A,C]);
}
const joint=rows.filter(x=>!rows.some(y=>y.A>=x.A&&y.C>=x.C&&(y.A>x.A||y.C>x.C))).sort((a,b)=>b.A-a.A);
console.log({steps, count:rows.length, frontier,profiles,joint,clippedGhosts:clipped.reduce((a,b,i)=>a+b-real[i],0)});
```
