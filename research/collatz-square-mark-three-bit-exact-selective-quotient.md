# One bit at each of three vertices is an exact selective mod-7 quotient

In the [selective square-mark lift](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md), call the three marked base vertices $A,B,C$ (IDs 1442, 1892, 1577). All other transitions allow any mod-7 change, including the wildcard resets. Only the three edges $AB,BC,CA$ preserve arithmetic transport. The [repriced certificate](https://github.com/eliottcassidy2000/math/blob/eb2687b5709b0bcb72a0c3723b5d3a385b487212/research/collatz-square-mark-selective-lift-two-price-8603.md) uses this graph to obtain `400k+620h >= 8603m`.

The seven-state residue register can be removed **everywhere except at the three named vertices, and there it can be replaced by one Boolean read**. The resulting graph has 10,150 cheap-transition vertices instead of 71,029, and accepts exactly the same **base edge walks**, finite or closed. Thus all prices that depend only on base edges are preserved, not just the known inequality. This is not an exact tracker of the residue at the end of a walk.

## The six-state path

At exponent 4 a necessary square check is that `4(5r+1)` is a square mod 7, so the allowed residues are 0, 2, 3, and 4. Transport $r\mapsto (3r+1)2^{-e}$ along each listed valuation word gives:

| Edge | Word | Surviving ordered residue pairs |
|---|---|---|
| AB | 41111 | 0→2, 3→4, 4→0 |
| BC | 41222111 | 2→0, 3→4 |
| CA | 41111 | 0→2, 3→4, 4→0 |

Keep the bits `A: r=2`, `B: r=3`, and `C: r in {3,4}`. The quotient of the eight transported pairs is exactly the directed path
```
B1 -> C1 -> A0 -> B0 -> C0 -> A1 .
```
This entire path has a **single simultaneous realization** in the full residue lift:
```
B[3] -> C[4] -> A[0] -> B[2] -> C[0] -> A[2] .
```
Consequently every finite uninterrupted run of selected edges in the quotient is realized by a subpath of the same full-residue path. Across an unselected edge, choices at its two ends are independent because every residue pair is allowed, so concatenate those realizations without any compatibility cost. This works cyclically as well; a closed walk using only selected edges does not exist in either graph. Conversely any full lift projects to the quotient.

## Minimality and uniqueness on live residues

The displayed realized path sees each of $A,B,C$ twice. Identifying the two occurrences at any one of them would close a directed walk, so each needs at least two classes. There cannot be fewer than six states in a quotient that adds no such walks. With six, the path visits every state and enforces their unique topological order. Label each pair as above. Extra arcs $A[3]\to B[4]$ and $A[4]\to B[0]$ force both $A$ residues into $A0$ and both $B$ residues into $B0$. Then $C[3]\to A[4]$ forces $C[3]$ into $C1$. This leaves only $C[2]$ free among the four square-compatible residues, and it has no selected incident arc. Non-square residues also have no such arc. Hence the bits are unique on live residues up to flipping the labels at any vertex.

This sharp reduction is different from merely deleting a cycle by ranking: the path that orders the quotient is itself realizable, so every weighted relaxation that accepts base walks remains exact. For example the [fixed-price sharp closed walk](https://github.com/eliottcassidy2000/math/blob/dd38cb7bce608bfd54d6e16b58af0104ab20ac95/research/cauchy-collatz-mod7-selective-fixed-price-sharp-6891.md) projects without changing cost.

## Compact direct certificate check

Use `graph(24,[5,11,23])` in the selective-lift note. Preserve the ordinary edge prices and its allowances, but use one state except at $A,B,C$. Map each of the eight true modular edges through the displayed bits. Replace every unselected edge with all pairs on its one- or two-element source and target fibers. There are **601,300** unselected edges after this duplication and eight selected edges counted with multiplicity (five distinct). Applying the repriced note's integer relaxation in ordinary-then-selected order still settles in ten passes. The minimum potential is **−5719**, and the minimum in the exponent-2 register is **−3075**. The bit-0 potentials at the three marked vertices are `[-1643,-3286,-9]`; the bit-1 potentials are `[-1652,-2061,0]`. The reset allowances are unchanged.

The numerical budgets still constrain a relaxation of Collatz square marks. Exactness here means no additional loss from compressing **this selective lift**, not that every base walk comes from a Collatz orbit.

Append this replay to the graph-builder definitions in the selective-lift note:

```js
const G=graph(24,[5,11,23]), M=1265, n=G.N;
const ids=[1442,1892,1577], bits=[[0,0,1,0,0,0,0],[0,0,0,1,0,0,0],[0,0,0,1,1,0,0]];
const ix=(i,b)=>b?n+ids.indexOf(i):i;
const opts=i=>ids.includes(i)?[i,ix(i,1)]:[i];
const ordinary=[],marked=[];
const S=new Set([0,1,2,4]);
for(const [i,j,t,g,w] of G.E){
 const k=ids.indexOf(i);
 if(k<0||j!==ids[(k+1)%3]){for(const u of opts(i))for(const v of opts(j))ordinary.push([u,v,g,t-g]);continue;}
 for(let x=0;x<7;x++){
   let y=x;for(const a of w)y=(3*y+1)*[1,4,2][a%3]%7;
   if(S.has((5*x+1)*4%7)&&S.has((5*y+1)*4%7))marked.push([ix(i,bits[k][x]),ix(j,bits[(k+1)%3][y]),g,t-g]);
 }
}
function verify(a,b,p){
const d=new Int32Array(n+3);
for(let t=0;t<30;t++){
 let moved=false;
 for(const E of [ordinary,marked])for(const [i,j,g,h] of E){
   const z=d[i]+a*g+b*h-p;if(z<d[j]){d[j]=z;moved=true;}
 }
 for(let i=0;i<n;i++){
   const A=i<8*M?2+2*Math.floor(i/M):18+2*(i-8*M);
   const g=Math.max(4,(24-A)/2),h=Math.max(24-g,A+g-1);
   for(const j of opts(i))if(d[j]+a*g+b*h-p<0 || i<M&&d[j]+8*a+31*b-2*p<0)return null;
 }
 if(!moved)return [t+1,d.reduce((x,y)=>Math.min(x,y),0),d.subarray(0,M).reduce((x,y)=>Math.min(x,y),0),Array.from(d.slice(n)),ids.map(i=>d[i])];
}
return null;}
if(ordinary.length!==601300||marked.length!==8||
   String(verify(400,620,8603))!=="10,-5719,-3075,-1652,-2061,0,-1643,-3286,-9")
  throw Error("compressed certificate");
```
