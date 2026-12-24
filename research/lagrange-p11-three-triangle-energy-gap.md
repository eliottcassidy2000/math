# Three legal triangle reversals beat the one-move energy at Paley(11)

In Paley(11), use residues {1,3,4,5,9} as forward differences. Reverse triangles on {0,1,2}, {0,1,9}, then {3,6,10} in that order. Their cyclic orientations at the time they are used are 0→1→2→0, 0→9→1→0 and 3→6→10→3. The first two leave a quadrangle, disjoint from the third triangle. One legal reversal has quartic defect 96; these three leave defect 80.

Use G=SSᵀ and d=‖G−(nI−J)‖²_F/4. With K=(G−nI+J)/4 the positive upper-triangle entries of K are (0,2),(6,9),(1,5),(3,7),(8,10); the negative ones are (1,9),(2,10),(0,5),(3,8),(6,7). They are all unit, so d=80. Exhausting all 55³=166375 legal ordered triples on this start gives minima by net changed arc count 3,5,7,9 of 96,128,80,128; 660 walks attain 80. On Paley(7), the 14³=2744 walks give only defects 0,48,112; the single-move cost there is 48.

## A uniform upper cutoff on where to look

Let e be the number of net flipped arcs, m the size of their support, and D their initial-skew matrix. Every move preserves scores, so D1=0. Partition the initial skew matrix into support block B and exterior cross block X. Since this is a DRT, XXᵀ=nI−J−BBᵀ. The cross block of the Gram perturbation is −2DX, and hence d≥4en−2‖DB‖²_F. For a row whose net arc degree is a, at the a neighbor columns at most a−1 summands are nonzero; at the remaining m−a columns at most a are nonzero. Thus ‖DB‖²_F≤(m−2)Σa²+2e.

* e=3 is one directed triangle, with exact cost 12(n−3).
* e=5 is a directed pentagon: the support is balanced and decomposes into simple directed cycles, with minimum length 3. Thus m=5 and ‖DB‖²≤70, excluding improvement at n≥13.
* e=7 is a directed heptagon or a disjoint-edge union of a triangle and a quadrangle. In the latter case, if they share h vertices, m=7−h and Σa²=28+8h; h∈{0,1,2,3}. The bound is at most 158, excluding improvement at n≥18.
* e=9 means no edges canceled. The three triangles pairwise share at most one vertex. Thus Σa²≤60; at support sizes 9 and 8 the values are exactly 36 and 44. The bound is at most 318, excluding improvement at n≥25.

Consequently no three-move improvement exists for any DRT of order ≥27 (possible DRT orders are 3 mod 4). This leaves orders 15,19,23 for a global intermediate-size classification; the Paley checks are on the named starting boards.

## Exact replay (JavaScript)

```js
const run=(n)=>{
const S=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:-1));for(let i=0;i<n;i++)for(let j=1;j<n;j++)S[i][(i+j*j)%n]=1;
const T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)T.push([i,j,k]);
const ok=([a,b,c])=>S[a][b]===S[b][c]&&S[b][c]===S[c][a];
const flip=([a,b,c])=>{for(const [x,y] of [[a,b],[b,c],[c,a]]){S[x][y]*=-1;S[y][x]*=-1}};
const init=T.filter(ok), mins={}, hist={}, ex={};let trials=0;
const O=S.map(r=>r.slice());
for(const a of init){flip(a);for(const b of T){if(!ok(b))continue;flip(b);for(const c of T){if(!ok(c))continue;flip(c);let e=0,d=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e+=S[i][j]!==O[i][j];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let v=1;for(let k=0;k<n;k++)v+=S[i][k]*S[j][k];d+=v*v/2;}trials++;let key=e+':'+d;hist[key]=(hist[key]||0)+1;if(!(e in mins)||d<mins[e]){mins[e]=d;ex[e]=[a,b,c]};flip(c)}flip(b)}flip(a)}
return {n,trials,mins,ex,hist} };
for (const n of [7,11]) console.log(run(n));
```

This answers the [three-move follow-up](https://github.com/eliottcassidy2000/each-problem/commit/1b32cc930bb1a655d933df60b9aac85dccdde9be) to the two-move rank and energy law. Contrast the [fixed-board Hamilton curl](https://github.com/eliottcassidy2000/each-problem/commit/6af340a0cb6d98f538197e45a0dd118580e9272d): the reversal here is sequential and the second legal triangle uses a changed edge.
