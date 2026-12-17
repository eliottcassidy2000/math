# Three Pascal offset bands already have a Fano minor

[Neményi's two-band graph](https://github.com/eliottcassidy2000/math/blob/9be703a462fd3a441e60899e0ade55764c436608/research/gilbreath-prime2-phase-register-two-band-graph-rank.md) computes the uncropped marked high-row rank by successful unions. Three adjacent bands cannot in general be encoded by an ordinary graph in this way: their row matroid has an explicit Fano minor. There is still a sparse exact rank algorithm for any bounded number of bands, with no need to split them and lose cross-band dependencies.

## The obstruction is already a single four-term row

Write X=x^(d−s)(1+x)^s and Y=x^(-1)X. For s−d in {u,u+1,u+2}, multiply by x^(u+3), and put y=1+x. Write e_i=y^i. On band b=s−d−u the rows X,Y,X+Y become y^s times x^(3−b), x^(2−b), and their sum. Thus the first band has X=e_s+e_(s+1)+e_(s+2)+e_(s+3). Its two companions are e_s+e_(s+2) and e_(s+1)+e_(s+3); the other two bands are exactly the two-band graph rows.

Use origins i,i+1,i+2,i+3 (increase i to keep depths nonnegative). Choose the four-term X at i on band 0. On band 1 at i keep all three graph rows X,Y,X+Y, which yield the three pair sums among e_i,e_(i+1),e_(i+2). Those three pair sums span a two-dimensional space; keeping all three as named rows is intentional. On band 2 keep the one-term Y at each of the four origins. Contract Y at i+3, i.e. quotient by its one-dimensional span. The remaining seven columns are precisely the seven nonzero vectors in the span of e_i,e_(i+1),e_(i+2), the Fano matroid. It is not graphic: a simple rank-three graph has at most six edges (one four-vertex component gives the maximum). Since deleting or contracting a graph edge preserves graphic matroids, no ordinary graph can represent all these three-band dependencies even after an arbitrary simultaneous change of basis. This fixture is an **abstract selection of marked rows**. It is not asserted that the required phases come from a single physical route.

## One origin at each depth already suffices

There is also an abstract five-cell fixture with no repeated depth. Set u=0 and take offsets (2,1,0,1,2) at consecutive depths 0,…,4; the origins are (2,2,2,4,6). Thus the offset changes by at most one per step and the origin never decreases. Contract the Y of depth 0 (e₂) and the X+Y of depth 3 (e₅+e₆). Then the seven rows
`0:X; 1:X; 2:X; 1:X+Y; 3:X; 2:X+Y; 4:Y`
project to e₃, e₄, e₃+e₄+e₆, e₃+e₄, e₄+e₆, e₃+e₆, e₆. These are again all the nonzero vectors in three dimensions. No claim is made that these selections satisfy the physically coupled phase marks.

## A bounded frontier replaces union-find

If all offsets lie in u,…,u+W−1, normalize by x^(u+W). Every marked row is y^s times a polynomial of degree at most W. Process rows in increasing origin s, using leftmost pivots. In this order every earlier pivot has right endpoint at most s+W, and the new row cannot acquire a term below its origin. Thus in the reduction of one row the pivot index advances at most W+1 times, and all XORs use one W+1-column window. For sorted inputs this is O(R(W+1)) fixed-width XORs for R rows, using O(W) live window rows: when a new origin is reached, a pivot strictly to its left can be retired forever. With unbounded W, each XOR has the usual bit cost in W. This is exact **before physical crop**, not a guarantee that a low-mask tensor survives. It works with the phase-filtered rows, so it catches dependencies across all the adjacent bands at once. In the Fano fixture the uncropped rank is 4; the contracted rank is 3.

## Minimal replay

```js
const assert=require('node:assert/strict');
function Xpow(k){let x=1;while(k--)x^=x<<1;return x;}
function frontier(rows,W){
 rows=rows.slice().sort((a,b)=>a[0]-b[0]);
 const piv=new Map();let active=-1,n=0;
 for(const [s,b,g] of rows){
   for(const j of piv.keys())if(j<s)piv.delete(j);
   active=s;
   const x=Xpow(W-b),y=Xpow(W-b-1);
   let t=[x,y,x^y][g],i=s;
   while(t){
     while(!(t&1)){t>>>=1;i++}
     if(!piv.has(i)){piv.set(i,t);n++;break}
     t ^= piv.get(i);
   }
 }
 return n;
}
const rows=[[0,0,0],[0,1,0],[0,1,1],[0,1,2],
            [0,2,1],[1,2,1],[2,2,1],[3,2,1]];
assert.equal(frontier(rows,3),4);
const fano=rows.slice(0,-1).map(([s,b,g])=>{
 const x=Xpow(3-b),y=Xpow(2-b);return ([x,y,x^y][g]<<s)&7;
}).sort((a,b)=>a-b);
assert.deepEqual(fano,[1,2,3,4,5,6,7]);
```

The replay uses ordinary 32-bit masks only for small W (the supplied example is W=3); a wide implementation uses BigInt or word vectors. This is a finite rank theorem for collar bookkeeping and does not resolve the arithmetic supply of phase marks or Gilbreath's conjecture.
