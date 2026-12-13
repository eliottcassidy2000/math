# Four clear staircase sheets are necessary and sufficient on a prime prefix

This continues the [literal disjoint cover test](https://github.com/eliottcassidy2000/math/commit/31f2a248cbace0b6210b8663a732d2e005b5090e). A tile consists of all subintervals of a top box [a,b]. It can use only cells strictly inside i+R>3t, so it is legal exactly when 3b<4a+R. A *sheet* consists of vertex-disjoint tiles; different sheets can read the same top interval. Thus each sheet itself meets the original nonoverlap condition, but using several sheets is a deliberate relaxation. Independent geometric sheet labels are not interchangeable with the valuation and height colours in a tile.

For the first 8,192 actual half-gaps, the minimum integral shift at each number of sheets is
```
maximum sheets      1       2    3    4
minimum shift    10418      5    3    1
```
In particular, a one-column translation of the strict boundary admits **four sheets**, but no three. The result covers every orange cell in the triangular prefix, not the infinite prime array. Conversely the obstruction to three (or to two) within this prefix persists in any infinite extension at the stated shift, because adding cells cannot make a previously infeasible cover feasible.

## A short lower-bound witness with four different records

Three row-7 heights at columns 21,22,23 are respectively 2,3,4, and the row-8 height at column 24 is 2. Their bases [21,28], [22,29], [23,30], [24,32] all intersect. At R=1 none of the six pairs fits in a legal joint tile: already the three consecutive pair hulls fail, and widening either side cannot improve the test. Thus they require four distinct tiles that all intersect at the top. Their chromatic number in the top-interval graph is four. These are four actual orange requirements, not four filled-in false cells.

## The same question on the infinite array has finite obstructions

Fix slope 3, finite shift R and a finite sheet count k. Every demand [i,j] has only finitely many legal containing tiles: their starts are in [0,i], and 3b<4a+R bounds their right endpoints. Use a binary variable for each legal tile in each named sheet. The coverage constraint at a demand is a finite disjunction; intersecting tiles in one sheet give a two-variable exclusion. If every finite prefix admits a k-sheet cover, all these finite constraints have the finite intersection property. Compactness of the product of two-point spaces gives an infinite cover, or one can diagonalize finite solutions over the countable list of variables. Thus any obstruction has a finite witness. This does not prove that all prefixes pass at k=4,R=1.

## Exact feasibility and replay

Retain only maximal demand intervals, so their starts a_j and ends b_j strictly increase in the same order. Every feasible tile collection can be reduced to consecutive blocks of these demands: remove contained tiles; order the surviving tiles by left endpoint (then the right endpoints also increase); assign each demand to the first tile that contains it. This assignment is monotone, since any earlier tile containing a later demand would also have contained an earlier demand assigned to a later tile. Shrink each nonempty tile to the hull of its block. No step increases overlap or violates the boundary.

If block starts are q_0<q_1<... then block h occupies [a_(q_h),b_(q_(h+1)−1)] (with the final end taken at the last demand). Greedy interval colouring uses at most k sheets iff for every h with h+k existing, b_(q_(h+1)−1)<a_(q_(h+k)). The inequality just says the oldest of the would-be k+1 overlapping intervals has finished before the newest starts. Therefore an exact finite recursion remembers the last k block starts, tries each legal next start, and checks this newest inequality. At k=1 the test compares the current end to the next start directly. The memoized recursion below gives the minimum shifts and exhibits a cover in each case. Both individual containment and triple-slope clearance remain named tests; the width parameter never substitutes for the arithmetic sign or valuation.

```js
const ck=(v,m)=>{if(!v)throw Error(m)};
function primes(n){const E=new Uint8Array(200000),p=[];for(let i=2;i<E.length;i++)if(!E[i]){p.push(i);if(p.length===n)break;for(let j=i*i;j<E.length;j+=i)E[j]=1;}return p}
function scan(a){
 let t=0,gap=-Infinity,orange=0,ext=Array(a.length).fill(-1),target=[];
 while(a.length){
   let hot=false;
   for(let i=0;i<a.length;i++)if(a[i]>=2){hot=true;orange++;ext[i]=i+t;gap=Math.max(gap,3*t-i);if(3*t===i)target.push([i,t,a[i]])}
   if(!hot)break;
   a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));t++;
 }
 const hull=[];
 for(let i=0;i<ext.length;i++)if(ext[i]>=0){
   const H=hull.at(-1);if(!H||i>H[1])hull.push([i,ext[i]]);else H[1]=Math.max(H[1],ext[i]);
 }
 const max=hull.reduce((a,b)=>3*(b[1]-b[0])-b[0]>3*(a[1]-a[0])-a[0]?b:a,hull[0]);
 return {t,orange,gap,target,max,shift:1+3*(max[1]-max[0])-max[0]};
}

function maximal(a){
 const ext=Array(a.length).fill(-1);
 for(let t=0;a.length;t++){
  let hot=false;for(let i=0;i<a.length;i++)if(a[i]>=2){hot=true;ext[i]=i+t}
  if(!hot)break;
  a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 }
 const M=[];let max=-1;
 for(let i=0;i<ext.length;i++)if(ext[i]>max){M.push([i,ext[i]]);max=ext[i];}
 return M;
}

function plan(M,R,k){
 const n=M.length,G=Array(n);let g=0;for(let j=0;j<n;j++){while(g<n&&3*M[g][1]<4*M[j][0]+R)g++;G[j]=g;}
 const ok=new Map();
 function go(q,j){
  if(G[j]===n)return [j];
  const hsh=q.join(",");if(ok.has(hsh))return ok.get(hsh);
  for(let h=G[j];h>j;h--){
   if(k===1&&M[h-1][1]>=M[h][0])continue;
   if(k>1&&q.length===k&&M[q[1]-1][1]>=M[h][0])break;
   const z=go(q.concat(h).slice(-k),h);if(z){ok.set(hsh,[j,...z]);return [j,...z];}
  }
  ok.set(hsh,null);return null;
 }
 const r=go([0],0);return r?.map((i,j)=>[M[i][0],M[(r[j+1]??n)-1][1]])??null;
}
const ps=primes(8194),g=Array.from({length:8192},(_,i)=>(ps[i+2]-ps[i+1])/2), M=maximal(g);
for(let k=1;k<=4;k++){
 let l=0,r=10418;while(r-l>1){const m=(r+l)>>1;if(plan(M,m,k))r=m;else l=m;}
 const cert=plan(M,r,k);text([k,r,cert.length,cert.slice(0,14)])
}

```
