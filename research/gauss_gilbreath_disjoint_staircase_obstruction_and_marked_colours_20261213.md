# Disjoint Gilbreath staircases: exact obstruction and a marked colour carrier

Read [Cauchy's marked source cones](https://github.com/eliottcassidy2000/math/commit/5a134146f325553c2c150c6b02e45236ee1e2a34), the [perpendicular comparison sidecar](https://github.com/eliottcassidy2000/abstract-structures/commit/89b1a9d67184027862f402f07b7bfba2807ad06b), the [signed multiplication wedge and Collatz address](https://github.com/eliottcassidy2000/math/commit/e299cef524028c85e5414f1eac417e7d29a6855b), and the [reflection-matching square-sum chart](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054). This note separates the literal disjoint construction, which already fails under the proposed slope, from a disjoint certificate for actual hot ancestry. Neither result settles the prime wedge or Gilbreath.

## 1. Exact criterion for literal, disjoint, top-anchored triangles

Use coordinates (i,t) with causal base [i,i+t], and let a top-anchored tile with base [a,b] be all cells whose causal base lies inside it. Two such tiles intersect exactly when their top intervals intersect. Therefore each connected component of the interval-overlap graph of the required cells must lie in one tile. Conversely the component hulls are pairwise disjoint, and each hull gives one containing tile. If a component is unbounded, there is no cover by finite such tiles. These facts apply unchanged to the infinite half-line: interval connectivity means a finite chain of intersections, and two distinct component hulls cannot share an integer because the union of intervals in each component is its entire hull.

A tile is strictly inside i+R>3t if and only if a+R>3(b−a). The deepest cell (a,b−a) is worst, since all other cells lie at i>=a and t<=b−a. Accordingly each hull independently demands R>=1+3(b−a)−a for integral R. Making the tile larger cannot improve its budget. This is an exact criterion, not an optimization by area.

The marked actual contacts (21,7) and (24,8) force [21,28] and [24,32] to share a tile. Their joint hull already requires R>=13. The entire finite prefix of 8,192 true half-gaps has 51,806 orange cells, all on the nonstrict side i>=3t, but its component [3539,8191] requires **R>=10,418**. The finite prefix proves this as a lower bound for any disjoint cover of the full infinite prime array: extra orange cells can merge components or enlarge their hulls but cannot detach the existing chain. It does not prove there is no finite R on the actual primes.

## 2. An infinite countermodel even with no orange below depth one

Start an integer half-gap tape with 1 at index zero and 2 elsewhere, except on separated finite packets starting at s>=5. In a packet replace the tape by 1,3,1,3,... on [s,s+l−1]; leave at least two background sites between packets. The first difference is 2 on all interior packet edges, bracketed on both sides by 1, with 0 outside (and a 1 near the initial wall). Thus no 2 ever touches a 0 in that row; the second row is already binary and remains so. Every orange cell satisfies the **strict** wedge i>3t. Nevertheless the depth-one causal intervals [s,s+1],...,[s+l−2,s+l−1] all overlap in a chain, demanding one tile through [s,s+l−1]. Choose l so that 3(l−1)−s tends to infinity on the successive packets. This yields a single infinite positive, cap-three top tape for which *no finite intercept shift R* permits the disjoint full-cone cover. Even a constant bound on actual orange depth cannot prove the literal nonoverlap variant. This tape is synthetic, not asserted to consist of prime gaps.

## 3. Use a no-overlap certificate without filling every unused ancestor

For a strictly positive cell the larger parent is unique. An orange cell's larger parent is orange, so carrying the retained parent arrow gives a rooted forest on orange cells: time strictly increases away from the roots, and every nontop orange cell has exactly one incoming retained arrow. Distinct roots' actual vertex sets are disjoint, even if their entire causal cones overlap. This uses real comparison information, not an arbitrary parity route.

There is also an exact disjoint directed path cover, useful in place of filled triangles. In any finite downwards-closed truncation of this orange forest, let R0 be the number of roots and B0 the number of parents with two children. The minimum number of directed disjoint paths covering the vertices is R0+B0. Each parent can keep at most one outgoing edge in a path, and retaining any one at each nonleaf cannot create an incoming conflict because the parent of a child was unique. So exactly one deletion per branch is necessary and sufficient. The [knight-frame degree-forcing example](https://github.com/eliottcassidy2000/math/commit/0fba6c30eeeec05e4c6f3ec5002349c8f9fa1bc3) motivates this distinction: local degree constraints are not enough for one global tour; here acyclicity guarantees no hidden subtour. Paths are a deliberately different certificate, **not** a claim that literal full triangles can be made disjoint.

A useful palette on each retained arrow is:
- the root and retained direction (L or R), and the geometric budget;
- the exact sibling toll s (zero is a separate colour), or its paired low bits/odd residue together with the comparison mark when only a projection is being certified;
- for positive height h the valuation colour v2(h) and the odd mantissa h/2^v2(h) modulo a chosen odd wheel. Distinguish h=0, odd h>=3, and even h>=2. Parity alone cannot distinguish h=1 from h=3 or h=0 from h=2.

Along a root-to-cell path, height decreases by s exactly; geometric budget i−3t decreases by 3 on a move that keeps the column, 4 on a move that drops it. The two marked actual routes both start at source 28 of height 7 and end at height 2, so each spends integer toll 5. Their backwards letters are R^7 and L^4R^4, spending 4·7 and 3·4+4·4 respectively, both 28. Their common segment through (24,4) has height 4; their remaining sibling tolls back from the tips to that join are (1,1,0) and (1,1,0,0). In particular the longer sister route spends a different geometric schedule but the same height loss. This is where a zero-vs-paid register buys more than orange/no-orange.

## 4. Why the eighth wedge needs exactly one modular seam bit

Let q odd and rho(a)=min(a mod q, (−a) mod q). For parent residues, the signed/swap one-eighth wedge retains sorted magnitudes a<=b. Up to output sign, the two possible differences are rho(b−a) and rho(b+a): choose the first when the two centered signs agree, the second when they disagree. The two coincide iff a=0 or b=0, because agreement is equivalent to 2a=0 or 2b=0 modulo q. Thus **one relative sign bit is necessary and sufficient** off the zero axes to recover a one-step unsigned modular difference from the wedge. It is not a substitute for the actual larger-parent comparison when deciding which root owns a cell. With certified H and q>2H the unsigned residue recovers the exact height in [0,H]; with a fixed small q it does not.

The common transport language is affine packets: a square-sum move is x↦s−x, two such reflections translate by the difference of their square labels, a chosen fold branch is x↦epsilon(x−s), and an odd-to-odd Collatz packet on an odd wheel is x↦3·2^(−k)x+epsilon·2^(−k). The sign and the exponent mark are part of the address (the last map is invertible only when 3 is a unit). This is a dictionary of affine composition, not a conjugacy of the three dynamics. The two fold choices are the rotated diagonal pair behind (x+y)^2+(x−y)^2=2(x²+y²).

## 5. An exact square-sum reading of the marked integers

Apply the archived center rule at odd moduli 21=4·5+1 and 23=4·6−1. The complementary center pairs are (5,16) and (6,17). The second upper label 17 pairs with 8 by reflection in 25; this is the forced extension 8–17 at size 17. At size 23, the new square target 36 connects 15–21 and 13–23; the reflections in 25 give 7–18, 8–17, and 2–23. Exact DFS shows all five of these edges occur in **every** square-sum Hamilton path at size 23. Up to reversal the counts at 15,16,17,18,23,24 are 1,1,1,0,3,0. In particular 24 is the other reflection companion of 12 at target 36, but adjoining it loses Hamiltonicity at that size; the presence of a reflection is not the existence of a tour. This connects the requested numbers through named arithmetic operations; it does not infer the Gilbreath boundary from square-sum existence.

The next actual-prime step is a certificate on growing windows that limits the run of zero sibling tolls before the geometric budget is spent. Fixed-word colour frequencies do not supply it, and filling disjoint full cones has been ruled out as a consequence of the desired wedge alone.

## Exact replay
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
const ps=primes(8194), gaps=Array.from({length:8192},(_,i)=>(ps[i+2]-ps[i+1])/2);
const result=scan(gaps);ck(result.shift===10418&&String(result.max)==="3539,8191"&&result.gap===0&&String(result.target)==="21,7,2,24,8,2","prime hull");
const a=Array(1500).fill(2);a[0]=1;for(let i=5;i<=30;i++)a[i]=1+2*(i%2);for(let i=40;i<=499;i++)a[i]=1+2*(i%2);
const syn=scan(a);ck(syn.t===2&&syn.gap<0&&syn.shift>1000,"synthetic hull");
function square(n){
 const A=Array.from({length:n+1},()=>[]);for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)if(Number.isInteger(Math.sqrt(i+j))){A[i].push(j);A[j].push(i)}
 const paths=[];
 function go(x,m,p){if(p.length===n){if(p[0]<x)paths.push(p);return}for(const y of A[x])if(!(m>>y&1))go(y,m|1<<y,p.concat(y))}
 for(let i=1;i<=n;i++)go(i,1<<i,[i]);
 return paths;
}
let s=[15,16,17,18,23,24].map(n=>square(n).length);ck(String(s)==="1,1,1,0,3,0","square graph");
for(const p of square(23))for(const [a,b] of [[7,18],[8,17],[15,21],[2,23],[13,23]])ck(Math.abs(p.indexOf(a)-p.indexOf(b))===1,"marked square edge");
for(let m=3;m<=31;m+=2)for(let a=1;a<=(m-1)/2;a++)for(let b=a;b<=(m-1)/2;b++){
 const rho=v=>{v=(v%m+m)%m;return Math.min(v,m-v)};
 ck(rho(b-a)!==rho(a+b),"odd seam");
}
console.log({result,s});
```
