# Two legal triangle reversals never improve the first positive DRT move cost

Start with a doubly regular tournament on n≥7 vertices, and perform two successive legal directed-triangle reversals. If the resulting quartic defect d is nonzero, then

    d ≥ 12(n−3),

the exact cost of one reversing triangle. This answers the rank-four interaction question after [the disjoint move formula](https://github.com/eliottcassidy2000/each-problem/commit/24df4f11444678cb8dc6f515a750519b3ab0f33d): the conclusion holds with no rank restriction and includes touching supports.

## Four cases

* **Identical triangles:** the second reversal undoes the first and d=0.
* **One shared edge:** the common edge cancels. The other four arcs form a directed quadrangle in the original tournament. For example if the original first triangle is a→b→c→a, the second now uses b→a→e→b and the net reversal is b→c→a→e→b. Thus the cost is 16(n−4)≥12(n−3) for n≥7.
* **Disjoint triangles:** the inherited interaction is bounded below by −96, hence d≥24(n−3)−96≥12(n−3) for n≥11.
* **One shared vertex:** both cycles were directed originally, since their edge sets are disjoint. Their signed change matrix E on the five-point support has 12 nonzero entries, each of absolute value one. The remaining four local arcs are the complete 2×2 comparison on the two pairs of leaves, hence only sixteen sign patterns. For A the original skew matrix on the support, the same expansion as in the disjoint proof gives

      d = 24n + ||AE+EA−2E²||_F² − 2||EA||_F².

  The constant term ranges over {-136, -120, -104, -72, -56}, with multiplicities {2,6,4,2,2} respectively. All are checked below exactly by five-by-five matrix multiplication. Therefore d≥24n−136>12(n−3) at n≥11. No claim that every sign pattern occurs in a doubly regular board is required.

All triangle reversals preserve regularity. At n=7 the exact regular census in [the integral defect note](https://github.com/eliottcassidy2000/math/commit/7b817ec9601c3bbcb9b8edaca63bc4ffdd4bc533) gives the only defects 0,48,112. In particular neither a disjoint pair nor a shared-vertex pair can have a nonzero gap below the single triangle cost 48. At n=3 every legal pair uses the same support and returns the original board.

Thus the first opportunity for a lower nonzero energy from interacting repair moves lies beyond two moves (or behind a different family of moves), not merely behind a hidden rank-four component. The estimate says nothing about the minimum gap over all regular tournaments that cannot be connected to a DRT by two triangle reversals.

Three archive lenses: [boundary Pfaffian quartet](https://github.com/eliottcassidy2000/math/tree/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/tournament_weil_boundary_pfaffians_20261209), [physical move seam](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/tournament_weil_surface_trace_clocks_20261209/PHASE_AND_MOVES.md), and [local skein difference](https://github.com/eliottcassidy2000/math/commit/f885be23e3208889225750f5d63a07d563517f76).

```javascript
const a=(()=>{
const mul=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,v,k)=>s+v*B[k][j],0))),ns=A=>A.reduce((a,r)=>a+r.reduce((x,v)=>x+v*v,0),0);
let n=5,E=Array.from({length:n},()=>Array(n).fill(0));for(let [i,j] of [[0,1],[1,2],[2,0],[0,3],[3,4],[4,0]]){E[i][j]=1;E[j][i]=-1;}
const r=[];for(let m=0;m<16;m++){let A=E.map(z=>z.slice());for(let i=1;i<3;i++)for(let j=3;j<5;j++){A[i][j]=(m>>((i-1)*2+j-3)&1)?1:-1;A[j][i]=-A[i][j];}let U=mul(E,A),V=mul(A,E),W=mul(E,E);r.push(ns(U.map((x,i)=>x.map((z,j)=>z+V[i][j]-2*W[i][j])))-2*ns(U));}return r;})();
const h={};for(const x of a)h[x]=(h[x]||0)+1;
if(h[-136]!==2||h[-120]!==6||h[-104]!==4||h[-72]!==2||h[-56]!==2)throw Error(h);
console.log(h);
```
