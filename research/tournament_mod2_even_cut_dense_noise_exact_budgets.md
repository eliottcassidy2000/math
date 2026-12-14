# Exact dense-noise budgets for modular tournament readout

After the intact registered spectra modulo two of an even-order binary board, [the full fiber classification and mark theorem](https://github.com/eliottcassidy2000/math/commit/5501951dd8b99bb3963cbab5b9ca5097a7d1a1cc) says that the possible indistinguishable differences are exactly the nonzero even cuts of the bipartite row-column label graph. A fixed bank of cell reads, allowing repetitions, corrects s errors and e known erasures exactly when its minimum nontrivial even cut has size at least D=2s+e+1. This note gives exact budgets near the dense end of every repeated-complete-board band, complementing the [one-error sparse construction](https://github.com/eliottcassidy2000/math/commit/e021352828d7cad09cd562c8f73c37b6156c2bc4).

For even n≥4 and integer m≥1, the optimum number E of cell reads is

| Required distance D | Condition | Exact E |
|---|---|---|
| 2m(n−1)−2u | 0≤u≤n/2−1 | mn²−nu |
| 2m(n−1)−2u−1 | 0≤u≤n/2−2 | mn²−nu−u−1 |

For m=1 the attaining constructions use only distinct cells. In particular for D=2n−3, all but one cell of the full board are necessary, even if repeated reads are allowed. For D=2n−4, deleting a whole matching is optimal. The odd-distance saving is not what one obtains by rounding a uniform multiplicity.

## Lower bound from opposite pairs

Let x_ij be the multiplicity of cell (i,j), and compare with m copies of the complete bipartite graph. Write deficits t_ij=m−x_ij, its row and column sums r_i,c_j, and total F=sum t_ij=mn²−E. Negative deficits are allowed: this is why the proof also handles repeated cells. Let S=2m(n−1)−D. The cut of one row vertex and one column vertex gives
```
r_i+c_j−2t_ij ≤ S,
(n−2)r_i + F ≤ n S,
(n−2)c_j + F ≤ n S.
```
If S=2u and F>nu, the last two inequalities and n≥2u+2 force every r_i,c_j≤u, contradicting F>nu.

If S=2u+1, set r_i=u+ρ_i, c_j=u+γ_j, F=nu+H. For H>0 and n≥2u+4 the last inequalities force every ρ_i,γ_j≤1. At least one row has ρ_i=1, and at least H columns have γ_j=1. In that row the first inequality forces t_ij≥ceil(γ_j/2). Summing gives
```
u+1 ≥ (H + number of odd γ_j)/2 ≥ H .
```
This proves the stated odd saving bound. The parity term in this inequality is needed: an average cut bound alone is weaker.

## Constructions and all even cuts

Start with m copies of every cell. For S=2u delete one copy of each of u disjoint cyclic matchings. For S=2u+1 choose u+1 rows and u+1 columns and delete one copy of their entire square. On the remaining rows and columns delete one copy of each of u disjoint cyclic matchings. The latter partition makes the row and column deficit either u+1 or u, and all opposite-pair cuts meet the bound from the first inequality. Same-shore two-vertex cuts also meet it: before deletions they have 2mn crossing edges and lose at most 2u+2.

For larger cuts take the smaller shore, of even size s in [4,n]. Before deletions the cut has at least m s(n−s/2) edges, since at most s²/4 cells join two labels in the shore. In the even construction the loss is at most us, leaving an excess over D of at least
```
(s−2)[m(n−(s+2)/2)−u] ≥ 0.
```
In the odd construction the loss is at most us+min(s,2u+2), because only 2u+2 labels have the extra unit of deficit. The excess is at least
```
(s−2)[m(n−(s+2)/2)−u]−min(s,2u+2)+1.
```
For s≤n−2 the bracket is at least two, so this is nonnegative. For s=n the bracket is at least one and min(s,2u+2)≤n−2, again giving a positive excess. Thus every even cut, not just opposite pairs, is protected.

By the [odd-total anchor transfer](https://github.com/eliottcassidy2000/math/commit/54c8d2904b07fd1db98cd3f453f0b31bcc03bada), the same budgets are exact in the worst-anchor model for closed mixed traces, and the constructions work at every prescribed odd-total binary anchor after the ordinary traces are known. This addresses modular spectral readout, not exact-integer spectra or arbitrary noise on the initial bank. The degree-and-pair method is related to the [two-sided local budget in the clique-transversal proof](https://github.com/eliottcassidy2000/math/commit/e98930c8cbfa50e1edb4ed5a6de3a42706826d7c), but the cuts here live in the bipartite graph of observation sites.

## Exact checks

The replay verifies 45 constructions and scans all 65,536 distinct-cell banks at order four. The latter give minimum sizes 6,8,10,12,15,16 for distances 1,2,3,4,5,6.

```js
function pop(x){let t=0;while(x){x&=x-1;t++;}return t;}
function dist(A){
 const n=A.length;let ans=Infinity;
 for(let u=1;u<(1<<(2*n))-1;u++)if(pop(u)%2===0){
  let z=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((u>>i^u>>(n+j))&1)z+=A[i][j];
  ans=Math.min(ans,z);
 }return ans;
}
function construction(n,m,s){
 const u=s>>1,odd=s&1,h=odd?u+1:0;
 const A=Array.from({length:n},()=>Array(n).fill(m));
 for(let i=0;i<h;i++)for(let j=0;j<h;j++)A[i][j]--;
 for(let i=h;i<n;i++)for(let j=0;j<u;j++)A[i][h+(i-h+j)%(n-h)]--;
 return A;
}
const tests=[];
for(const n of [4,6,8])for(const m of [1,2,3])for(let s=0;s<=n-2;s++){
 const A=construction(n,m,s),u=s>>1,expected=m*n*n-n*u-((s&1)?u+1:0);
 const ct=A.flat().reduce((a,b)=>a+b,0),D=2*m*(n-1)-s;
 if(A.flat().some(v=>v<0)||ct!==expected||dist(A)<D)throw Error([n,m,s,D,ct]);
 tests.push([n,m,s,D,ct]);
}
const best=Array(7).fill(Infinity);
for(let mask=0;mask<65536;mask++){
 const A=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>mask>>(4*i+j)&1));
 const d=dist(A),m=pop(mask);for(let j=1;j<=d;j++)best[j]=Math.min(best[j],m);
}

if(tests.length!==45||String(best.slice(1))!=="6,8,10,12,15,16")throw Error("check");
```
