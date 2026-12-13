# Nearest unsafe panels at the minimum prime bank are Latin trades

The [signed checkerboard theorem](https://github.com/eliottcassidy2000/math/commit/397c60af28ed11f1cdf68f1d2bd70ecd6af8505d) leaves one case open: r scalar reads over F_p, p≥5, with exactly p^(r−1) equiprobable addresses. This case is exactly a Latin trade distance from the addition array. For r=3 the replay gives:

| p | Minimum total variation distance to the affine laws |
| ---: | ---: |
| 5 | 8/25 |
| 7 | 9/49 |
| 11 | 11/121 |
| 13 | 12/169 |

The [unit-box trade giving sharp precision loss at the same bank size](https://github.com/eliottcassidy2000/math/commit/e16ff681d2d62a3f2d868893c666db8026a4f95e) switches between two possibly unsafe Latin arrays. In a distance-to-safety problem one side must be affine. These are different extremal problems.

## Exact identification

Suppose every proper panel is safe (uniform on an affine subspace). If a proper projection is deficient, it gives a nontrivial affine equation among its coordinates. Solve it for one coordinate. Deleting that coordinate gives a safe marginal, and the full law is its affine lift. Thus every proper marginal of an unsafe law is uniform on the full smaller cube.

With p^(r−1) addresses, projection onto any r−1 coordinates is consequently a bijection. The joint law is uniform on the graph of a Latin (r−1)-dimensional hypercube: every input coordinate line sees every output once. Affine comparators with full proper marginals are uniform on the full cube or on a hyperplane with all coefficients nonzero. The full cube is at TV distance 1−1/p, and a comparator with a deficient marginal is at least that far by projection. Each remaining hyperplane reduces by independent affine relabelings to the graph of f₀(x)=Σ_i x_i. Two uniform graph laws have TV equal to their number of different cells divided by p^(r−1).

Let m_r(p) denote the minimum number of changed cells in a nontrivial Latin modification of f₀. A swap of two input levels changes only 2p^(r−2) cells, less than (1−1/p)p^(r−1). A distinct affine function differs in at least (1−1/p)p^(r−1) cells, so a closest nontrivial modification cannot itself be affine. Consequently the exact minimum distance is **m_r(p)/p^(r−1)**. In particular m₂(p)=2. For r=3, write T_p=m₃(p), the usual least trade size of the back-circulant Latin square.

## Scale in both the prime and the number of reads

An ordinary trade lifts by adding the extra coordinates unchanged, giving m_r(p)≤T_p p^(r−3). For a lower bound put c=ceil(√T_p). Then
```
                       m_r(p) ≥ T_p · c^(r−3).
```
In any changed array let A be the largest number of changed levels in any input coordinate. The support has size at most A^(r−1), but each of the A slices in that coordinate is a nontrivial modification of the affine slice below it. Its size is therefore at least A m_(r−1)(p). Thus A≥ceil(m_(r−1)(p)^(1/(r−2))); induct using T_p>(c−1)². For p=11 and 13 this gives base 4 between successive arities, rather than the elementary checkerboard's factor 2.

An elementary characteristic-zero obstruction also gives T_p≥2 log(p)/log(3). View the old and new trade cells as signed lists of triples with equal pairwise marginals. Put a real variable on each marked symbol, with separate variables in the three coordinates. On the common kernel of the old linear forms x+y−z, every new form must also vanish: their two sums of squares coincide by the equal pairwise marginals. Thus every replacement row vector is in the rational row span of the old-row matrix. But the actual labels in F_p satisfy the old equations and not the new ones. A nonzero maximal-rank minor coprime to p would preserve the implication modulo p by Cramer's rule. Hence a nonzero maximal minor is divisible by p. Hadamard's determinant bound gives p≤3^(T_p/2), since each old row has norm √3. This also works with r≥3 coordinates, using √r. The square-root upper bound T_p≤8√p follows from the ordinary Latin trade theorem of [Cavenagh and Ramadurai](https://arxiv.org/abs/1602.07734); neither general bound is needed for the exact small-prime table.

## Exact small-prime replay

Normalize a changed cell to (0,0) with new symbol 1 by simultaneous cyclic translations and common nonzero scaling, preserving the baseline. Column 0 then forces row 1 to change, and row 0 forces column 1 to change. Each changed row or column contains at least two changes, so a cap m leaves at most floor(m/2) rows or columns to choose. Within their intersection each row and column must permute its original symbols there; the outside cells are fixed. Enumerating exactly those possibilities proves nonexistence below each stated optimum and constructs a witness at it.

```js

function find(p,cap){
 const half=cap>>1,sets=[];
 function gen(A,j){sets.push(A);if(A.length===half)return;for(let k=j;k<p;k++)gen(A.concat(k),k+1);}
 gen([0,1],2);sets.sort((a,b)=>a.length-b.length);
 for(const R of sets)for(const C of sets){
  const b=R.length,c=C.length,rr=new Set(R),base=R.map(r=>C.map(x=>(r+x)%p)),row=[];
  for(let i=0;i<b;i++){
   const Z=[],P=base[i],opts=P.map((_,j)=>P.flatMap((v,l)=>rr.has((v-C[j]+p)%p)&&(!(i===0&&j===0)||v===1)?[l]:[]));
   function visit(j,used,A,cost){
    if(j===c){if(cost>=2)Z.push([A,cost]);return;}
    for(const l of opts[j])if(!(used&(1<<l))){
     const k=cost+ +(l!==j);if(k<=cap-2*(b-1))visit(j+1,used|(1<<l),A.concat(P[l]),k);
    }
   }
   visit(0,0,[],0);Z.sort((x,y)=>x[1]-y[1]);row.push(Z);
  }
  if(row.some(Z=>!Z.length))continue;
  const col=new Int32Array(c),cd=new Int32Array(c),table=[];
  function run(i,t){
   if(i===b)return cd.every(x=>x>=2)?table.slice():null;
   if(t+2*(b-i)>cap||t+cd.reduce((s,x)=>s+Math.max(0,2-x),0)>cap)return null;
   for(const [A,del] of row[i]){
    if(t+del+2*(b-1-i)>cap)break;
    if(A.some((x,j)=>col[j]&(1<<x)))continue;
    for(let j=0;j<c;j++){col[j]|=1<<A[j];cd[j]+=+(A[j]!==base[i][j]);}
    table.push(A);const D=run(i+1,t+del);if(D)return D;
    table.pop();for(let j=0;j<c;j++){col[j]^=1<<A[j];cd[j]-=+(A[j]!==base[i][j]);}
   }return null;
  }
  const W=run(0,0);if(W)return {R,C,W};
 }
 return null;
}
for(const [p,m] of [[5,8],[7,9],[11,11],[13,12]]){
 if(find(p,m-1))throw Error(["smaller trade",p,m]);
 const hit=find(p,m);if(!hit)throw Error(["no witness",p,m]);const {R,C,W}=hit;
 const grid=Array.from({length:p},(_,r)=>Array.from({length:p},(_,c)=>(r+c)%p));
 for(let i=0;i<R.length;i++)for(let j=0;j<C.length;j++)grid[R[i]][C[j]]=W[i][j];
 let errors=0;for(let r=0;r<p;r++){
   if(new Set(grid[r]).size!==p||new Set(grid.map(row=>row[r])).size!==p)throw Error("not Latin");
   for(let c=0;c<p;c++)errors+=+(grid[r][c]!==((r+c)%p));
 }
 if(errors!==m)throw Error(["support",p,errors,m]);
}

```
