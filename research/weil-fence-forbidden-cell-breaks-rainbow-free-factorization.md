# A forbidden cell can destroy the rainbow-free tree factorization

The [rainbow-triangle criterion](https://github.com/eliottcassidy2000/math/blob/e5f3726567df3f34ad46ea4ff30ca6bf450e3d05/research/weil-permutation-fence-rainbow-triangle-exact-factorization-gate.md) is exact on a **full** permutation chart. It does not survive arbitrary restriction, even the 18-state fence with one forbidden cell.

Number the four named rows 0,1,2,3. Color swap 01 red, swap 23 blue, and the four cross swaps green. This coloring has no rainbow triangle and gives the [balanced split law](https://github.com/eliottcassidy2000/math/blob/2c4cbdb713569d48973118e14abd88f7e314682d/research/weil-gilbreath-full-permutation-fence-laminar-edit-law.md) on all 24 states. Now forbid row 0 from taking slot 0. On the resulting 18 allowed permutations the joint tree count is **not** a sum of independent categorical draws. Forbidding row 0 from taking either slot 0 or slot 1 gives a different 12-state counterexample. This is compatible with the [forbidden-rectangle factorization](https://github.com/eliottcassidy2000/math/blob/91923323d5ec647e96156abae5f5f8f7f9b546fb/research/cauchy-gilbreath-forbidden-rectangle-fence-tree-law.md), whose color cuts are tied to the forbidden positions rather than to the fixed pairs used here.

## Exact test on an arbitrary connected subchart

For each color c let K_c be the corresponding reduced Laplacian, using any single common grounded vertex. Write K=Σ K_c. The probability polynomial is det(Σ w_c K_c)/det K. Its independent-categorical criterion is exactly commutation of K^(−1/2)K_cK^(−1/2), by the symmetric-pencil argument in the full-chart proof. This is equivalent to **K_i K^(−1) K_j being symmetric** for all pairs i,j. Plain noncommutation of the reduced K_c would not by itself be enough.

Ground the lexicographically last allowed permutation. With R the red cofactor and B the blue cofactor, the relevant entries of R K^(−1) B are:

| forbidden slots for row 0 | two named states u,v | (u,v) entry | (v,u) entry | det K |
|---|---|---:|---:|---:|
| {0} | (1,0,2,3), (1,2,0,3) | 0 | 3/140 | 35,846,737,920 |
| {0,1} | (2,0,1,3), (2,3,0,1) | 0 | −1/40 | 405,000 |

For n≤3, a no-rainbow coloring has at most two nonempty colors, and two whitened operators commute because they sum to I. Four labels are therefore the first possible size for this failure among connected restricted charts.

## Three-label check: full means K3,3

With all named swaps present at n=3 the weighted tree polynomial is 3(a+b+c)(ab+bc+ca)². Indeed the even and odd permutations form K3,3, and the three swap matchings give the cross matrix aI+bS+cS² for the cyclic shift S on three sites. On constant spatial frequency the two Laplacian eigenvalues are 0 and 2(a+b+c). Each of the two other blocks has determinant 3(ab+bc+ca). Multiplying nonzero eigenvalues and dividing by six proves the formula. It also gives the [corrected parity law](https://github.com/eliottcassidy2000/math/blob/fe6129e74eda510798265a9ceba83ace3f1cb4e4/research/gauss-full-permutation-fence-uniform-prime-parity.md): the unsigned count is 81, and a nontrivial sign cut gives −3, hence mass 2/9 at zero and 7/27 at each nonzero even mask. The squared quadratic is a product of two independent pair draws, not single-color draws.

## Integer replay

For the table, the rank-one determinant lemma reads det(K+B[:,j]R[i,:])−det K = det K · (R K^(-1) B)[i,j]. The supplied replay chooses the displayed indices directly and uses integer Bareiss elimination. The comparison stays exact even though an intermediate normalized entry is negative.

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]];
function mats(n,b,c){
 const V=perm([...Array(n).keys()]).filter(a=>a[0]>=b),I=new Map(V.map((a,i)=>[a.join(),i])),
 D=V.length-1,L=Array.from({length:3},()=>Array.from({length:D},()=>Array(D).fill(0)));
 for(let x=0;x<D;x++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const a=V[x].slice();[a[i],a[j]]=[a[j],a[i]];
  const y=I.get(a.join());if(y===undefined)continue;
  const r=L[c(i,j)][x];r[x]++;if(y<D)r[y]--;
 }
 return L;
}
function det(A){
 let sign=1n,d=1n;A=A.map(r=>r.map(BigInt));const n=A.length;
 for(let k=0;k<n-1;k++){
  let v=k;while(v<n&&!A[v][k])v++;if(v===n)return 0n;
  if(v!==k){[A[v],A[k]]=[A[k],A[v]];sign=-sign;}
  const piv=A[k][k];
  for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]*piv-A[i][k]*A[k][j])/d;
  d=piv;
 }
 return sign*A.at(-1).at(-1);
}
for(const [b,j,den,gain] of [[1,2,35846737920n,768144384n],[2,4,405000n,-10125n]]){
 const L=mats(4,b,(i,j)=>j<2?0:i>=2?1:2),K=L[0].map((r,i)=>r.map((x,k)=>x+L[1][i][k]+L[2][i][k]));
 const delta=(u,v)=>det(K.map((r,i)=>r.map((x,k)=>x+L[1][i][v]*L[0][u][k])))-den;
 if(det(K)!==den||delta(0,j)!==0n||delta(j,0)!==gain)throw Error([b,j]);
}
```

This is a restriction obstruction in a finite tree model. It does not affect the existence or nonexistence of actual prime runs.
