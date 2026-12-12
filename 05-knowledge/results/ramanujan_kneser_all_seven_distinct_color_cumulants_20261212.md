# All seven distinct-color cumulants of the Kneser carrier

Let N_i count the edges omitting color i in a uniform spanning tree of KG(7,3). The [three-color Petersen calculation](https://github.com/eliottcassidy2000/math/commit/f2174ec402233ad97e9936905f0cae369e227d88) finds a positive third mixed cumulant despite negative pair covariance. Here is the full hierarchy through all seven marks. In particular the fourth and sixth mixed cumulants are also **positive**, which cannot be inferred from the alternating sign in the log-determinant expansion.

The result is for k **distinct** colors, any choice of them by symmetry. The third column is the distinct-color mixed moment, not the cumulant.

| k | Mixed cumulant | E[product of the k counts] |
|--:|--:|--:|
| 1 | 34/7 | 34/7 |
| 2 | −99/245 | 5681/245 |
| 3 | 186/42875 | 4660736/42875 |
| 4 | 158373/12005000 | 6002066813/12005000 |
| 5 | −947361/105043750 | 473441402003/210087500 |
| 6 | 555/941192 | 417788818759/42017500 |
| 7 | −495/1647086 | 6436179403147/150062500 |

## Transfer-current cycle calculation

Let L be the unweighted Laplacian and D_i the Laplacian restricted to the edges of color i. Work on the common mean-zero space, on which the weighted tree polynomial divided by its value at unit weights is
`det(I + Σ x_i L⁺D_i)`, with edge weight 1+x_i and L⁺ the inverse there (zero on constants). This is the matrix-tree eigenvalue product on a fixed subspace. An ordinary joint cumulant uses logarithmic weights, but the coefficient involving each chosen color just once is unchanged by x_i=exp(t_i)−1. Thus for a set U of size k its cumulant is
`(−1)^(k+1)/k · tr(Σ_{π of U} B_{π1}···B_{πk})`, where B_i=L⁺D_i.
Only the degree-k trace term can contribute. Individual B_i are similar on the mean-zero space to positive semidefinite matrices, but cyclic traces of their products are not sign-definite for k≥3. In particular the positive fourth cumulant gives a negative aggregate four-cycle trace.

The inverse is especially cheap:
`4900 L⁺ = 2501 L − 756 L² + 59 L³`.
It can be read off by interpolation at nonzero Laplacian eigenvalues 2,5,7, or verified directly by multiplying, as the replay checks the exact identity `35 L (4900 L⁺) = 4900(35 I−J)`. Build the sum of ordered products by the subset recurrence `T_U=Σ_{i in U} B_i T_{U−i}`, starting with the identity. The replay uses the integer-scaled matrices and just 127 nonempty subsets.

The moment column follows from the set-partition recurrence `M_0=1; M_k=Σ_j binomial(k−1,j−1) κ_j M_{k−j}`, classifying the part containing one selected color. These coefficients determine the full squarefree truncation of the normalized seven-color tree polynomial, not its terms with a repeated color.

```js

const masks=[];
for(let m=0;m<128;m++){let n=0;for(let x=m;x;x&=x-1)n++;if(n===3)masks.push(m);}
const n=35, make=()=>Array.from({length:n},()=>Array(n).fill(0n));
const X=Array.from({length:7},make), L=make();
for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(!(masks[i]&masks[j])){
 const c=31-Math.clz32(127^(masks[i]|masks[j]));
 for(const A of [L,X[c]]){A[i][i]++;A[j][j]++;A[i][j]--;A[j][i]--;}
}
const mm=(A,B)=>{
 const C=make();for(let i=0;i<n;i++)for(let k=0;k<n;k++)if(A[i][k])for(let j=0;j<n;j++)if(B[k][j])C[i][j]+=A[i][k]*B[k][j];return C;
};
const L2=mm(L,L),L3=mm(L2,L);

const P=L.map((r,i)=>r.map((x,j)=>2501n*x-756n*L2[i][j]+59n*L3[i][j]));
const den=4900n,V=mm(L,P);
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(V[i][j]*35n!==den*(35n*BigInt(i===j)-1n))throw Error("inverse");
const G=X.map(A=>mm(P,A)),F=[null];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const arr=[];
for(let m=1;m<128;m++){
 const A=make();let k=0;
 for(let j=0;j<7;j++)if(m>>j&1){
  const U=m^(1<<j),B=U?mm(G[j],F[U]):G[j];k++;
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)A[a][b]+=B[a][b];
 }
 F.push(A);
 if(m===(1<<k)-1){
  let p=A.reduce((s,r,i)=>s+r[i],0n)*(k%2?1n:-1n),q=BigInt(k)*den**BigInt(k),d=gcd(p,q);
  arr.push([k,String(p/d),String(q/d)]);
 }
}
const expected=[[1,"34","7"],[2,"-99","245"],[3,"186","42875"],[4,"158373","12005000"],[5,"-947361","105043750"],[6,"555","941192"],[7,"-495","1647086"]];
if(JSON.stringify(arr)!==JSON.stringify(expected))throw Error("cumulants");
console.log(arr);
```
