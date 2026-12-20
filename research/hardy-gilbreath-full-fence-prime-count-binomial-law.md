# The full 24-fence chart has an exact prime-edit count law

The [61-fence census](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md) identifies the full 24-chart with the Cayley graph of S4 on all six transpositions, with four named prime slots 41,53,61,71. The [uniform optimal-tree decomposition](https://github.com/eliottcassidy2000/math/blob/fefad9ee11bf2bc8f1390f56d278574f3f95af43/research/gilbreath-minimum-fence-spanning-tree-count-and-seam-law.md) makes the full-chart spanning tree independently uniform. [Euler's high-weight inventory](https://github.com/eliottcassidy2000/math/blob/6568c50c61d9da46db22d4d8c01a2d6b4b9590c4/research/euler-gilbreath-minimum-fence-high-edit-inventory-law.md) and [Kaczynski's restricted-rook law](https://github.com/eliottcassidy2000/math/blob/ba4b1834e1ae5b2f02f5c8b1f8394b09b65c4eba/research/gilbreath-restricted-fence-rook-spectrum-and-joint-tree-law.md) concern other independent components of the same optimum.

If X is the number of full-chart tree edges editing **one specified prime**, then exactly
```
X ∼ 3 + Binomial(9,1/4) + Binomial(6,5/8) + Binomial(5,1/2),
```
with independent terms in this distributional representation. Its mean is 23/2 and variance 139/32. For two distinct named primes within this chart the covariance is −139/96. This is a statement of the chart law, not independence between the four prime counts and not a law of prime starts.

## Weighted Laplacian and the four nontrivial representations

Give a transposition (ij) weight w_ij and put S=Σw_ij. The weighted regular Laplacian is Σw_ij(I−(ij)). Decompose the regular representation of S4. Besides the trivial summand there are the sign representation, the 3-dimensional standard representation, its sign twist, and the dimension-2 standard representation of S3 pulled back from the action on the three ways to split four labels into pairs. The dimensions squared sum to 24, so these exhaust it. On the nontrivial blocks:

- Sign gives eigenvalue 2S.
- Standard is the weighted four-vertex graph Laplacian restricted to the zero-sum subspace, with matrix L.
- Sign twist gives 2S I−L.
- In the action on pairings, opposite transpositions have the same image, so add their weights in pairs. This gives a weighted three-vertex Laplacian L' on its zero-sum subspace.

Each block occurs with multiplicity equal to its dimension. Thus the weighted tree polynomial is
```
(2S/24) det(L)^3 det(2S I−L)^3 det(L')^2 .
```
In particular this is a four-prime joint generating function if w_ij=x_i x_j, divided by its all-ones value.

For the one-prime count give just the three transpositions through the chosen label weight z and the others 1. Then S=3(z+1). The standard block has eigenvalues 4z,z+3,z+3: split the contrast between the distinguished vertex and the other three from the two contrasts among the three. The sign twist has eigenvalues 2(z+3),5z+3,5z+3. The two-dimensional block has eigenvalues 3(z+1),3(z+1), because all opposite-pair sums equal z+1. Hence
```
E[z^X] = z^3 ((z+3)/4)^9 ((5z+3)/8)^6 ((z+1)/2)^5 .
```
The four counts are exchangeable and their sum is the constant 46, since 23 tree edges each edit two labels. This gives the covariance from the marginal variance. The decomposition is on the named slot permutation, not the factorization of unlabeled graph edges.

## Exact check

Each tree polynomial has degree at most 23 in z. The replay verifies the identity at 24 integer points by weighted Laplacian cofactors, with exact integer arithmetic, including the zero-weight case.

```js

const permutations=a=>a.length?a.flatMap((v,i)=>permutations(a.filter((_,j)=>i!==j)).map(b=>[v,...b])):[[]];
const A=permutations([0,1,2,3]), E=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const d=A[i].map((x,k)=>x!==A[j][k]?k:-1).filter(k=>k>=0);
 if(d.length===2)E.push([i,j,d.includes(0)]);
}
function det(A){A=A.map(r=>r.slice());let prev=1n,sign=1n,n=A.length;for(let k=0;k<n-1;k++){
 if(A[k][k]===0n){let h=k+1;while(h<n&&A[h][k]===0n)h++;if(h===n)return 0n;[A[k],A[h]]=[A[h],A[k]];sign=-sign;}
 const p=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(A[i][j]*p-A[i][k]*A[k][j])/prev;for(let i=k+1;i<n;i++)A[i][k]=0n;prev=p;
}return sign*A[n-1][n-1];}
function tau(z){
 const L=Array.from({length:24},()=>Array(24).fill(0n));for(const [i,j,m] of E){const w=m?z:1n;L[i][i]+=w;L[j][j]+=w;L[i][j]-=w;L[j][i]-=w;}
 return det(L.slice(1).map(r=>r.slice(1)));
}
const P=z=>z**3n*(z+3n)**9n*(5n*z+3n)**6n*(z+1n)**5n;
if(tau(1n)!==22799473113563136n||E.length!==72)throw Error('unweighted');
for(let z=0n;z<24n;z++)if(tau(z)*P(1n)!==tau(1n)*P(z))throw Error(String(z));

```
