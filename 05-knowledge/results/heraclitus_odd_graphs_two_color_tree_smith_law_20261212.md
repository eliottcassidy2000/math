# Two marked colors on every odd Kneser graph

[Riemann's Petersen two-color block](https://github.com/eliottcassidy2000/math/commit/ce0a1a40bd74e82bb0f547ebbbe0328f8c82e9f3) works for every odd graph KG(2k+1,k), not only k=3. Color an edge by the unique element absent from its two disjoint k-sets. Give two colors weights s,t and all others weight 1. Put u=s+t, v=st and
```
n = binom(2k−1,k−1), d = binom(2k−1,k−2),
lambda_j = (−1)^j (k−j),
m_j = binom(2k−1,j) − binom(2k−1,j−1),
B_j = k²−lambda_j², A_j = B_j/(k+1),
F_0 = v+ku,
F_j = [1+2(k+1)/(k+lambda_j)]v + (2k+1)u+B_j,  for 1≤j<k.
```
A binomial coefficient with negative lower index is 0. The weighted tree polynomial is exactly
```
tau(s,t) = (k+1)^d/n · F_0 · product_{1≤j<k}(A_j F_j)^(m_j).
```
In particular no spanning tree misses two colors. For nonnegative integer weights not both zero and every prime p>2k+1, the p-primary critical group has one exponent v_p(F_0) and m_j copies of v_p(F_j); discard zero exponents. A rational F_j is legitimate in this formula: its denominator is a unit at the indicated primes. This does not classify the smaller primes, where rational harmonic bands can glue (as in [Ramanujan's binary result at k=3](https://github.com/eliottcassidy2000/math/commit/46ec72655677a701c05190b816c8f5855f0d25a1)).

## The single identity that generalizes the Petersen block

Partition the k-sets according to containing neither mark, each mark separately, and both marks. Index the first class by the complementary (k−1)-set in the unmarked ground set; index the second and third by their (k−1)-sets, arranging that their links to the first class have weights s,t. Index the fourth by its (k−2)-set. The two middle classes meet by the odd-graph adjacency P on (k−1)-sets. The first and fourth meet by the inclusion matrix M (on a row R and column D, entry 1 iff D⊂R). There are no other interclass or intraclass edges. The fourth class has block (k+1)I.

The overlap identity is **MMᵀ=P²−I**. In fact both off-diagonals count one iff the two (k−1)-sets differ by one element, and otherwise zero. The diagonal counts are k−1 and k respectively. Eliminating the fourth class therefore gives the following block on each spectral band of P:
```
[ u+(k²−lambda²)/(k+1)    −s      −t    ]
[ −s                      s+k    −lambda]
[ −t                      −lambda t+k  ]
```
The constant band lambda=k is a three-vertex Laplacian with cofactor F_0. For a nonconstant band, expansion gives A_j F_j. The multiplicities follow from the inclusion filtration: on (k−1)-sets T take the span of functions 1_(I⊂T) with |I|=j. Applying P gives (k−j)1_(I∩T=empty); inclusion–exclusion on I has top term (−1)^j times 1_(I⊂T). The span has dimension binom(2k−1,j): the up operator from i-sets to (i+1)-sets is injective for i below half the ground size, since its transpose D satisfies DU−UD=(2k−1−2i)I on i-sets and thus its squared norm is bounded below by (2k−1−2i) times the original squared norm. Composing up maps gives the asserted rank. This proves the band formula without assuming a rational basis of physical edges.

Delete a vertex in the first class for the matrix tree cofactor. The eliminated determinant contributes (k+1)^d. The remaining Schur complement has dimension 3n and constant null vector; its cofactor is its nonzero eigenvalue product divided by 3n. The product from the constant band is 3F_0. This proves the formula for positive weights and hence as a polynomial.

## Smith and probabilistic consequences

For p>2k+1 the projection onto each band works integrally: all differences of the lambda_j are p-units so Lagrange interpolation gives projectors over Z_p. The other elimination only divides by k+1. In nonconstant bands there are always two unit pivots. If all 2-minors vanish mod p, two of them force (k−lambda)(s−t)=0, so s=t=z, and force z(z+k+lambda)=0. If z=0 the lower block has unit determinant B_j. Otherwise z=−k−lambda, and another minor, up to sign, is lambda(2z+A_j)+z²=B_j(k+1+lambda)/(k+1), again a unit. This proves the Smith claim for each nonconstant block. The constant block has one unit pivot from k and its 2-minors have gcd F_0, leaving one finite factor and one free factor. All eliminated unit blocks add no p-primary torsion.

A uniform spanning tree’s two marked counts are the sum of n independent binary pairs in distribution: one pair from F_0 and m_j from F_j, each normalized at s=t=1. In a nonconstant band the quantity (coefficient of s)^2 minus (coefficient of st)(constant) is exactly (k+lambda_j+1)^2, so each binary pair individually has strict negative covariance; the constant band has the same sign since it has no (0,0) outcome. At k=3, multiplying A_j into F_j reproduces (5/4)(9v+7u+5) and 2(3v+7u+8).

The archive bridge is the old [tournament matching-flip Petersen calculation](https://github.com/eliottcassidy2000/math/commit/840b21301952ed72a74556772c810f88d55b4380). The crucial replacement for its five-point spectral accident is the all-k overlap identity: the incidence Gram matrix is a polynomial of degree two in the smaller disjointness graph, with no other operator to diagonalize.

## Exact replay

This compares with the literal weighted graph for 60 nonzero weight pairs at k=1,2,3,4, including the graph on 126 vertices.

```js
function C(n,r){if(r<0||r>n)return 0n;let a=1n;for(let i=1;i<=r;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;}
function formula(k,s,t){
 let n=C(2*k-1,k-1),a=(BigInt(k+1)**C(2*k-1,k-2))*(s*t+BigInt(k)*(s+t));
 let K=BigInt(k),den=n;
 for(let j=1;j<k;j++){
   const l=BigInt((-1)**j*(k-j)), B=K*K-l*l;
   const f=(B+2n*(K-l)*(K+1n))*s*t+B*(2n*K+1n)*(s+t)+B*B;
   const mult=C(2*k-1,j)-C(2*k-1,j-1);
   a*=f**mult;den*=(K+1n)**mult;
 }
 if(a%den)throw Error("formula not integral");return a/den;
}
function direct(k,s,t){
 const pc=a=>a===0?0:1+pc(a&(a-1));const all=(1<<(2*k+1))-1;
 const V=[];for(let mask=0;mask<=all;mask++)if(pc(mask)===k)V.push(mask);
 const A=V.map(()=>V.map(()=>0n));
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)if(!(V[i]&V[j])){
  const omit=all^(V[i]|V[j]);const w=omit===1?s:omit===2?t:1n;
  A[i][j]=A[j][i]=-w;A[i][i]+=w;A[j][j]+=w;
 }
 const M=A.slice(1).map(row=>row.slice(1));
 let d=1n;
 for(let r=0;r<M.length-1;r++){
  const b=M[r][r];if(!b)throw Error("zero pivot");
  for(let i=r+1;i<M.length;i++)for(let j=r+1;j<M.length;j++){
    const v=b*M[i][j]-M[i][r]*M[r][j];if(v%d)throw Error("Bareiss");M[i][j]=v/d;
  }d=b;
 }
 return M.at(-1).at(-1);
}
function test(){
 let n=0;
 for(let k=1;k<=4;k++)for(let s=0n;s<=3n;s++)for(let t=0n;t<=3n;t++)if(s||t){
  const a=formula(k,s,t),b=direct(k,s,t);
  if(a!==b)throw Error("determinant");n++;
 }
 return n;
}
console.log(test());
```
