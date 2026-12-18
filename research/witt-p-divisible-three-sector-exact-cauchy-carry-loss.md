# P-divisible Witt exponent: the real shear costs a sharp Cauchy-sized block

In depth two, take odd characteristic p, exponent e a positive multiple of p, and raw vanishing cutoff ep in all three source sectors (normalized threshold g=e). In contrast to the [low-order straightening range](https://github.com/eliottcassidy2000/math/blob/07800501275df3ed32fdff6c67d5ba05122c71b3/research/witt-three-sector-global-shear-straightening-low-orders.md), ignoring the Witt addition term now **overcounts** the simultaneous dimension, even without slot bounds. Across all homogeneous weights the extra count is exactly (p²−1)/4, distributed in degrees 2p,…,3p−2. This is a source local test at an exponent permitted by the definition, not a statement about which exponents the final certificate uses.

The [all-exponent chart calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/bb9542ae2997fae06a901de354ef74cf8ac49867/abstract-concepts/original-witt-depth-three-all-exponents-prime-power-clock.md) gives raw orders (e,ep) in the collapsing slot at depth two: a p-divisible binomial coefficient moves the first nonconstant term to Witt coordinate 2. The residues at coordinates 0 and 1 are independent. With x,y the heads and J,K the tails, the three ideals for the stated cutoff are therefore
```
(x^p,J), (y^p,K), ((x+y)^p,J+K−C),
C=((x+y)^p−x^p−y^p)/p
```
where C is formed integrally before reduction. The expression (x+y)^p in the ideal is evaluated in characteristic p.

## The actual loss relative to the model C=0

The first two ideals intersect in their product, since their generators involve disjoint sets of variables. Map this product to the third chart, putting u=x+y and J=C−K. Let S=K_field[u,y]/(u^p). There x^p=−y^p, so the image is the product (y^p,C−K)(y^p,K) in S[K]. In its quotient, the monic relation K²=C K reduces the module to constants and terms linear in K. The remaining relations reduce precisely to
```
y^(2p)=0, y^p K=0, C y^p=0.
```
Indeed multiplication by K preserves those relations, and together with K²−CK they generate the product ideal. Hence the third-chart image has gained exactly the rank of multiplication by C y^p on S/(y^(2p)), compared with C=0. The simultaneous kernel loses the same rank, weight by weight. Neither the opposed ideals nor the third quotient by itself changed dimension.

In coordinates u,y the relevant carry has coefficients −1/a on u^a y^(p−a), 1≤a≤p−1, by reducing binom(p,a)/p with the sign from x=u−y. Remove the factor u y^(p+1) from C y^p. The remaining rank is multiplication by the degree p−2 polynomial
```
H = −sum_(a=1)^(p−1) u^(a−1) y^(p−1−a) / a
```
in K_field[u,y]/(u^(p−1),y^(p−1)). This follows by restricting the inputs to the monomials not already killed by that factor. In input degree j, 0≤j≤p−2, the matrix has rows i=j,…,p−2 and columns b=0,…,j, with entries −1/(i−b+1). It is a Cauchy matrix with distinct row and column points and no zero denominator. The rank is min(j+1,p−1−j). A square Cauchy minor is invertible by the ordinary Vandermonde numerator formula, or by multiplying each row by its denominator product and using interpolation. Summing over j gives (p²−1)/4.

## Absolute dimension at any weight

For the model C=0 let d=n−pt. In tail count t=0 the dimension is (n−3p+1)_+. For t=1 it is (d−p+1)_++(d−2p+1)_+: the three linear forms to be multiplied are x^p,y^p,u^p, and u^p=x^p+y^p. Their relation nullity is three input sizes minus the degree-d dimension of the ideal (x^p,y^p). For t≥2 use the three independent tail evaluations, giving (t+1)(d+1)−3 min(p,d+1) if d≥0. Sum these contributions, then subtract min(j+1,p−1−j) at n=2p+j for 0≤j≤p−2. There is no carry loss at other weights. In particular p=5 gives losses (1,2,2,1) at degrees (10,11,12,13), six in total; degrees 10 and 11 become zero.

The replay below computes the original three-sector rank directly at 192 prime/weight values for p≤17. This is a concrete counterexample to extending dimension-neutral shear removal to all exponents and thresholds. It does not use slot bounds or claim a depth-three/global comparison.

```js
function run(p,e,n){
 const r=p,a=Math.floor(n/p),N=Array.from({length:a+1},(_,t)=>{let d=n-p*t;return (t+1)*(d+1);}).reduce((x,y)=>x+y,0);
 // Independent check in the original coordinates uses polynomial equality after the actual shear.
 const mon=[];for(let i=0;i<=a;i++)for(let j=0;j<=a-i;j++)for(let k=0;k<=n-p*(i+j);k++)mon.push([i,j,k]);
 if(mon.length!==N)throw Error("basis");
 const md=x=>(x%p+p)%p;
 function bin(n,k){if(k<0||k>n)return 0;let t=1n;for(let i=1;i<=k;i++)t=t*BigInt(n+1-i)/BigInt(i);return Number(t%BigInt(p));}
 const R=[];
 for(let u=0;u<N;u++){const [i,j,k]=mon[u],d=n-p*(i+j);
  if((i===0&&k<r)||(j===0&&d-k<r)){const z=Array(N).fill(0);z[u]=1;R.push(z);}
 }
 function mul(a,b){const z=Array(r).fill(0);for(let i=0;i<r;i++)for(let j=0;i+j<r;j++)z[i+j]=md(z[i+j]+a[i]*b[j]);return z;}
 const one=Array.from({length:r},(_,s)=>+(s===0)),xm=one.map((v,s)=>s===0?p-1:s===1?1:0);
 const C=Array(r).fill(0);
 for(let i=1;i<p;i++){let z=1n;for(let j=1;j<=i;j++)z=z*BigInt(p+1-j)/BigInt(j);
  for(let s=0;s<r&&s<=i;s++)C[s]=md(C[s]+Number((z/BigInt(p))%BigInt(p))*bin(i,s)*((i-s)%2?-1:1));}
 const xpow=[one],cpow=[one];for(let i=1;i<=n;i++)xpow.push(mul(xpow.at(-1),xm));for(let i=1;i<=a;i++)cpow.push(mul(cpow.at(-1),C));
 for(let t=0;t<=a;t++)for(let s=0;s<r;s++)R.push(mon.map(([i,j,k])=>{
  const z=t-j;if(z<0||z>i)return 0;
  return md(bin(i,z)*(z%2?-1:1)*mul(xpow[k],cpow[i-z])[s]);
 }));
 let rank=0;for(let j=0;j<N;j++){
  const q=R.findIndex((x,i)=>i>=rank&&x[j]);if(q<0)continue;
  [R[q],R[rank]]=[R[rank],R[q]];let inv=1;while(inv*R[rank][j]%p!==1)inv++;
  for(let i=rank+1;i<R.length;i++)if(R[i][j]){
   const c=R[i][j]*inv%p;for(let k=j;k<N;k++)R[i][k]=md(R[i][k]-c*R[rank][k]);
  }rank++;
 }
 let want=Math.max(0,n-3*p+1)+Math.max(0,n-2*p+1)+Math.max(0,n-3*p+1);
 for(let t=2;t<=a;t++){const d=n-p*t;want+=(t+1)*(d+1)-3*Math.min(r,d+1);}
 const t=n-2*p;if(t>=0&&t<=p-2)want-=Math.min(t+1,p-1-t);
 if(want!==N-rank)throw Error([p,e,n,want,N-rank]);return want;
}
let c=0;for(const p of [3,5,7,11,13,17])for(let n=0;n<=3*p+3;n++){run(p,p,n);c++;}
console.log(c,Array.from({length:12},(_,i)=>run(5,5,i+7)));
```
