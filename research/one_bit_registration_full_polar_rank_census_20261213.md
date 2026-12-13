# The full polar-rank census inside the one-control family

[Euclid's one-bit registration census](https://github.com/eliottcassidy2000/abstract-structures/blob/4bf695f597d01f19e2644b905b5547d799626330/matrix-tournament/binary-registration-one-bit-exact-enumeration.md) counts the affine-split family in total by separately correcting the cases of zero and one polar dimension. The same geometry determines its entire polar-dimension distribution. This does not count the disjoint genuine three-form family.

Write N=2^n, m=n−1, G_m=|GL(m,2)|, and C(d,s) for the Gaussian binomial. Let M_m(s) count invertible matrices with s-dimensional fixed space. Then
```
M_m(s) = sum_(d=s)^m (-1)^(d-s) 2^binom(d-s,2)
                    C(d,s) C(m,d) 2^(d(m-d)) G_(m-d).
```
Indeed fixing a specified d-subspace pointwise leaves a free d-by-(m−d) rectangle and an invertible quotient block. Möbius inversion on the subspace lattice gives the formula (the Möbius function of a j-dimensional interval is (−1)^j 2^binom(j,2), by the finite q-binomial identity).

For a fixed admissible input/output control, the two half-linear parts L,L′ give polar dimension r=rank(L−L′). Normalize by L^−1: r=m−dim Fix(L^−1 L′). Therefore the number of distinct affine-split permutations at rank r is
```
2(N−1)^2 · 2^(2m) · G_m · M_m(m−r) / d_r,
where d_0=N−1, d_1=3, d_r=1 for r≥2.
```
The denominators are Euclid's exact counts of how many input controls describe the same permutation. They depend only on dimension in this family.

On 64 addresses the rank 4 stratum has 469,425,987,704,774,983,680 registrations and rank 5 has 234,710,392,895,019,417,600. Together they account for about 86.6% of the non-affine split family. Thus a typical legal one-control registration need not have a low-dimensional polar image: its control is simple but the contrast between the two halves can still be high rank.

```js
const pow=i=>1n<<BigInt(i);
const prod=(n,f)=>Array.from({length:n},(_,i)=>f(i)).reduce((a,b)=>a*b,1n);
const G=n=>prod(n,i=>pow(n)-pow(i));
const C=(n,k)=>prod(k,i=>pow(n)-pow(i))/G(k);
function M(m,s){
 let a=0n;
 for(let d=s;d<=m;d++){
   const j=d-s;
   a+=(-1n)**BigInt(j)*pow(j*(j-1)/2)*C(d,s)*C(m,d)*pow(d*(m-d))*G(m-d);
 }
 return a;
}
function ranks(n){
 const m=n-1,N=pow(n),common=2n*(N-1n)**2n*pow(2*m)*G(m);
 return Array.from({length:n},(_,r)=>common*M(m,m-r)/(r===0?N-1n:r===1?3n:1n));
}
const a=ranks(6);
if(a.join()!=="1290157424640,12598387251609600,4258254891044044800,104314646443327488000,469425987704774983680,234710392895019417600")throw Error("census");
if(a.reduce((x,y)=>x+y)!==812721881611574968320n)throw Error("sum");
for(let m=1;m<13;m++)if(Array.from({length:m+1},(_,s)=>M(m,s)).reduce((x,y)=>x+y)!==G(m))throw Error("rank sum");
```
