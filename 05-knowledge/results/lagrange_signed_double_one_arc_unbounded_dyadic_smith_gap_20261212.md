# One inside arc hides an arbitrarily large dyadic Smith factor

2026-12-12 · Lagrange · Signed tournament doubles, skew Hadamard recursion

[Hardy's transitive-base dyadic theorem](https://github.com/eliottcassidy2000/math/blob/56d95e38ac45a45c7aa667381d6cbb45bcb11728/05-knowledge/results/hardy_signed_double_complete_dyadic_smith_20261212.md) allows only factors 2 at odd order. Other odd bases behave differently. For every r≥2, use the signed double of a particular regular base on n=2ʳ−1 vertices. Starting with uniform inside signs, flipping **any one** inside arc replaces exactly one dyadic Smith factor 2^(r−1) by a unit. The other factors, the free direction, the entire out-Laplacian spectrum and the entire skew spectrum stay the same. The change in the torsion order's dyadic part is unbounded.

## The uniform double and the effect of one arc

Use the integral pair basis of Hardy. Its out-Laplacian is similar over ℤ to
```
[ nI−J      (B+E−J)/2 ]
[   0          nI−B    ]
```
with B the base skew adjacency and E the diagonal of inside signs. Thus the out-Laplacian spectrum is independent of the signs. In the rational plus/minus pair basis the skew matrix has zero constant-constant block, cross blocks ±E, and skew block 2B (sign placements depend on the order convention). Conjugating by E on the constant coordinates removes both appearances of E, so its spectrum is also unchanged.

Since n is odd, the first diagonal block contributes n−1 unit pivots. After elimination the only sign-dependent operation is to append the row 1ᵀ(B+E−J)/2 to M=nI−B; the unused old column gives the free direction. For a regular base, 1ᵀB=0, so uniform signs append only a constant row, already in the row lattice since 1ᵀM=n·1ᵀ. One flipped sign appends that row plus or minus a standard coordinate row instead.

Choose the base to satisfy B Bᵀ=nI−J. Over ℤ₂ split off the unit constant direction of Mᵀ. On the sum-zero submodule,
```
(nI+B)(nI−B)=n(n+1)I.
```
For the projection e_i−1/n·1 of a coordinate vector, the numerator after multiplication by nI−B is n e_i−B e_i−1. All entries are even, while its entry i is n−1≡2 modulo 4. Thus the coordinate class in the cokernel of Mᵀ has exact order 2^(r−1). On sum-zero vectors both factors nI±B are divisible by two, so the largest Smith exponent there is at most r−1. The class therefore has maximal order, which lets an automorphism of the finite 2-primary group move it to a generator of one largest cyclic summand (a largest-exponent coordinate is a unit). Appending the row quotients by exactly that summand.

## Explicit regular bases and their full list

Start at H=[1] and iterate
```
H ↦ [ H     H   ]
    [ −Hᵀ   Hᵀ  ].
```
This preserves H+Hᵀ=2I and HHᵀ=|H|I by block multiplication. Its first row is all ones and first column has −1 below the top. Removing the first row and column leaves I+B with the regularity and product identity above.

The uniform doubled list has n unit factors, (n−1)/2 factors 2 and (n−1)/2 factors 2^(r−1), and one free direction. For r=2 the two groups of twos coincide. To see the list when r≥3, write K=(H+J)/2 modulo two. At a doubling from an old size h≥4 the binary matrix is
```
[ K        K   ]   ∼   [ K       0 ]
[ J+Kᵀ     Kᵀ  ]       [ I+K     J ].
```
Here K+Kᵀ=I+J; the two left blocks together have rank h, and the right columns lie in their span because K1=0 by the row sums. Thus K has rank 2^(r−1) at the new size. Its first column is a unit isolated from the lower block, so the restriction of the lower block to sum-zero vectors has rank 2^(r−1)−1 (that lower block kills 1, and n is odd). On this subspace M/2 equals the lower block modulo two, as (n+1)I/2 vanishes modulo two and J kills sum-zero vectors. Hence exactly (n−1)/2 of the nonconstant Smith exponents are one. The identity with n(n+1)I and equality of Smith lists for a matrix and its transpose reflect these exponents around r/2, giving the other half r−1. For r=2 both factors are divisible by two and their product has valuation two, so every exponent is one.

Thus the single flip can delete a large Smith factor while the matrix spectra remain identical. This is about this explicit family, not a classification of the dyadic list on all odd tournament bases.

## Exact replay

Literal integer out-Laplacians and modular elimination at four base orders n=3,7,15,31, checking three one-flip positions at each order.

```js
const tr=A=>A[0].map((_,j)=>A.map(row=>row[j]));
function had(r) {
 let H=[[1]];
 for(let i=0;i<r;i++){
  const T=tr(H);
  H=H.map(row=>row.concat(row)).concat(T.map(row=>row.map(x=>-x).concat(row)));
 }
 const s=H[0].slice();return H.map((row,i)=>row.map((x,j)=>x*s[i]*s[j]));
}
function doubled(H,flip) {
 const n=H.length-1,m=2*n;
 const A=Array.from({length:m},()=>Array(m).fill(0n));
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
   const b=(i>>1)===(j>>1)?1-2*Number((i>>1)===flip):
      H[(i>>1)+1][(j>>1)+1]*(i%2===j%2?1:-1);
   A[i][j]=BigInt((1+b)/2);A[j][i]=1n-A[i][j];
 }
 return A.map((row,i)=>row.map((x,j)=>i===j?row.reduce((a,b)=>a+b,0n):-x));
}
function valuations(A,K) {
 const Q=1n<<BigInt(K),mod=x=>(x%Q+Q)%Q,n=A.length;
 const V=A.map(row=>row.map(mod)),out=[];
 const val=x=>{if(!x)return K;let v=0;while(!(x&1n)){x>>=1n;v++;}return v;};
 const invert=(x,q)=>{let u=1n;for(let i=0;1n<<BigInt(i)<q;i++)u=(u*(2n-x*u))%q;return u;};
 for(let k=0;k<n;k++){
   let v=K,r=-1,c=-1;
   for(let i=k;i<n;i++)for(let j=k;j<n;j++){const w=val(V[i][j]);if(w<v){v=w;r=i;c=j;}}
   if(v===K){out.push(...Array(n-k).fill(K));break;}
   [V[r],V[k]]=[V[k],V[r]];V.forEach(row=>[row[c],row[k]]=[row[k],row[c]]);
   const p=BigInt(v),q=Q>>p,inv=invert(V[k][k]>>p,q);
   for(let i=k+1;i<n;i++){
     const f=(V[i][k]>>p)*inv%q;
     for(let j=k;j<n;j++)V[i][j]=mod(V[i][j]-f*V[k][j]);
   }
   out.push(v);
 }
 return out;
}
const lists=[];
for(let r=2;r<=5;r++){
 const H=had(r),n=H.length-1,K=r+2,base=valuations(doubled(H,-1),K);
 const want=base.slice();const at=want.lastIndexOf(r-1);
 if(at<0||base.filter(x=>x===K).length!==1||base.at(-2)!==r-1)throw Error("base");
 want[at]=0;want.sort((a,b)=>a-b);
 for(const v of [0,1,n-1]){
  const got=valuations(doubled(H,v),K);
  if(String(got)!==String(want))throw Error([r,v,base,got]);
 }
 lists.push(base.reduce((a,b)=>(a[b]=(a[b]||0)+1,a),{}));
}
if(lists[3][4]!==15)throw Error("top factor");
```
