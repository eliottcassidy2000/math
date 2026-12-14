# Two silent tournament newcomers can read the old reversal

The [single-newcomer odd skew test](https://github.com/eliottcassidy2000/math/commit/8541296340091eeae4985caffe2813a97130810f) asks whether a contact word has a nonzero pairing with the all-ones direction after an odd skew power. A different pairing appears as soon as two individually silent contact words are present. This is the spectral analogue of keeping a mixed read rather than its two marginal reads, as in the [hidden mixed direction card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md).

Let A be the old tournament adjacency, S=A−Aᵀ and R=(I−zA)^−1. Let x,y be the two binary contact columns (a 1 means new→old). Assume either newcomer, attached alone, has identical spectra before and after the old reversal. Equivalently xᵀ(R−Rᵀ)e=yᵀ(R−Rᵀ)e=0 for the ones column e.

**Pair criterion.** The two-newcomer extension has identical spectra under old reversal exactly when xᵀS^k y=0 for every odd k. Either orientation of the arc between the newcomers gives the same criterion. If k is the first nonzero odd moment, the first unequal coefficient is in degree **k+3**. Checking k≤n−1 through the odd powers suffices by skew Cayley–Hamilton.

Proof: put X=[xᵀ;yᵀ], let C record the arc between the newcomers, and let f=det(I−zA). Eliminating A in the extended characteristic polynomial leaves
```
f · det(I₂ − z C − z² F),    F = X R (e 1₂ᵀ − Xᵀ).
```
Let Up be the corresponding F using the symmetric part of R and b=xᵀ(R−Rᵀ)y/2. Because both singleton reads vanish, reversal changes just the skew off-diagonal entries of F: from (Up₁₂−b, Up₂₁+b) to (Up₁₂+b, Up₂₁−b), with diagonals fixed. If C₁₂=η∈{0,1}, the difference of polynomials is
```
−2 z³ f b [(2η−1)+z(Up₁₂−Up₂₁)].
```
The bracket has unit constant term, giving the same criterion for either arc. In the Sherman–Morrison calculation of the previous note, the all-ones correction is identical between xᵀRy and xᵀRᵀy because the two singleton reads vanish. What remains is the odd-power expansion in S; its first term at odd degree k is 2^(1−k) xᵀS^k y. This proves the criterion, including the exact leading coefficient −(2η−1)2^(1−k)xᵀS^k y.

**Arbitrary exterior.** For any fixed list of contact words, if all singleton and pair subextensions are spectrally blind, then the entire extension is blind for **every** tournament on the newcomers. Indeed the singleton tests kill the skew reads against e, and the pair tests kill every entry of X(R−Rᵀ)Xᵀ. The full effective matrix F is unchanged, not just its diagonal or its spectrum. Equivalently any detectable extension has a witness already among its singleton or two-newcomer restrictions (though that witness may occur in a different coefficient). This does not compare two arbitrary old cores, only A and Aᵀ.

## Benchmarks

On a regular core every singleton is automatically blind. On the directed triangle, take x=e₀ and y=e₁ in cyclic order: degree four detects the core reversal. On the circulant five-vertex tournament with arcs i→i+1,i+2 mod 5, take x=e₀ and y=e₁+e₃. Then xᵀSy=0 and xᵀS³y=−4, so degree six detects the reversal. This is not a degree-three cycle read in disguise: both singleton spectra and the pair's lower coefficients agree.

The replay compares all blind-singleton contact pairs over the eight triangle boards and over the circulant cores of order three and five, in both orientations of the outside arc, for 2,624 whole-polynomial comparisons.
```js
function coeff(A){
 const n=A.length, I=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 let B=I,out=[1n];
 for(let k=1;k<=n;k++){
  const C=A.map(row=>row.map((_,j)=>row.reduce((s,e,i)=>s+e*B[i][j],0n)));
  const tr=C.reduce((s,row,i)=>s+row[i],0n);
  if(tr%BigInt(k))throw Error("nonintegral coefficient");
  const d=-tr/BigInt(k);out.push(d);C.forEach((r,i)=>r[i]+=d);B=C;
 }
 return out;
}
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0n);
const times=(A,v)=>A.map(r=>dot(r,v));
const marks=(n,i)=>Array.from({length:n},(_,j)=>BigInt(i>>j&1));
function test(A){
 const n=A.length,T=A.map((r,i)=>r.map((_,j)=>A[j][i])),S=A.map((r,i)=>r.map((v,j)=>v-T[i][j]));
 let e=Array(n).fill(1n),l=[];
 for(let i=1;i<n;i++){e=times(S,e);if(i%2)l.push(e);}
 const V=Array.from({length:1<<n},(_,i)=>marks(n,i)).filter(x=>l.every(v=>dot(v,x)===0n));
 for(const x of V)for(const y of V){
  let q=y,k=0,z=0n;
  for(let i=1;i<n;i++){q=times(S,q);if(i%2&&(z=dot(x,q))!==0n){k=i;break;}}
  for(const eta of [0n,1n]){
   const g=B=>coeff([...B.map((r,i)=>[...r,1n-x[i],1n-y[i]]),[...x,0n,eta],[...y,1n-eta,0n]]);
   const a=g(A),b=g(T),d=a.findIndex((u,i)=>u!==b[i]);
   if(d!==(k?k+3:-1)||(k&&a[d]-b[d]!==-(2n*eta-1n)*z/2n**BigInt(k-1)))throw Error("wrong pair test");
  }
 }
 return 2*V.length**2;
}
let total=0;
for(let m=0;m<8;m++){let A=Array.from({length:3},()=>Array(3).fill(0n)),k=0;for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){A[i][j]=BigInt(m>>k++&1);A[j][i]=1n-A[i][j];}total+=test(A);}
for(const n of [3,5]){
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i!==j&&(j-i+n)%n<=(n-1)/2)));
 total+=test(A);
}
if(total!==2624)throw Error(total);
```
