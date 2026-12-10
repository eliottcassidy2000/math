# Zero and a nonzero label: the multiplication union is a companion power

This completes the unequal-valuation two-label problem for prime-power multiplication tables by allowing one label to be zero. Zero cannot be treated as just a larger valuation of a nonzero target: its block joins *all* shells past a threshold. An integer companion matrix replaces the unique paths in the [two-nonzero-label result](hardy_two_valuation_mask_union_smith_20261210.md).

Let a≠0 mod p^e, with s=v_p(a), n=e−s, F=φ(p^n), and m=s+1. In the binary matrix `[xy≡0 or a mod p^e]`, there are mF unit factors from the fine matching. The additional nonzero factors are:
- If n=1, the single factor |1−F|^m=|2−p|^e, omitted when zero.
- If n≥2, write m=q(n−1)+r, 0≤r<n−1. The additional factors are one 1, then n−1−r copies of F^q and r copies of F^(q+1).

Sort these with the first unit factors and pad with zeros. The unit part of a is immaterial. Unlike the two-nonzero-label case, primes other than p can appear. For example targets 0 and 5 mod 25 give eight 1s and a 9; targets 0 and 1 mod 8 give six 1s and a 4. The pair 0 and 2 mod 4 is rank two even over Q.

## Reduction to the companion

As before, shells of valuation ≤s compress by fine unit labels, of which there are F per shell. Above s only the zero mask acts, so each of those shells compresses to a singleton; the residue-zero shell is indexed by e. Use row index i=valuation(x) and column index k=e−valuation(y). The zero mask reads i≥k. The a-mask matches fine row shell h to column k=h+n, with a permutation of its F labels. Reorder fine labels to make these blocks identities. Zero blocks are all-ones blocks and are unaffected by the permutations.

Eliminate fine row indices i=0,…,s, pairing each with column i+n. All these pivots are identities: their off-diagonal zero-target contacts go strictly to previous pivots. For a fixed exposed column k∈{0,…,n−1}, all rows in a given fine shell have a common entry throughout elimination. Write c_{i−k} for its remaining scalar after elimination of earlier pivots. The subtraction is exactly
```
c_(i−k) = 1_(i≥k) − F Σ_(h=0)^(i−n) c_(h−k).
```
There are F previous equal entries per participating shell. This also gives the final entries in exposed rows i=s+1,…,e. Negative c indices are zero, c₀=1, and first differences give c_j=c_(j−1)−F c_(j−n) for j≥1.

Let T_l=(c_(l+i−k))_(0≤i,k<n). The residual is T_m. T₀ is unit lower triangular, and T_(l+1)=C T_l, where C shifts its first n−1 rows forward, with last row the previous last row minus F times the previous first row (for n=1 it is simply [1−F]). Thus T_m is integrally equivalent to C^m. For n≥2 the characteristic polynomial is X^n−X^(n−1)+F; C is cyclic.

## Local Smith factors of the power

At primes not dividing F, the companion is invertible. At any prime ℓ dividing F, factor its polynomial over Z_ℓ as (X−u)P(X) with u≡1 mod ℓ, lifting the coprime split (X−1)X^(n−1). Since u^(n−1)(u−1)=−F, in fact u≡1 mod F in Z_ℓ. Division now shows P≡X^(n−1) mod F and P(0)=−F/u. The cyclic module splits into the unit line and the cyclic (n−1)-dimensional block B given by multiplication by X modulo P. In the second block, P(B)=0 shows B^(n−1)=F W, where W is invertible: modulo ℓ it is a polynomial in the single nilpotent Jordan block with nonzero constant term.

For 0≤r<n−1, B^r has rank n−1−r mod ℓ, and each of its r nonunit Smith factors divides F locally because B^r B^(n−1−r)=F W. Its determinant has valuation r·v_ℓ(F), so all r factors take the maximum v_ℓ(F). Finally B^m=F^q W^q B^r. Combining the same ordered local factors across the primes of F gives the claimed integer factors. This proof includes the n=1 exception separately, where there is no unit/nonunit split to make.

## Finite replay

154 choices of nonzero a, each checked at seven coefficient primes by exact local elimination (1,078 checks).

```js
const val=(x,p)=>{let k=0;while(x&&x%p===0){x/=p;k++}return x?k:Infinity};
const mod=(x,m)=>(x%m+m)%m;
function inverse(a,m){let x=1,y=0,b=m;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}if(a!==1)throw Error("nonunit");return mod(x,m)}
function smithAtP(A,p,L){const m=p**L,n=A.length,out=[];for(let j=0;j<n;j++){
 let v=Infinity,r=-1,c=-1;
 for(let i=j;i<n;i++)for(let k=j;k<n;k++){const w=val(A[i][k],p);if(w<v){v=w;r=i;c=k}}
 if(!Number.isFinite(v))break;
 [A[j],A[r]]=[A[r],A[j]];for(let i=j;i<n;i++)[A[i][j],A[i][c]]=[A[i][c],A[i][j]];
 const scale=p**v,m0=m/scale,iv=inverse(A[j][j]/scale,m0);
 for(let i=j+1;i<n;i++){const t=mod((A[i][j]/scale)*iv,m0);if(t)for(let k=j+1;k<n;k++)A[i][k]=mod(A[i][k]-t*A[j][k],m)}
 out.push(v);
}return out;}

function expected(p,e,s){
 const n=e-s,F=(p-1)*p**(n-1),out=Array((s+1)*F).fill(1);
 if(n===1){if(F!==1)out.push(Math.abs(F-1)**(s+1));return out;}
 const a=Math.floor((s+1)/(n-1)),b=(s+1)%(n-1);
 out.push(1,...Array(n-1-b).fill(F**a),...Array(b).fill(F**(a+1)));return out;
}
let cases=0,checks=0;
for(const [p,e] of [[2,1],[2,2],[2,3],[2,4],[2,5],[3,1],[3,2],[3,3],[3,4],[5,1],[5,2],[7,1],[7,2],[11,1],[11,2],[13,1]]){
 const n=p**e;
 for(let a=1;a<n;a++){
  const s=val(a,p);if(n>30 && a/p**s>4)continue;
  const y=expected(p,e,s);cases++;
  for(const ell of [2,3,5,7,11,13,17]){let v=y.map(z=>val(z,ell)),L=2+Math.max(...v);
   const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+([0,a].includes(i*j%n))));
   const x=smithAtP(A,ell,L);if(x.join()!==v.join())throw Error([p,e,a,ell,x,v]);checks++;
  }
 }
}
console.log({cases,checks});
```
